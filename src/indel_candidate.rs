//! Tested indel alleles: the record each one writes, the allele-fraction floor and the linkage rescue.

use crate::chunk::ChunkContext;
use crate::config::ReadKind;
use crate::control::{self, Finding};
use crate::indel::Event;
use crate::indel_caller::control_counts;
use crate::indel_caller::Tested;
use crate::linkage::{
    haplotype_linkage_batch, haplotype_linkage_eligible, linkage_eligible, linkage_evidence,
    HapLink,
};
use crate::platform::PlatformTuning;
use crate::run_length::RunEvidence;
use crate::site_test::{self, filter_fields, tally_artifact_filters};
use crate::snv_caller::RecordLine;
use crate::summary::CallSummary;
use anyhow::Result;
use rust_htslib::bam;

/// A tested indel allele with everything its record reports.
pub(crate) struct IndelCandidate {
    pub(crate) pos: u64,
    pub(crate) reference: String,
    pub(crate) alternate: String,
    pub(crate) kind: &'static str,
    /// Homopolymer run after the anchor: its base and length.
    pub(crate) hrun: (u8, usize),
    /// Haploid genotype, only when `--genotype-min-af` was given.
    pub(crate) genotype: Option<&'static str>,
    pub(crate) depth: usize,
    pub(crate) ref_depth: usize,
    pub(crate) count: usize,
    pub(crate) other_depth: usize,
    pub(crate) forward: usize,
    pub(crate) reverse: usize,
    pub(crate) p: f64,
    pub(crate) corrected: f64,
    pub(crate) lperr: f64,
    pub(crate) method: &'static str,
    pub(crate) strand_p: f64,
    /// Phred of the sample's error rate for this class of event.
    pub(crate) error_q: f64,
    /// Physical background coordinates behind this classifier-null variance;
    /// None means the original CIGAR null was retained.
    pub(crate) null_sites: Option<usize>,
    pub(crate) mean_mapping_q: f64,
    /// Supporting molecules whose alignment does not show the allele.
    pub(crate) realigned: usize,
    /// Molecules at the site left out of the depth: they fit the allele and its
    /// absence about equally, or their mates disagree.
    pub(crate) undecided: u64,
    /// The allele, left-aligned, and what the controls say about it.
    pub(crate) event: Event,
    /// Long reads: a dominant indel nearby written a few bases away (`SHIFTED_ALLELE`).
    pub(crate) shifted: bool,
    /// Long reads, one- or two-base homopolymer indels: the run-length model's estimate.
    pub(crate) run: Option<RunEvidence>,
    pub(crate) control: Option<control::Evidence>,
    pub(crate) filters: Vec<&'static str>,
    pub(crate) artifact_info: String,
    /// Set when the linkage rescue passed this allele.
    pub(crate) link: Option<String>,
    /// Long reads: set when linkage to a haplotype's alleles passed this held small indel.
    pub(crate) haplotype_link: Option<HapLink>,
}

/// Allele fraction below which a one-base indel in a homopolymer run is reported as slippage-like.
pub(crate) const SLIPPAGE_MAX_AF: f64 = 0.03;
/// Shortest homopolymer run beside which a one-base indel is reported as slippage-like.
pub(crate) const SLIPPAGE_MIN_RUN: usize = 3;

impl IndelCandidate {
    /// A one-base insertion or deletion of the base of the homopolymer run it sits against, in a run
    /// of at least [`SLIPPAGE_MIN_RUN`] bases at a low allele fraction: the usual signature of
    /// polymerase or reverse-transcriptase slippage, which is common and reproduces at a site.
    pub(crate) fn looks_like_slippage(&self) -> bool {
        let (reference, alternate) = (self.reference.as_bytes(), self.alternate.as_bytes());
        let event_base = match (reference.len(), alternate.len()) {
            (1, 2) => alternate[1],
            (2, 1) => reference[1],
            _ => return false,
        };
        event_base.to_ascii_uppercase() == self.hrun.0
            && self.hrun.1 >= SLIPPAGE_MIN_RUN
            && (self.count as f64 / self.depth as f64) < SLIPPAGE_MAX_AF
    }

    pub(crate) fn render(&self, id: &str) -> RecordLine {
        let (filter, as_filter) = filter_fields(&self.filters);
        let af = format!("{:.8}", self.count as f64 / self.depth as f64);
        let info = format!(
            "DP={};AD={},{};OD={};AF={af};PERR={:.8e};PCORR={:.8e};LPERR={:.4};PMETHOD={};SBP={:.8e};SAF={};SAR={};MMQ={:.2};IEQ={:.2};REALN={};UNDECIDED={};VARIANT_TYPE={};HRUN={};HRUNB={};{};AS_FILTER={}",
            self.depth, self.ref_depth, self.count, self.other_depth,
            self.p, self.corrected, self.lperr, self.method, self.strand_p,
            self.forward, self.reverse, self.mean_mapping_q,
            self.error_q, self.realigned, self.undecided, self.kind, self.hrun.1, self.hrun.0 as char,
            self.artifact_info,
            as_filter
        );
        let info = match &self.link {
            Some(link) => format!("{info};LINK={link}"),
            None => info,
        };
        let info = match self.null_sites {
            Some(n) => format!("{info};INULL=CLASSIFIED_CF;INULL_NSITES={n}"),
            None => format!("{info};INULL=CIGAR_CF"),
        };
        let info = match &self.run {
            Some(r) => format!(
                "{info};RLAF={:.4};RLLR={:.2};RLMIN={:.4}",
                r.af, r.lr, r.minor_af
            ),
            None => info,
        };
        let info = match &self.haplotype_link {
            Some(h) => format!("{info};HLINK={}", h.info()),
            None => info,
        };
        let info = match &self.control {
            Some(control) => format!("{info};{}", control.info()),
            None => info,
        };
        let (keys, lead) = site_test::format_keys(self.genotype);
        let line = format!(
            "{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\t{keys}\t{lead}{}:{},{}:{}:{af}",
            self.pos,
            self.reference,
            self.alternate,
            self.depth,
            self.ref_depth,
            self.count,
            self.other_depth,
        );
        (
            self.pos,
            self.reference.clone(),
            self.alternate.clone(),
            line,
        )
    }
}

/// Apply the allele-fraction floor, the linkage rescue and the controls, and
/// add a record for each reportable allele.
pub(crate) fn finish_indels(
    bam: &mut bam::IndexedReader,
    controls: &mut [bam::IndexedReader],
    ctx: &ChunkContext,
    tested: Vec<Tested>,
    summary: &mut CallSummary,
    records: &mut Vec<RecordLine>,
) -> Result<()> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let mut candidates = Vec::with_capacity(tested.len());
    for (mut candidate, combos, carriers) in tested {
        summary.indel_candidate_alleles += 1;
        summary.af_bands.observe(
            true,
            &mut candidate.filters,
            candidate.count,
            candidate.depth,
            cfg.min_af_indel,
        );
        candidate.filters.sort_unstable();
        candidate.filters.dedup();
        if let Some(carriers) = carriers.as_ref().filter(|_| linkage_eligible(cfg, &candidate)) {
            summary.linkage_tested_indels += 1;
            if let Some(link) = linkage_evidence(
                bam,
                chunk.tid,
                chunk.id,
                chunk.seq,
                &candidate,
                carriers,
                ctx.primers,
                cfg,
                ctx.indel_tests,
            )? {
                candidate.filters.clear();
                candidate.link = Some(link);
                summary.linkage_rescued_indels += 1;
            }
        }
        candidates.push((candidate, combos, carriers));
    }
    let long_reads = cfg.reads == ReadKind::Long;
    // One- and two-base indels recur at the same sites on long reads, at up to about 20%: below
    // `small_indel_free_af` only a control, linkage to a haplotype, a homopolymer run-length
    // estimate above RLMIN (crate::run_length), or a clean non-homopolymer signal passes.
    let held = |c: &IndelCandidate| {
        long_reads
            && (c.event.bases().len() <= 2 || c.run.is_some())
            && (c.count as f64) < cfg.tuning.small_indel_free_af * c.depth as f64
            && !c.run.is_some_and(|r| r.carries())
            && !clean_with_calibrated_null(
                c,
                chunk.seq,
                &cfg.tuning,
                ctx.indel_model
                    .matched_null_supported(chunk.tid, &c.event, chunk.seq),
            )
    };
    for (c, _, _) in candidates.iter_mut() {
        if long_reads && c.shifted {
            c.filters.push("SHIFTED_ALLELE");
        }
        if controls.is_empty() && held(c) {
            c.filters.push("SMALL_INDEL_NEEDS_CONTROL");
        }
    }
    if !controls.is_empty() {
        let model = ctx.indel_model;
        candidates.sort_by(|a, b| a.0.event.cmp(&b.0.event));
        let passing: Vec<usize> = (0..candidates.len())
            .filter(|&i| candidates[i].0.filters.is_empty())
            .collect();
        let events: Vec<(&Event, &[Vec<usize>])> = passing
            .iter()
            .map(|&i| (&candidates[i].0.event, candidates[i].1.as_slice()))
            .collect();
        let mut seen = vec![Vec::new(); passing.len()];
        for control in controls.iter_mut() {
            for (k, counts) in control_counts(control, ctx, model, &events)?
                .into_iter()
                .enumerate()
            {
                seen[k].push(counts);
            }
        }
        for (i, seen) in passing.into_iter().zip(seen) {
            let candidate = &mut candidates[i].0;
            let evidence =
                control::assess(cfg, (candidate.depth, candidate.count), seen.into_iter());
            summary.tally_control(evidence.finding);
            match evidence.finding {
                Finding::Present => candidate.filters.push("IN_CONTROL"),
                // A held indel passes only where a control is deep enough to have shown it.
                Finding::Unclear if held(candidate) => {
                    candidate.filters.push("SMALL_INDEL_NEEDS_CONTROL")
                }
                _ => {}
            }
            candidate.control = Some(evidence);
        }
    }
    // Long reads: held or error-filtered indels whose reads belong to one haplotype pass in one
    // batched BAM scan per chunk.
    let hap_indices: Vec<usize> = candidates
        .iter()
        .enumerate()
        .filter(|(_, (c, _, carriers))| carriers.is_some() && haplotype_linkage_eligible(cfg, c))
        .map(|(i, _)| i)
        .collect();
    if !hap_indices.is_empty() {
        summary.haplotype_linkage_tested_indels += hap_indices.len() as u64;
        let items: Vec<_> = hap_indices
            .iter()
            .map(|&i| (&candidates[i].0, candidates[i].2.as_ref().expect("checked")))
            .collect();
        let evidences = haplotype_linkage_batch(
            bam,
            chunk.tid,
            chunk.id,
            chunk.seq,
            &items,
            ctx.indel_model,
            ctx.primers,
            cfg,
        )?;
        for (idx, evidence) in hap_indices.into_iter().zip(evidences) {
            if let Some(evidence) = evidence {
                let candidate = &mut candidates[idx].0;
                candidate.filters.clear();
                candidate.haplotype_link = Some(evidence);
                summary.haplotype_linkage_rescued_indels += 1;
            }
        }
    }
    for (candidate, _, _) in candidates {
        tally_artifact_filters(summary, &candidate.filters);
        if candidate.filters.is_empty() {
            summary.indel_pass_alleles += 1;
            if candidate.looks_like_slippage() {
                summary.slippage_like_indels += 1;
            }
        }
        if cfg.emit_filtered || candidate.filters.is_empty() {
            records.push(candidate.render(chunk.id));
        }
    }
    Ok(())
}

const CLEAN_SMALL_INDEL_HP_FLANK: usize = 2;
const CLEAN_SMALL_INDEL_HP_MIN_RUN: usize = 3;

/// A supported exact-allele null replaces the old absolute gap-class IEQ
/// cutoff. The AF floor allows read-sampling uncertainty, not a biological LoD
/// claim. All existing context/other-allele guards and statistical tests remain.
fn clean_with_calibrated_null(
    c: &IndelCandidate,
    seq: &[u8],
    tuning: &PlatformTuning,
    supported: bool,
) -> bool {
    if !supported || !c.filters.is_empty() {
        return is_clean_non_hp_small_indel(c, seq, tuning);
    }
    let mut calibrated = tuning.clone();
    calibrated.clean_min_ieq = 0.0;
    if crate::stats::wilson(c.count, c.depth).1 >= calibrated.clean_min_af {
        calibrated.clean_min_af = 0.0;
    }
    is_clean_non_hp_small_indel(c, seq, &calibrated)
}

/// Whether any base within `flank` of `[start, start + span)` belongs to a homopolymer run of at
/// least `min_run` identical bases in `seq`.
fn near_homopolymer(
    seq: &[u8],
    start: usize,
    span: usize,
    flank: usize,
    min_run: usize,
) -> bool {
    if seq.is_empty() || min_run == 0 {
        return false;
    }
    let lo = start.saturating_sub(flank).min(seq.len());
    let hi = start.saturating_add(span).saturating_add(flank).min(seq.len());
    let scan_lo = lo.saturating_sub(min_run - 1);
    let scan_hi = hi.saturating_add(min_run - 1).min(seq.len());
    let mut p = scan_lo;
    while p < scan_hi {
        let b = seq[p].to_ascii_uppercase();
        if !matches!(b, b'A' | b'C' | b'G' | b'T') {
            p += 1;
            continue;
        }
        let mut end = p + 1;
        while end < scan_hi && seq[end].to_ascii_uppercase() == b {
            end += 1;
        }
        if end - p >= min_run && end > lo && p < hi {
            return true;
        }
        p = end;
    }
    false
}

/// Long reads: a non-homopolymer 1–2 bp indel clears `SMALL_INDEL_NEEDS_CONTROL` on a single sample
/// when its fitted error class is clean (`IEQ`), other-allele noise (`OD/DP`) is low, allele
/// fraction meets `clean_min_af` (`PlatformTuning`, with `clean_min_ieq` and `clean_max_od_frac`),
/// and no >=3 bp homopolymer sits within 2 bp.
pub(crate) fn is_clean_non_hp_small_indel(
    c: &IndelCandidate,
    seq: &[u8],
    tuning: &PlatformTuning,
) -> bool {
    if c.run.is_some() || c.depth == 0 || c.event.bases().len() > 2 {
        return false;
    }
    let depth = c.depth as f64;
    if (c.count as f64) < tuning.clean_min_af * depth
        || c.error_q < tuning.clean_min_ieq
        || (c.other_depth as f64) > tuning.clean_max_od_frac * depth
    {
        return false;
    }
    let span = if c.event.is_insertion() {
        1
    } else {
        c.event.bases().len().max(1)
    };
    !near_homopolymer(
        seq,
        c.event.start,
        span,
        CLEAN_SMALL_INDEL_HP_FLANK,
        CLEAN_SMALL_INDEL_HP_MIN_RUN,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dummy_candidate(start: usize, del: &[u8], ins: &[u8], ieq: f64, af_pct: usize, od: usize) -> IndelCandidate {
        IndelCandidate {
            pos: start as u64,
            reference: "A".into(),
            alternate: "AG".into(),
            kind: if del.is_empty() { "INS" } else { "DEL" },
            hrun: (b'A', 1),
            genotype: None,
            depth: 100,
            ref_depth: 100 - af_pct - od,
            count: af_pct,
            other_depth: od,
            forward: af_pct / 2,
            reverse: af_pct - af_pct / 2,
            p: 1e-12,
            corrected: 1e-7,
            lperr: 12.0,
            method: "EXACT",
            strand_p: 1.0,
            error_q: ieq,
            null_sites: None,
            mean_mapping_q: 60.0,
            realigned: 0,
            undecided: 0,
            event: Event {
                start,
                deleted: del.to_vec(),
                inserted: ins.to_vec(),
            },
            shifted: false,
            run: None,
            control: None,
            filters: Vec::new(),
            artifact_info: String::from("MBQ=25.00;MAQ=25.00;SOR=0.10"),
            link: None,
            haplotype_link: None,
        }
    }

    #[test]
    fn near_homopolymer_catches_flanking_runs_and_clears_isolated_sites() {
        // CCGCCCCC[T]GACGAGCA: CT->C deletion at start=8 right next to 5x C [3..8)
        let seq_del = b"CCGCCCCCCTGACGAGCA";
        assert!(near_homopolymer(seq_del, 9, 1, 2, 3));
        // GAAATCCC[C]GTGAGTCA: C->CG insertion at start=9 next to 4x C [5..9)
        let seq_ins = b"GAAATCCCCGTGAGTCAA";
        assert!(near_homopolymer(seq_ins, 9, 1, 2, 3));
        // Run >=3 bp away on both sides -> not near; 2 bp away -> near.
        let seq_iso = b"CCCATGATCGATGATGGG";
        assert!(!near_homopolymer(seq_iso, 5, 2, 2, 3));
        assert!(near_homopolymer(seq_iso, 4, 2, 2, 3));
    }

    #[test]
    fn clean_non_hp_small_indel_checks_all_gates() {
        let iso = b"ACGTACGTACGATGATCGATCGACGTACGT";
        let near = b"ACGTACGTTTTACGATCGATCGACGTACGT";
        let tuning = PlatformTuning::new(
            crate::config::ReadKind::Long,
            crate::preflight::Platform::Nanopore,
            crate::preflight::Chemistry::Unspecified,
        );

        // Passes: isolated, IEQ=32, AF=0.06, OD/DP=0.04.
        let good = dummy_candidate(16, b"GA", b"", 32.0, 6, 4);
        assert!(is_clean_non_hp_small_indel(&good, iso, &tuning));

        // Low IEQ fails.
        let low_ieq = dummy_candidate(16, b"GA", b"", 28.5, 6, 4);
        assert!(!is_clean_non_hp_small_indel(&low_ieq, iso, &tuning));

        // Low AF fails.
        let low_af = dummy_candidate(16, b"GA", b"", 33.0, 4, 4);
        assert!(!is_clean_non_hp_small_indel(&low_af, iso, &tuning));

        // High OD/DP fails.
        let high_od = dummy_candidate(16, b"GA", b"", 33.0, 6, 16);
        assert!(!is_clean_non_hp_small_indel(&high_od, iso, &tuning));

        // Within 2 bp of homopolymer ([7..11) TTTT) fails; 3 bp away passes.
        let beside_hp = dummy_candidate(12, b"GA", b"", 33.0, 6, 4);
        assert!(!is_clean_non_hp_small_indel(&beside_hp, near, &tuning));
        let three_away = dummy_candidate(13, b"GA", b"", 33.0, 6, 4);
        assert!(is_clean_non_hp_small_indel(&three_away, near, &tuning));

        // Homopolymer run-length events are governed by run_length, not this gate.
        let mut has_rl = good;
        has_rl.run = Some(RunEvidence {
            af: 0.08,
            lr: 100.0,
            dominant: (0.92, 0),
            minor_af: 0.15,
            identifiable: true,
        });
        assert!(!is_clean_non_hp_small_indel(&has_rl, iso, &tuning));
    }

    #[test]
    fn calibrated_clean_gate_keeps_support_error_context_and_sampling_limits() {
        let seq = b"ACGTACGTACGATGATCGATCGACGTACGT";
        let tuning = PlatformTuning::new(
            ReadKind::Long,
            crate::preflight::Platform::Nanopore,
            crate::preflight::Chemistry::Unspecified,
        );
        let mut c = dummy_candidate(16, b"GA", b"", 26.0, 4, 4);
        c.depth = 1000;
        c.count = 44;
        c.other_depth = 40;
        c.ref_depth = 916;
        assert!(clean_with_calibrated_null(&c, seq, &tuning, true));
        assert!(!clean_with_calibrated_null(&c, seq, &tuning, false));
        c.filters.push("ERROR_TEST");
        assert!(!clean_with_calibrated_null(&c, seq, &tuning, true));
        c.filters.clear();
        c.count = 10;
        assert!(!clean_with_calibrated_null(&c, seq, &tuning, true));
        c.count = 44;
        c.other_depth = 160;
        assert!(!clean_with_calibrated_null(&c, seq, &tuning, true));
        c.other_depth = 40;
        c.event.start = 12;
        let near = b"ACGTACGTTTTACGATCGATCGACGTACGT";
        assert!(!clean_with_calibrated_null(&c, near, &tuning, true));
    }
}
