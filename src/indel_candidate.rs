//! Tested indel alleles: the record each one writes, the allele-fraction floor and the linkage rescue.

use crate::chunk::ChunkContext;
use crate::config::ReadKind;
use crate::control::{self, Finding};
use crate::indel::Event;
use crate::indel_caller::control_counts;
use crate::indel_caller::Tested;
use crate::linkage::{linkage_eligible, linkage_evidence};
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
    pub(crate) mean_mapping_q: f64,
    /// Supporting molecules whose alignment does not show the allele.
    pub(crate) realigned: usize,
    /// Molecules at the site left out of the depth: they fit the allele and its
    /// absence about equally, or their mates disagree.
    pub(crate) undecided: u64,
    /// The allele, left-aligned, and what the controls say about it.
    pub(crate) event: Event,
    pub(crate) control: Option<control::Evidence>,
    pub(crate) filters: Vec<&'static str>,
    pub(crate) artifact_info: String,
    /// Set when the linkage rescue passed this allele.
    pub(crate) link: Option<String>,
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
    for (mut candidate, carriers) in tested {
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
        if let Some(carriers) = carriers.filter(|_| linkage_eligible(&candidate)) {
            summary.linkage_tested_indels += 1;
            if let Some(link) = linkage_evidence(
                bam,
                chunk.tid,
                chunk.seq,
                &candidate,
                &carriers,
                cfg,
                ctx.indel_tests,
            )? {
                candidate.filters.clear();
                candidate.link = Some(link);
                summary.linkage_rescued_indels += 1;
            }
        }
        candidates.push(candidate);
    }
    if cfg.reads == ReadKind::Long {
        flag_shifted_alleles(&mut candidates);
        if controls.is_empty() {
            // One- and two-base indels recur at the same sites on long reads, at up to about 20%:
            // below SMALL_INDEL_FREE_AF a control decides.
            for c in candidates.iter_mut().filter(|c| {
                c.event.bases().len() <= 2
                    && (c.count as f64) < SMALL_INDEL_FREE_AF * c.depth as f64
            }) {
                c.filters.push("SMALL_INDEL_NEEDS_CONTROL");
            }
        }
    }
    if !controls.is_empty() {
        let model = ctx.indel_model;
        candidates.sort_by(|a, b| a.event.cmp(&b.event));
        let passing: Vec<usize> = (0..candidates.len())
            .filter(|&i| candidates[i].filters.is_empty())
            .collect();
        let events: Vec<&Event> = passing.iter().map(|&i| &candidates[i].event).collect();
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
            let candidate = &mut candidates[i];
            let evidence =
                control::assess(cfg, (candidate.depth, candidate.count), seen.into_iter());
            summary.tally_control(evidence.finding);
            if evidence.finding == Finding::Present {
                candidate.filters.push("IN_CONTROL");
            }
            candidate.control = Some(evidence);
        }
    }
    for candidate in candidates {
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

/// Long reads place one deletion or insertion a few bases apart, so a dominant indel gets a halo of
/// the same kind and length of event nearby at a small fraction of the reads. An allele that is at most a
/// fifth as common as a dominant indel of its kind and length within [`SHIFT_REACH`] bases is the same event
/// written differently, not a separate minor variant.
const SHIFT_REACH: usize = 10;
/// Long reads without a control: one- and two-base indels at or above this allele fraction PASS.
const SMALL_INDEL_FREE_AF: f64 = 0.4;
const SHIFT_DOMINANT_AF: f64 = 0.5;
const SHIFT_RATIO: usize = 5;

fn flag_shifted_alleles(candidates: &mut [IndelCandidate]) {
    let dominant: Vec<(bool, usize, usize, usize, usize)> = candidates
        .iter()
        .filter(|c| c.count as f64 >= SHIFT_DOMINANT_AF * c.depth as f64)
        .map(|c| {
            (
                c.event.is_insertion(),
                c.event.bases().len(),
                c.event.start,
                c.event.end(),
                c.count,
            )
        })
        .collect();
    if dominant.is_empty() {
        return;
    }
    for c in candidates.iter_mut() {
        let near = dominant
            .iter()
            .any(|&(insertion, length, start, end, count)| {
                insertion == c.event.is_insertion()
                    && length == c.event.bases().len()
                    && c.count * SHIFT_RATIO <= count
                    && c.event.start + SHIFT_REACH >= start
                    && c.event.start <= end + SHIFT_REACH
            });
        if near {
            c.filters.push("SHIFTED_ALLELE");
        }
    }
}
