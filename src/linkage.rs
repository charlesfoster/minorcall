//! Haplotype linkage: rescue for indels the error test rejected, and exemption from the
//! read-geometry filters for SNVs.

use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::config::{CallerConfig, ReadKind};
use crate::indel::{cigar_events_at, left_aligned, Event};
use crate::indel_caller::{Shows, INDEL_WIDENING_MAX_AF};
use crate::indel_candidate::IndelCandidate;
use crate::indel_model::IndelModel;
use crate::read_identity::{molecule_key, KeyMap};
use crate::reference::Intervals;
use crate::stats;
use anyhow::Result;
use rust_htslib::bam::pileup::Pileup;
use rust_htslib::bam::record::Cigar;
use rust_htslib::{bam, bam::Read};
use std::collections::HashMap;

/// Reads within this many bases of an indel are searched for linked SNVs.
const LINKAGE_WINDOW: i64 = 250;
/// Reads with the indel, and reads without it, each needed at one SNV.
const LINKAGE_MIN_READS: usize = 5;
/// Alternate reads needed before an indel is tried for linkage.
const LINKAGE_MIN_COUNT: usize = 10;
/// Allele fraction of the indel, and of its partner, below which linkage proves
/// little: errors cluster on damaged reads, so two noise alleles of a fraction
/// of a percent can share reads at any depth.
const LINKAGE_MIN_AF: f64 = 0.01;

/// An indel only the error test stopped, below the allele fraction at which
/// the widening no longer applies.
pub(crate) fn linkage_eligible(c: &IndelCandidate) -> bool {
    !c.filters.is_empty()
        && c.filters.iter().all(|f| *f == "ERROR_TEST")
        && c.count >= LINKAGE_MIN_COUNT
        && c.count as f64 >= LINKAGE_MIN_AF * c.depth as f64
        && (c.count as f64) < INDEL_WIDENING_MAX_AF * c.depth as f64
}

/// Haplotype linkage: a real indel travels with the alleles of nearby variants
/// on the same haplotype, an error does not. Positions within the window where
/// a non-reference base has a similar allele fraction and enough reads are the
/// partners; for each, molecules with and without the indel are compared for
/// carrying that base (one-sided Fisher exact test). The best partner counts,
/// corrected for the partners examined and for the number of indel tests in the
/// genome. Partners come from the reads themselves, so the result does not
/// depend on how the genome is cut into chunks. `carriers` says what each
/// molecule counted at the indel shows there. Returns the LINK annotation
/// when the indel is rescued; absent or weak linkage never removes a call.
#[allow(clippy::too_many_arguments)]
pub(crate) fn linkage_evidence(
    bam: &mut bam::IndexedReader,
    tid: u32,
    contig: &str,
    seq: &[u8],
    c: &IndelCandidate,
    carriers: &KeyMap<Shows>,
    primers: &Intervals,
    cfg: &CallerConfig,
    indel_tests: u64,
) -> Result<Option<String>> {
    let anchor = c.pos as i64 - 1;
    let size = c.reference.len().abs_diff(c.alternate.len()) as i64;
    let af = c.count as f64 / c.depth as f64;
    let lo = (anchor - LINKAGE_WINDOW).max(0);
    let hi = (anchor + LINKAGE_WINDOW + size + 2).min(seq.len() as i64);
    let width = (hi - lo) as usize;
    let contig_primers = primers.of_contig(contig);
    let long_reads = cfg.reads == ReadKind::Long;
    bam.fetch((tid, lo, hi))?;
    // Base codes per molecule and window position: 0 none, 1-4 ACGT, 5 mates disagree.
    struct Molecule {
        carrier: bool,
        bases: Vec<u8>,
    }
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 0,
    };
    let mut molecules: HashMap<u128, Molecule> = HashMap::new();
    let mut scratch = Vec::new();
    for rec in bam.records() {
        let rec = rec?;
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
            continue;
        }
        let key = molecule_key(&mut scratch, &rec);
        let Some(&shows) = carriers.get(&key) else {
            continue;
        };
        let carrier = shows == Shows::Allele;
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            bam_io::aligned_span(&rec)
        };
        let junction = if long_reads {
            bam_io::junction_bounds(&rec)
        } else {
            (0, rec.seq_len())
        };
        let read_seq = rec.seq();
        let qualities = rec.qual();
        let (mut ref_pos, mut query_pos) = (rec.pos(), 0usize);
        let mut bases = vec![0u8; width];
        for op in rec.cigar().iter() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    let n = n as i64;
                    for p in ref_pos.max(lo)..(ref_pos + n).min(hi) {
                        if bam_io::in_primer_end(contig_primers, span, p as u64) {
                            continue;
                        }
                        let q = query_pos + (p - ref_pos) as usize;
                        if q < read_seq.len()
                            && q < qualities.len()
                            && q >= junction.0
                            && q < junction.1
                            && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                        {
                            bases[(p - lo) as usize] = code(read_seq[q]);
                        }
                    }
                    ref_pos += n;
                    query_pos += n as usize;
                }
                Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += n as i64,
                Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        let m = molecules.entry(key).or_insert_with(|| Molecule {
            carrier,
            bases: vec![0u8; width],
        });
        for (slot, &b) in m.bases.iter_mut().zip(&bases) {
            if b == 0 {
                continue;
            }
            *slot = match *slot {
                0 => b,
                x if x == b => x,
                _ => 5,
            };
        }
    }
    // One pass over the molecules tallies every window position, so finding the
    // partners costs the same however many positions the window has.
    let mut tallies = vec![[0usize; 4]; width];
    for m in molecules.values() {
        for (tally, &b) in tallies.iter_mut().zip(&m.bases) {
            if (1..=4).contains(&b) {
                tally[usize::from(b - 1)] += 1;
            }
        }
    }
    let mut examined = 0u64;
    let mut best: Option<(f64, i64, [usize; 4])> = None;
    for (offset, tally) in tallies.iter().enumerate() {
        let p = lo + offset as i64;
        let d = p - anchor;
        if d >= -2 && d <= size + 2 {
            continue;
        }
        let ref_code = code(seq[p as usize]);
        let covered: usize = tally.iter().sum();
        if ref_code == 0 || covered == 0 {
            continue;
        }
        for alt in 1..=4u8 {
            let with_alt = tally[usize::from(alt - 1)];
            if alt == ref_code || with_alt < LINKAGE_MIN_COUNT {
                continue;
            }
            let f = with_alt as f64 / covered as f64;
            if f < (0.5 * af).max(LINKAGE_MIN_AF) || f > (2.0 * af).min(0.9) {
                continue;
            }
            let mut t = [0usize; 4];
            for m in molecules.values() {
                let base = m.bases[offset];
                if base == 0 || base == 5 {
                    continue;
                }
                let has = m.carrier;
                t[usize::from(!has) * 2 + usize::from(base != alt)] += 1;
            }
            if t[0] + t[1] < LINKAGE_MIN_READS || t[2] + t[3] < LINKAGE_MIN_READS {
                continue;
            }
            examined += 1;
            let with = t[0] as f64 / (t[0] + t[1]) as f64;
            let without = t[2] as f64 / (t[2] + t[3]) as f64;
            if with <= without {
                continue;
            }
            let p_value = stats::fisher_upper(t[0], t[1], t[2], t[3]);
            if best.is_none_or(|b| p_value < b.0) {
                best = Some((p_value, p, t));
            }
        }
    }
    let Some((p, snv, t)) = best else {
        return Ok(None);
    };
    let corrected = p * examined as f64 * indel_tests as f64;
    if corrected > cfg.alpha {
        return Ok(None);
    }
    Ok(Some(format!(
        "{}:{}/{}:{}/{}:{corrected:.2e}",
        snv + 1,
        t[0],
        t[0] + t[1],
        t[2],
        t[2] + t[3]
    )))
}

/// Alternate molecules an SNV needs before its geometry filters are tested for an exemption.
const EXEMPT_MIN_COUNT: usize = 5;
/// Molecules with the partner allele, and molecules over the partner on each side, needed.
const EXEMPT_MIN_READS: usize = 5;
/// Share of the SNV's molecules over a partner that must carry the partner allele.
const EXEMPT_MIN_CARRIED: f64 = 0.5;
/// Share of the other molecules over a partner that may carry it, as a fraction of the carried share.
const EXEMPT_MAX_OUTSIDE: f64 = 0.2;

/// The scarcer strand must hold at least this share of the alternate molecules the other
/// molecules' split predicts there. A haplotype's geometry thins one strand; an error of one
/// strand, which recurs on the same damaged reads with its neighbours, all but empties it.
const EXEMPT_MIN_BALANCE: f64 = 0.1;

/// A short-read SNV that only the read-geometry filters (`STRAND_BIAS`, `READ_END`) stop, with
/// enough molecules and allele fraction for linkage to say something, seen on both strands.
/// Long reads span divergent stretches instead of being clipped there, and their systematic
/// errors come as strand-specific pairs of neighbouring bases on the same reads, so linkage
/// there exempted only errors (Nanopore quick set: five more pure-control calls, no truth).
pub(crate) fn exemption_eligible(
    cfg: &CallerConfig,
    filters: &[&str],
    count: usize,
    depth: usize,
    strand_balance: f64,
) -> bool {
    cfg.reads == crate::config::ReadKind::Short
        && strand_balance >= EXEMPT_MIN_BALANCE
        && !filters.is_empty()
        && filters
            .iter()
            .all(|f| matches!(*f, "STRAND_BIAS" | "READ_END"))
        && count >= EXEMPT_MIN_COUNT
        && count as f64 >= LINKAGE_MIN_AF * depth as f64
}

/// The partner that exempts an SNV from the read-geometry filters.
pub(crate) struct SiteLink {
    /// Zero-based position and base of the partner allele.
    partner: (i64, u8),
    /// The SNV's molecules that carry the partner, and those over it.
    with: (usize, usize),
    /// The same among the other molecules.
    without: (usize, usize),
    corrected: f64,
}

impl SiteLink {
    pub(crate) fn info(&self) -> String {
        format!(
            "{}{}:{}/{}:{}/{}:{:.2e}",
            self.partner.0 + 1,
            self.partner.1 as char,
            self.with.0,
            self.with.1,
            self.without.0,
            self.without.1,
            self.corrected
        )
    }
}

/// What one molecule shows over the window around an SNV.
#[derive(Default)]
struct WindowMolecule {
    /// Shows the SNV's allele; `None` when its reads disagree at the site.
    alternate: Option<bool>,
    /// Aligned blocks, zero-based half-open.
    blocks: Vec<(i64, i64)>,
    /// Confident non-reference bases.
    differences: Vec<(i64, u8)>,
}

impl WindowMolecule {
    fn covers(&self, p: i64) -> bool {
        self.blocks.iter().any(|&(s, e)| s <= p && p < e)
    }
}

/// Haplotype linkage for an SNV held by the read-geometry filters. A minor haplotype's reads
/// differ from the others in how they align: clipped where they stop matching in a divergent
/// stretch, or from only one of two overlapping amplicons. That can make its alleles look
/// strand- or read-end-biased; but its alleles travel together on the same molecules, and an
/// artefact's do not. Partners are the confident non-reference bases within
/// [`LINKAGE_WINDOW`] that at least [`EXEMPT_MIN_READS`] of the SNV's molecules carry, with an
/// overall share between half and twice the SNV's; each is tested by a one-sided Fisher exact
/// test of the SNV's molecules against the others for carrying it, corrected for the partners
/// examined and the SNV tests in the genome. The best passes when its corrected p is below
/// `alpha`, at least half of the SNV's molecules over it carry it, and the others carry it at
/// most a fifth as often: two artefacts that merely share damaged reads, or a strand, do not
/// travel together that closely.
pub(crate) fn snv_linkage(
    pileup: &Pileup,
    ctx: &ChunkContext,
    pos: u64,
    alt: u8,
) -> Option<SiteLink> {
    let (cfg, chunk) = (ctx.cfg, ctx.chunk);
    let seq = chunk.seq;
    let site = pos as i64;
    let (lo, hi) = (site - LINKAGE_WINDOW, site + LINKAGE_WINDOW + 1);
    let primer = ctx.primers.interval(chunk.id, pos);
    let contig_primers = ctx.primers.of_contig(chunk.id);
    let long_reads = cfg.reads == ReadKind::Long;
    let mut molecules: KeyMap<WindowMolecule> = KeyMap::default();
    let mut scratch = Vec::new();
    for aln in pileup.alignments() {
        let Some(qpos) = aln.qpos() else {
            continue;
        };
        let rec = aln.record();
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates)
            || primer.is_some_and(|p| bam_io::from_primer(&rec, p))
        {
            continue;
        }
        let junction = if long_reads {
            bam_io::junction_bounds(&rec)
        } else {
            (0, rec.seq_len())
        };
        let (read_seq, qualities) = (rec.seq(), rec.qual());
        if qpos >= qualities.len()
            || qpos < junction.0
            || qpos >= junction.1
            || !bam_io::usable_bq(qualities[qpos], cfg.min_baseq)
        {
            continue;
        }
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            bam_io::aligned_span(&rec)
        };
        let shows = read_seq[qpos].to_ascii_uppercase() == alt;
        let m = molecules
            .entry(molecule_key(&mut scratch, &rec))
            .or_default();
        m.alternate = match m.alternate {
            Some(x) if x != shows => None,
            None if !m.blocks.is_empty() => None,
            _ => Some(shows),
        };
        let (mut ref_pos, mut query_pos) = (rec.pos(), 0usize);
        for op in rec.cigar().iter() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    let n = i64::from(n);
                    let (s, e) = (ref_pos.max(lo), (ref_pos + n).min(hi));
                    if s < e {
                        m.blocks.push((s, e));
                    }
                    for p in s..e {
                        if bam_io::in_primer_end(contig_primers, span, p as u64) {
                            continue;
                        }
                        let q = query_pos + (p - ref_pos) as usize;
                        if q >= qualities.len() || q >= read_seq.len() {
                            break;
                        }
                        if q < junction.0 || q >= junction.1 {
                            continue;
                        }
                        let b = read_seq[q].to_ascii_uppercase();
                        if p != site
                            && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                            && matches!(b, b'A' | b'C' | b'G' | b'T')
                            && b != seq[p as usize].to_ascii_uppercase()
                        {
                            m.differences.push((p, b));
                        }
                    }
                    ref_pos += n;
                    query_pos += n as usize;
                }
                Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += i64::from(n),
                Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
    }
    let (mut carriers, mut others): (Vec<WindowMolecule>, Vec<WindowMolecule>) = molecules
        .into_values()
        .filter(|m| m.alternate.is_some())
        .partition(|m| m.alternate == Some(true));
    for m in carriers.iter_mut().chain(others.iter_mut()) {
        m.differences.sort_unstable();
        m.differences.dedup();
    }
    let af = carriers.len() as f64 / (carriers.len() + others.len()).max(1) as f64;
    let mut candidates: HashMap<(i64, u8), usize> = HashMap::new();
    for m in &carriers {
        for &d in &m.differences {
            *candidates.entry(d).or_default() += 1;
        }
    }
    let mut candidates: Vec<(i64, u8)> = candidates
        .into_iter()
        .filter(|&(_, n)| n >= EXEMPT_MIN_READS)
        .map(|(d, _)| d)
        .collect();
    candidates.sort_unstable();
    let tally = |group: &[WindowMolecule], d: (i64, u8)| {
        group.iter().fold((0, 0), |(with, over), m| {
            if m.covers(d.0) {
                (
                    with + usize::from(m.differences.binary_search(&d).is_ok()),
                    over + 1,
                )
            } else {
                (with, over)
            }
        })
    };
    let mut examined = 0u64;
    let mut best: Option<SiteLink> = None;
    for d in candidates {
        let (with, without) = (tally(&carriers, d), tally(&others, d));
        if with.1 < EXEMPT_MIN_READS || without.1 < EXEMPT_MIN_READS {
            continue;
        }
        let share = (with.0 + without.0) as f64 / (with.1 + without.1) as f64;
        if share < 0.5 * af || share > (2.0 * af).min(0.95) {
            continue;
        }
        examined += 1;
        let carried = with.0 as f64 / with.1 as f64;
        let outside = without.0 as f64 / without.1 as f64;
        if carried < EXEMPT_MIN_CARRIED || outside > EXEMPT_MAX_OUTSIDE * carried {
            continue;
        }
        let p = fisher((with.0, with.1), (without.0, without.1));
        if best.as_ref().is_none_or(|b| p < b.corrected) {
            best = Some(SiteLink {
                partner: d,
                with,
                without,
                corrected: p,
            });
        }
    }
    let mut best = best?;
    best.corrected = (best.corrected * examined as f64 * ctx.ntests as f64).min(1.0);
    (best.corrected <= cfg.alpha).then_some(best)
}

/// Long reads: a partner allele needs this many reads, and so do the other reads at its position.
const HAP_MIN_READS: usize = 5;
/// Long reads: the share of the partner allele's reads that carry the indel must be at least this
/// fraction of the share of the other reads that fit the reference there. A read fits the allele
/// of its own haplotype about as often as the others fit theirs (the rest show another indel
/// error at the site or cannot be told), so a real indel gives nearly the same share, and an
/// error only its own rate.
const HAP_MIN_CARRIED: f64 = 0.5;
/// Long reads: the indel's share among reads without the partner allele, at most this fraction
/// of its share among reads with it.
const HAP_MAX_OUTSIDE: f64 = 0.2;
/// Long reads: positions this close to the indel's homopolymer run (or its span) change the
/// context the indel error rate depends on; they are checked but never used as partners.
const HAP_CONTEXT_REACH: usize = 3;
/// Long reads: partners lie at least this far from the run, beyond where an aligner writes one
/// error as an indel and a compensating change beside it.
const HAP_MIN_DISTANCE: usize = 20;
/// Long reads: uncorrected p below which a variant beside the run counts as linked to the indel.
const HAP_CONTEXT_ALPHA: f64 = 1e-3;
/// Long reads: the same fraction when a variant beside the run is linked to the indel (the
/// haplotype has another run there, with its own error rate).
const HAP_CONTEXT_MIN_CARRIED: f64 = 0.8;
/// Long reads: no partner is sought farther than this from the indel.
const HAP_MAX_REACH: usize = 50_000;
/// Long reads: a read must cover this many bases on each side of a partner indel to say whether
/// it carries it (the aligner leaves out indels beside a clip or the read end).
const HAP_INDEL_MARGIN: i64 = 10;

/// Long-read linkage evidence for a held small indel (see [`haplotype_linkage`]).
pub(crate) struct HapLink {
    /// The partner allele: one-based position, then the base, or `+`/`-` and the bases of an
    /// indel, with `~` before them when the partner group is the reads without that indel.
    pub(crate) partner: String,
    /// Reads with the partner allele that carry the indel, and all reads with it.
    pub(crate) with: (usize, usize),
    /// The same among the other reads at the partner's position.
    pub(crate) without: (usize, usize),
    /// Those other reads that fit the reference at the indel.
    pub(crate) without_reference: usize,
    pub(crate) corrected: f64,
}

impl HapLink {
    pub(crate) fn info(&self) -> String {
        format!(
            "{}:{}/{}:{}/{}:{}:{:.2e}",
            self.partner,
            self.with.0,
            self.with.1,
            self.without.0,
            self.without.1,
            self.without_reference,
            self.corrected
        )
    }
}

/// A long-read indel of one or two bases that only the control rule holds back.
pub(crate) fn haplotype_linkage_eligible(c: &IndelCandidate) -> bool {
    c.filters.len() == 1 && c.filters[0] == "SMALL_INDEL_NEEDS_CONTROL"
}

/// Whether reads with the partner allele carry the indel more often than the others.
fn enriched(with: (usize, usize), without: (usize, usize)) -> bool {
    with.0 * without.1 > without.0 * with.1
}

fn fisher(with: (usize, usize), without: (usize, usize)) -> f64 {
    stats::fisher_upper(with.0, with.1 - with.0, without.0, without.1 - without.0)
}

/// One way of splitting the reads at a partner: those with the allele, and the others.
struct Split {
    pos: usize,
    allele: String,
    with: (usize, usize),
    without: (usize, usize),
    without_reference: usize,
}

/// Long reads: an error indel is scattered over the reads of every haplotype, a real one sits on
/// the reads of one haplotype, which carry that haplotype's other alleles too, often kilobases
/// away. Partners are the substitutions common in the sample (at least 3 reads and 1% at a
/// position) and the other candidate indels, at least [`HAP_MIN_DISTANCE`] bases from the indel,
/// on the reads over it. Each is tested as its allele (the reads with that base, or with or
/// without that indel: a haplotype, or the reference side of one) against the other reads at its
/// position, for carrying the indel (one-sided Fisher exact test, corrected for the partners
/// examined and for the candidate indels of one or two bases in the genome, any of which could
/// be tested). The best significant partner rescues the indel if its reads carry the indel
/// nearly as often as the other reads fit the reference ([`HAP_MIN_CARRIED`]) and the indel is at
/// most a fifth as common among those other reads. A variant beside the indel's homopolymer run
/// changes the run on its haplotype, and with it the error rate there: such positions are never
/// partners, and when one of them is linked to the indel the carried share must be higher
/// ([`HAP_CONTEXT_MIN_CARRIED`]). An indel that is the only difference of its haplotype over
/// more than a read length has no partner and stays held. Returns the evidence when it rescues.
// The chunk's reader and reference, as for the short-read linkage test.
#[allow(clippy::too_many_arguments)]
pub(crate) fn haplotype_linkage(
    bam: &mut bam::IndexedReader,
    tid: u32,
    contig: &str,
    seq: &[u8],
    c: &IndelCandidate,
    carriers: &KeyMap<Shows>,
    model: &IndelModel,
    primers: &Intervals,
    cfg: &CallerConfig,
) -> Result<Option<HapLink>> {
    let contig_primers = primers.of_contig(contig);
    let long_reads = cfg.reads == ReadKind::Long;
    let anchor = c.pos as usize - 1;
    let af = c.count as f64 / c.depth as f64;
    // The indel's run, or its span; the reach around it where a variant changes the context;
    // and the stretch inside which no partner is taken.
    let run_end = anchor + 1 + c.hrun.1.max(c.reference.len().max(c.alternate.len()) - 1);
    let context = (
        anchor.saturating_sub(HAP_CONTEXT_REACH),
        run_end + HAP_CONTEXT_REACH,
    );
    let in_context = |p: usize| p >= context.0 && p < context.1;
    let excluded = (
        anchor.saturating_sub(HAP_MIN_DISTANCE),
        run_end + HAP_MIN_DISTANCE,
    );
    let band = |share: f64| share >= 0.5 * af && share <= (2.0 * af).min(0.95);
    let (lo, hi) = (
        anchor.saturating_sub(HAP_MAX_REACH),
        run_end + HAP_MAX_REACH,
    );
    // The partner allele may be the reference base, at a position where the substitution is
    // common, so every listed position is read; inside the context reach, for the context check.
    let mut positions: Vec<usize> = model
        .common_between(tid, lo as u32, hi as u32)
        .iter()
        .map(|e| e.0 as usize)
        .filter(|&p| in_context(p) || p < excluded.0 || p >= excluded.1)
        .collect();
    positions.dedup();
    let indels: Vec<&Event> = model
        .candidates(tid)
        .iter()
        .filter(|o| {
            o.event.start >= lo
                && o.event.start < hi
                && (o.span_end < excluded.0 || o.event.start >= excluded.1)
                && !o.shifted
                && o.raw as usize >= HAP_MIN_READS
        })
        .map(|o| &o.event)
        .collect();
    if positions.is_empty() && indels.is_empty() {
        return Ok(None);
    }
    // Per position: reads by base (A, C, G, T) and by what they show at the indel (reference,
    // the indel, something else); per partner indel: reads without and with it, the same way.
    let mut tally = vec![[[0usize; 3]; 4]; positions.len()];
    let mut indel_tally = vec![[[0usize; 3]; 2]; indels.len()];
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => Some(0usize),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };
    bam.fetch((tid, anchor as i64, run_end as i64))?;
    let mut scratch = Vec::new();
    let mut seen: KeyMap<()> = KeyMap::default();
    let mut events: Vec<Event> = Vec::new();
    for rec in bam.records() {
        let rec = rec?;
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
            continue;
        }
        let key = molecule_key(&mut scratch, &rec);
        let Some(&shows) = carriers.get(&key) else {
            continue;
        };
        let state = match shows {
            Shows::Reference => 0,
            Shows::Allele => 1,
            _ => 2,
        };
        // A molecule counts once, through its first alignment over the indel.
        if seen.insert(key, ()).is_some() {
            continue;
        }
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            bam_io::aligned_span(&rec)
        };
        let junction = if long_reads {
            bam_io::junction_bounds(&rec)
        } else {
            (0, rec.seq_len())
        };
        if bam_io::in_primer_end(contig_primers, span, anchor as u64) {
            continue;
        }
        let (read_seq, qualities) = (rec.seq(), rec.qual());
        let (mut ref_pos, mut query_pos) = (rec.pos(), 0usize);
        for op in rec.cigar().iter() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    let (start, end) = (ref_pos as usize, (ref_pos + i64::from(n)) as usize);
                    let from = positions.partition_point(|&p| p < start);
                    for (i, &p) in positions.iter().enumerate().skip(from) {
                        if p >= end {
                            break;
                        }
                        if bam_io::in_primer_end(contig_primers, span, p as u64) {
                            continue;
                        }
                        let q = query_pos + (p - start);
                        if q < qualities.len()
                            && q >= junction.0
                            && q < junction.1
                            && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                        {
                            if let Some(b) = code(read_seq[q]) {
                                tally[i][b][state] += 1;
                            }
                        }
                    }
                    ref_pos += i64::from(n);
                    query_pos += n as usize;
                }
                Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += i64::from(n),
                Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        // Partner indels the read reaches across, with a margin on both sides.
        let (first, last) = (rec.pos() + HAP_INDEL_MARGIN, ref_pos - HAP_INDEL_MARGIN);
        let from = indels.partition_point(|e| (e.start as i64) < first);
        if indels.get(from).is_some_and(|e| (e.start as i64) < last) {
            events.clear();
            cigar_events_at(&rec, seq, cfg.max_indel_len, &mut 0, |e, q| {
                if q >= junction.0
                    && q < junction.1
                    && !bam_io::in_primer_end(contig_primers, span, e.start as u64)
                {
                    events.extend(left_aligned(&e, seq));
                }
            });
            events.sort_unstable();
            for (k, e) in indels.iter().enumerate().skip(from) {
                if e.start as i64 >= last {
                    break;
                }
                if (e.end() as i64) < last
                    && !bam_io::in_primer_end(contig_primers, span, e.start as u64)
                {
                    let shows = events.binary_search(e).is_ok();
                    indel_tally[k][usize::from(shows)][state] += 1;
                }
            }
        }
    }
    let mut splits: Vec<Split> = Vec::new();
    // A group of reads split off at a partner, against the rest there.
    let split = |pos: usize, allele: String, group: &[usize; 3], all: &[usize; 3]| Split {
        pos,
        allele,
        with: (group[1], group.iter().sum()),
        without: (
            all[1] - group[1],
            all.iter().sum::<usize>() - group.iter().sum::<usize>(),
        ),
        without_reference: all[0] - group[0],
    };
    let total = |t: &[[usize; 3]]| {
        t.iter().fold([0usize; 3], |mut a, x| {
            (0..3).for_each(|k| a[k] += x[k]);
            a
        })
    };
    for (&p, t) in positions.iter().zip(&tally) {
        let all = total(t);
        for (b, x) in t.iter().enumerate() {
            splits.push(split(p, (b"ACGT"[b] as char).to_string(), x, &all));
        }
    }
    for (e, t) in indels.iter().zip(&indel_tally) {
        let bases = String::from_utf8_lossy(e.bases()).into_owned();
        let sign = if e.is_insertion() { '+' } else { '-' };
        let all = total(t);
        splits.push(split(e.start, format!("{sign}{bases}"), &t[1], &all));
        splits.push(split(e.start, format!("~{sign}{bases}"), &t[0], &all));
    }
    let meets = |s: &Split, min_carried: f64| {
        let carried = s.with.0 as f64 / s.with.1 as f64;
        let outside = s.without.0 as f64 / s.without.1 as f64;
        let fit = s.without_reference as f64 / s.without.1 as f64;
        carried >= min_carried * fit && outside <= HAP_MAX_OUTSIDE * carried
    };
    let mut examined = 0u64;
    let mut linked_context = false;
    // The best partner of all, and the best that meets the carrier conditions, by p.
    let mut best: Option<(f64, &Split)> = None;
    let mut best_meeting: Option<(f64, &Split)> = None;
    for s in &splits {
        let (with, without) = (s.with, s.without);
        if with.1 < HAP_MIN_READS || without.1 < HAP_MIN_READS {
            continue;
        }
        let share = with.1 as f64 / (with.1 + without.1) as f64;
        if in_context(s.pos) {
            // A variant beside the run: is its haplotype the one that shows the indel?
            if share >= 0.5 * af
                && share <= 0.95
                && enriched(with, without)
                && fisher(with, without) < HAP_CONTEXT_ALPHA
            {
                linked_context = true;
            }
            continue;
        }
        if !band(share) {
            continue;
        }
        examined += 1;
        if !enriched(with, without) {
            continue;
        }
        let p_value = fisher(with, without);
        if best.is_none_or(|x| p_value < x.0) {
            best = Some((p_value, s));
        }
        if meets(s, HAP_MIN_CARRIED) && best_meeting.is_none_or(|x| p_value < x.0) {
            best_meeting = Some((p_value, s));
        }
    }
    let min_carried = if linked_context {
        HAP_CONTEXT_MIN_CARRIED
    } else {
        HAP_MIN_CARRIED
    };
    let Some((p, s)) = best_meeting.or(best) else {
        return Ok(None);
    };
    let corrected = (p * examined as f64 * model.small_candidates.max(1) as f64).min(1.0);
    if corrected > cfg.alpha || !meets(s, min_carried) {
        return Ok(None);
    }
    Ok(Some(HapLink {
        partner: format!("{}{}", s.pos + 1, s.allele),
        with: s.with,
        without: s.without,
        without_reference: s.without_reference,
        corrected,
    }))
}
