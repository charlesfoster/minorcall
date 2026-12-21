//! Haplotype linkage: rescue for indels the error test rejected, and exemption from the
//! read-geometry filters for SNVs.

use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::config::{CallerConfig, ReadKind};
use crate::indel::{cigar_events_at, left_aligned, Event};
use crate::indel_caller::{Shows, INDEL_WIDENING_MAX_AF};
use crate::indel_candidate::IndelCandidate;
use crate::indel_model::IndelModel;
use crate::pileup::ColumnPileup;
use crate::read_identity::{molecule_key_at, KeyMap};
use crate::reference::Intervals;
use crate::stats;
use anyhow::Result;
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

/// A short-read indel only the error test stopped, below the allele fraction at which
/// the widening no longer applies. Long reads use [`haplotype_linkage_batch`] instead.
pub(crate) fn linkage_eligible(cfg: &CallerConfig, c: &IndelCandidate) -> bool {
    cfg.reads == ReadKind::Short
        && !c.filters.is_empty()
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
    let mut rec = bam::Record::new();
    while let Some(res) = bam.read(&mut rec) {
        res?;
        let voff = bam.tell();
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
            continue;
        }
        let key = molecule_key_at(&mut scratch, &rec, Some(voff));
        let Some(&shows) = carriers.get(&key) else {
            continue;
        };
        let carrier = shows == Shows::Allele;
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            bam_io::aligned_span(&rec)
        };
        let primer_mask = bam_io::primer_mask_for_record(contig_primers, &rec, span, long_reads);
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
                        if bam_io::in_primer_mask(primer_mask, p as u64) {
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
    (forward, reverse): (usize, usize),
    depth: usize,
    strand_balance: f64,
) -> bool {
    if !cfg.linkage_rescue
        || cfg.reads != crate::config::ReadKind::Short
        || strand_balance < EXEMPT_MIN_BALANCE
        || filters.is_empty()
        || count < EXEMPT_MIN_COUNT
        || (count as f64) < LINKAGE_MIN_AF * depth as f64
    {
        return false;
    }
    if filters
        .iter()
        .all(|f| matches!(*f, "STRAND_BIAS" | "READ_END"))
    {
        return true;
    }
    forward >= 2
        && reverse >= 2
        && filters
            .iter()
            .all(|f| matches!(*f, "STRAND_BIAS" | "READ_END" | "ERROR_TEST"))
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
    /// Whether this molecule was observed on the forward / reverse strand at the site.
    has_fw: bool,
    has_rv: bool,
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
/// travel together that closely. At least `min_partners` must pass (see [`enough_partners`]).
pub(crate) fn snv_linkage(
    pileup: &ColumnPileup,
    ctx: &ChunkContext,
    pos: u64,
    alt: u8,
    require_two_stranded_partner: bool,
    min_partners: usize,
) -> Option<SiteLink> {
    let (cfg, chunk) = (ctx.cfg, ctx.chunk);
    let seq = chunk.seq;
    let site = pos as i64;
    let (lo, hi) = (site - LINKAGE_WINDOW, site + LINKAGE_WINDOW + 1);
    let contig_primers = ctx.primers.of_contig(chunk.id);
    let long_reads = cfg.reads == ReadKind::Long;
    let mut molecules: KeyMap<WindowMolecule> = KeyMap::default();
    for aln in pileup.entries() {
        let Some(qpos) = aln.qpos else {
            continue;
        };
        let rec = aln.record;
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            (rec.pos().max(0) as u64, aln.end_pos)
        };
        let primer_mask = bam_io::primer_mask_for_record(contig_primers, rec, span, long_reads);
        if bam_io::is_unusable(rec, cfg.min_mapq, cfg.exclude_duplicates)
            || bam_io::in_primer_mask(primer_mask, pos)
        {
            continue;
        }
        let junction = if long_reads {
            bam_io::junction_bounds(rec)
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
        let shows = read_seq[qpos].to_ascii_uppercase() == alt;
        let m = molecules.entry(aln.molecule).or_default();
        m.alternate = match m.alternate {
            Some(x) if x != shows => None,
            None if !m.blocks.is_empty() => None,
            _ => Some(shows),
        };
        if rec.is_reverse() {
            m.has_rv = true;
        } else {
            m.has_fw = true;
        }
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
                        if bam_io::in_primer_mask(primer_mask, p as u64) {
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
        group.iter().fold((0, 0, 0, 0), |(with, over, fw, rv), m| {
            if m.covers(d.0) {
                let has = m.differences.binary_search(&d).is_ok();
                (
                    with + usize::from(has),
                    over + 1,
                    fw + usize::from(has && m.has_fw),
                    rv + usize::from(has && m.has_rv),
                )
            } else {
                (with, over, fw, rv)
            }
        })
    };
    let mut examined = 0u64;
    let mut passing: Vec<SiteLink> = Vec::new();
    for d in candidates {
        if require_two_stranded_partner && (d.0 - site).unsigned_abs() < HAP_MIN_DISTANCE as u64 {
            continue;
        }
        let (w_alt, w_over, w_fw, w_rv) = tally(&carriers, d);
        let (o_alt, o_over, o_fw, o_rv) = tally(&others, d);
        let (with, without) = ((w_alt, w_over), (o_alt, o_over));
        if with.1 < EXEMPT_MIN_READS || without.1 < EXEMPT_MIN_READS {
            continue;
        }
        let share = (with.0 + without.0) as f64 / (with.1 + without.1) as f64;
        if share < 0.5 * af || share > (2.0 * af).min(0.95) {
            continue;
        }
        examined += 1;
        if require_two_stranded_partner
            && (w_fw + o_fw < 2 || w_rv + o_rv < 2 || w_fw == 0 || w_rv == 0)
        {
            continue;
        }
        let carried = with.0 as f64 / with.1 as f64;
        let outside = without.0 as f64 / without.1 as f64;
        if carried < EXEMPT_MIN_CARRIED || outside > EXEMPT_MAX_OUTSIDE * carried {
            continue;
        }
        let p = fisher((with.0, with.1), (without.0, without.1));
        passing.push(SiteLink {
            partner: d,
            with,
            without,
            corrected: p,
        });
    }
    enough_partners(passing, examined, ctx.ntests as f64, cfg.alpha, min_partners)
}

/// Partners an SNV below [`LINKAGE_MIN_AF`] needs: one pair of linked alleles can be a single
/// event (an early amplification error copied with its neighbour, or one misaligned stretch); a
/// strain's alleles are linked to many.
pub(crate) const BELOW_FLOOR_PARTNERS: usize = 2;

/// The best partner (smallest p, the first of equals), its p corrected for the `examined`
/// partners and the `ntests` tests, when it is at most `alpha` and at least `min_partners`
/// partners pass that correction at positions [`HAP_MIN_DISTANCE`] or more apart, so that one
/// cluster of differences counts once. `passing` holds the partners that met the other rules, with
/// their uncorrected p in `corrected`.
fn enough_partners(
    mut passing: Vec<SiteLink>,
    examined: u64,
    ntests: f64,
    alpha: f64,
    min_partners: usize,
) -> Option<SiteLink> {
    passing.sort_by(|a, b| a.corrected.total_cmp(&b.corrected));
    let mut chosen: Vec<i64> = Vec::new();
    let mut best = None;
    for mut link in passing {
        link.corrected = (link.corrected * examined as f64 * ntests).min(1.0);
        if link.corrected > alpha {
            break;
        }
        if chosen
            .iter()
            .all(|&p| (p - link.partner.0).unsigned_abs() >= HAP_MIN_DISTANCE as u64)
        {
            chosen.push(link.partner.0);
            if best.is_none() {
                best = Some(link);
            }
            if chosen.len() >= min_partners {
                break;
            }
        }
    }
    best.filter(|_| chosen.len() >= min_partners)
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
pub(crate) const HAP_MAX_REACH: usize = 50_000;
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

/// A long-read indel held only by the control rule and/or the error test. When the error test
/// stopped it, it must also meet the linkage count and allele-fraction floors.
pub(crate) fn haplotype_linkage_eligible(cfg: &CallerConfig, c: &IndelCandidate) -> bool {
    if cfg.reads != ReadKind::Long || c.filters.is_empty() {
        return false;
    }
    if c.filters.len() == 1 && c.filters[0] == "SMALL_INDEL_NEEDS_CONTROL" {
        return true;
    }
    c.filters
        .iter()
        .all(|f| matches!(*f, "ERROR_TEST" | "SMALL_INDEL_NEEDS_CONTROL"))
        && c.count >= LINKAGE_MIN_COUNT
        && c.count as f64 >= LINKAGE_MIN_AF * c.depth as f64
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

/// Select a long-read indel rescue from the observed partner splits.
fn haplotype_linkage_from_splits(
    splits: &[Split],
    af: f64,
    af_clean: f64,
    context: (usize, usize),
    tests: f64,
    alpha: f64,
) -> Option<HapLink> {
    let in_context = |p: usize| p >= context.0 && p < context.1;
    let band = |share: f64| share >= 0.5 * af && share <= (2.0 * af_clean).min(0.95);
    let meets = |s: &Split, min_carried: f64| {
        let carried = s.with.0 as f64 / s.with.1 as f64;
        let outside = s.without.0 as f64 / s.without.1 as f64;
        let fit = s.without_reference as f64 / s.without.1 as f64;
        carried >= min_carried * fit && outside <= HAP_MAX_OUTSIDE * carried
    };
    // Establish the required support before ranking partners: the strongest p-value
    // can belong to a partner that fails the stricter context-dependent rule.
    let linked_context = splits.iter().any(|s| {
        if !in_context(s.pos) || s.with.1 < HAP_MIN_READS || s.without.1 < HAP_MIN_READS {
            return false;
        }
        let share = s.with.1 as f64 / (s.with.1 + s.without.1) as f64;
        share >= 0.5 * af
            && share <= 0.95
            && enriched(s.with, s.without)
            && fisher(s.with, s.without) < HAP_CONTEXT_ALPHA
    });
    let min_carried = if linked_context {
        HAP_CONTEXT_MIN_CARRIED
    } else {
        HAP_MIN_CARRIED
    };
    let mut examined = 0u64;
    let mut best: Option<(f64, &Split)> = None;
    for s in splits {
        let (with, without) = (s.with, s.without);
        if with.1 < HAP_MIN_READS || without.1 < HAP_MIN_READS {
            continue;
        }
        let share = with.1 as f64 / (with.1 + without.1) as f64;
        if in_context(s.pos) || !band(share) {
            continue;
        }
        examined += 1;
        if !enriched(with, without) || !meets(s, min_carried) {
            continue;
        }
        let p_value = fisher(with, without);
        if best.is_none_or(|x| p_value < x.0) {
            best = Some((p_value, s));
        }
    }
    let (p, s) = best?;
    let corrected = (p * examined as f64 * tests).min(1.0);
    if corrected <= alpha && meets(s, min_carried) {
        Some(HapLink {
            partner: format!("{}{}", s.pos + 1, s.allele),
            with: s.with,
            without: s.without,
            without_reference: s.without_reference,
            corrected,
        })
    } else {
        None
    }
}

/// Long reads: batch [`haplotype_linkage`] over all eligible candidates in a chunk using one BAM
/// fetch per bounded batch instead of fetching once per candidate. Results are identical to
/// evaluating each candidate independently.
#[allow(clippy::too_many_arguments)]
pub(crate) fn haplotype_linkage_batch(
    bam: &mut bam::IndexedReader,
    tid: u32,
    contig: &str,
    seq: &[u8],
    items: &[(&IndelCandidate, &KeyMap<Shows>)],
    model: &IndelModel,
    primers: &Intervals,
    cfg: &CallerConfig,
) -> Result<Vec<Option<HapLink>>> {
    let mut results: Vec<Option<HapLink>> = (0..items.len()).map(|_| None).collect();
    if items.is_empty() {
        return Ok(results);
    }
    let contig_primers = primers.of_contig(contig);
    let long_reads = cfg.reads == ReadKind::Long;
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by_key(|&i| items[i].0.pos);
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => Some(0usize),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };

    let mut pos_start = 0usize;
    while pos_start < order.len() {
        // Choose a batch whose tally tables fit comfortably in memory.
        let first_c = items[order[pos_start]].0;
        let probe_lo = (first_c.pos as usize - 1).saturating_sub(HAP_MAX_REACH);
        let probe_hi = first_c.pos as usize + HAP_MAX_REACH + 10_000;
        let est_partners = model
            .common_between(tid, probe_lo as u32, probe_hi as u32)
            .len()
            + model.candidates(tid).len().min(2000);
        let batch_cap = (200_000 / est_partners.max(1)).clamp(1, 256);
        let batch = &order[pos_start..(pos_start + batch_cap).min(order.len())];
        pos_start += batch.len();

        struct Slot<'a> {
            out_idx: usize,
            c: &'a IndelCandidate,
            carriers: &'a KeyMap<Shows>,
            anchor: usize,
            run_end: usize,
            lo: usize,
            hi: usize,
            context: (usize, usize),
            excluded: (usize, usize),
            seen: KeyMap<()>,
            snv_tally: Vec<[[usize; 3]; 4]>,
            indel_tally: Vec<[[usize; 3]; 2]>,
        }

        let mut fetch_lo = usize::MAX;
        let mut fetch_hi = 0usize;
        let mut partner_lo = usize::MAX;
        let mut partner_hi = 0usize;
        for &idx in batch {
            let c = items[idx].0;
            let anchor = c.pos as usize - 1;
            let run_end = anchor + 1 + c.hrun.1.max(c.reference.len().max(c.alternate.len()) - 1);
            fetch_lo = fetch_lo.min(anchor);
            fetch_hi = fetch_hi.max(run_end);
            partner_lo = partner_lo.min(anchor.saturating_sub(HAP_MAX_REACH));
            partner_hi = partner_hi.max(run_end + HAP_MAX_REACH);
        }

        let mut positions: Vec<usize> = model
            .common_between(tid, partner_lo as u32, partner_hi as u32)
            .iter()
            .map(|e| e.0 as usize)
            .collect();
        positions.dedup();
        let indels: Vec<(&Event, usize)> = model
            .candidates(tid)
            .iter()
            .filter(|o| {
                o.event.start >= partner_lo
                    && o.event.start < partner_hi
                    && !o.shifted
                    && o.raw as usize >= HAP_MIN_READS
            })
            .map(|o| (&o.event, o.span_end))
            .collect();
        if positions.is_empty() && indels.is_empty() {
            continue;
        }

        let mut slots: Vec<Slot<'_>> = batch
            .iter()
            .map(|&idx| {
                let (c, carriers) = items[idx];
                let anchor = c.pos as usize - 1;
                let run_end =
                    anchor + 1 + c.hrun.1.max(c.reference.len().max(c.alternate.len()) - 1);
                Slot {
                    out_idx: idx,
                    c,
                    carriers,
                    anchor,
                    run_end,
                    lo: anchor.saturating_sub(HAP_MAX_REACH),
                    hi: run_end + HAP_MAX_REACH,
                    context: (
                        anchor.saturating_sub(HAP_CONTEXT_REACH),
                        run_end + HAP_CONTEXT_REACH,
                    ),
                    excluded: (
                        anchor.saturating_sub(HAP_MIN_DISTANCE),
                        run_end + HAP_MIN_DISTANCE,
                    ),
                    seen: KeyMap::default(),
                    snv_tally: vec![[[0usize; 3]; 4]; positions.len()],
                    indel_tally: vec![[[0usize; 3]; 2]; indels.len()],
                }
            })
            .collect();

        bam.fetch((tid, fetch_lo as i64, fetch_hi as i64))?;
        let mut record = bam::Record::new();
        let mut scratch = Vec::new();
        let mut events: Vec<Event> = Vec::new();
        let mut matched: Vec<(usize, usize)> = Vec::new();
        let mut read_snvs: Vec<(usize, usize)> = Vec::new();
        let mut read_indels: Vec<(usize, usize)> = Vec::new();

        while let Some(res) = bam.read(&mut record) {
            res?;
            let voff = bam.tell();
            if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates) {
                continue;
            }
            let rec_start = record.pos().max(0) as usize;
            let rec_ref_len: usize = record
                .raw_cigar()
                .iter()
                .map(|&op| match op & 0xf {
                    0 | 2 | 3 | 7 | 8 => (op >> 4) as usize,
                    _ => 0,
                })
                .sum();
            let rec_end = rec_start + rec_ref_len;
            let key = molecule_key_at(&mut scratch, &record, Some(voff));
            let span = if contig_primers.is_empty() {
                (0, 0)
            } else {
                bam_io::aligned_span(&record)
            };
            let primer_mask = bam_io::primer_mask_for_record(contig_primers, &record, span, long_reads);
            matched.clear();
            for (si, slot) in slots.iter_mut().enumerate() {
                if slot.anchor >= rec_end {
                    break;
                }
                if slot.run_end <= rec_start {
                    continue;
                }
                let Some(&shows) = slot.carriers.get(&key) else {
                    continue;
                };
                if slot.seen.insert(key, ()).is_some() {
                    continue;
                }
                if bam_io::in_primer_mask(primer_mask, slot.anchor as u64) {
                    continue;
                }
                let state = match shows {
                    Shows::Reference => 0,
                    Shows::Allele => 1,
                    _ => 2,
                };
                matched.push((si, state));
            }
            if matched.is_empty() {
                continue;
            }

            let junction = if long_reads {
                bam_io::junction_bounds(&record)
            } else {
                (0, record.seq_len())
            };
            let (read_seq, qualities) = (record.seq(), record.qual());
            let (mut ref_pos, mut query_pos) = (record.pos(), 0usize);
            read_snvs.clear();
            for op in record.cigar().iter() {
                match *op {
                    Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                        let (start, end) = (ref_pos as usize, (ref_pos + i64::from(n)) as usize);
                        let from = positions.partition_point(|&p| p < start);
                        for (i, &p) in positions.iter().enumerate().skip(from) {
                            if p >= end {
                                break;
                            }
                            if bam_io::in_primer_mask(primer_mask, p as u64) {
                                continue;
                            }
                            let q = query_pos + (p - start);
                            if q < qualities.len()
                                && q >= junction.0
                                && q < junction.1
                                && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                            {
                                if let Some(b) = code(read_seq[q]) {
                                    read_snvs.push((i, b));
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
            read_indels.clear();
            let (first, last) = (record.pos() + HAP_INDEL_MARGIN, ref_pos - HAP_INDEL_MARGIN);
            let from = indels.partition_point(|&(e, _)| (e.start as i64) < first);
            if indels.get(from).is_some_and(|&(e, _)| (e.start as i64) < last) {
                events.clear();
                cigar_events_at(&record, seq, cfg.max_indel_len, &mut 0, |e, q| {
                    if q >= junction.0
                        && q < junction.1
                        && !bam_io::in_primer_mask(primer_mask, e.start as u64)
                    {
                        events.extend(left_aligned(&e, seq));
                    }
                });
                events.sort_unstable();
                for (k, &(e, _)) in indels.iter().enumerate().skip(from) {
                    if e.start as i64 >= last {
                        break;
                    }
                    if (e.end() as i64) < last
                        && !bam_io::in_primer_mask(primer_mask, e.start as u64)
                    {
                        read_indels.push((k, usize::from(events.binary_search(e).is_ok())));
                    }
                }
            }
            for &(si, state) in &matched {
                let slot = &mut slots[si];
                for &(pi, b) in &read_snvs {
                    slot.snv_tally[pi][b][state] += 1;
                }
                for &(ki, shows) in &read_indels {
                    slot.indel_tally[ki][shows][state] += 1;
                }
            }
        }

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

        for slot in &slots {
            let c = slot.c;
            let af = c.count as f64 / c.depth as f64;
            let af_clean = c.count as f64 / (c.ref_depth + c.count).max(1) as f64;
            let in_context = |p: usize| p >= slot.context.0 && p < slot.context.1;
            let mut splits: Vec<Split> = Vec::new();
            for (&p, t) in positions.iter().zip(&slot.snv_tally) {
                if p < slot.lo
                    || p >= slot.hi
                    || !(in_context(p) || p < slot.excluded.0 || p >= slot.excluded.1)
                {
                    continue;
                }
                let all = total(t);
                for (b, x) in t.iter().enumerate() {
                    splits.push(split(p, (b"ACGT"[b] as char).to_string(), x, &all));
                }
            }
            for (&(e, span_end), t) in indels.iter().zip(&slot.indel_tally) {
                if e.start < slot.lo
                    || e.start >= slot.hi
                    || !(span_end < slot.excluded.0 || e.start >= slot.excluded.1)
                {
                    continue;
                }
                let bases = String::from_utf8_lossy(e.bases()).into_owned();
                let sign = if e.is_insertion() { '+' } else { '-' };
                let all = total(t);
                splits.push(split(e.start, format!("{sign}{bases}"), &t[1], &all));
                splits.push(split(e.start, format!("~{sign}{bases}"), &t[0], &all));
            }
            let tests = if c.filters.contains(&"ERROR_TEST") || c.event.bases().len() > 2 {
                model.summary.candidate_alleles.max(1) as f64
            } else {
                model.small_candidates.max(1) as f64
            };
            results[slot.out_idx] = haplotype_linkage_from_splits(
                &splits, af, af_clean, slot.context, tests, cfg.alpha,
            );
        }
    }
    Ok(results)
}

/// Long-read SNV held only by `STRAND_BIAS` and/or `ERROR_TEST`, seen on both strands with
/// enough reads and allele fraction for distant haplotype linkage to separate a true minor
/// haplotype from a sequencing error.
pub(crate) fn long_snv_linkage_eligible(
    cfg: &CallerConfig,
    filters: &[&str],
    count: usize,
    forward: usize,
    depth: usize,
    strand_balance: f64,
) -> bool {
    let reverse = count.saturating_sub(forward);
    cfg.linkage_rescue
        && cfg.reads == ReadKind::Long
        && forward >= 2
        && reverse >= 2
        && strand_balance >= EXEMPT_MIN_BALANCE
        && !filters.is_empty()
        && filters
            .iter()
            .all(|f| matches!(*f, "STRAND_BIAS" | "ERROR_TEST"))
        && count >= EXEMPT_MIN_COUNT
        && count as f64 >= LINKAGE_MIN_AF * depth as f64
}

/// An SNV below [`LINKAGE_MIN_AF`] that only the error test stops, with the molecules and strand
/// guards of the linkage above it, on a platform where linkage below the floor is used (short
/// reads, HiFi, CLR) and with linkage rescue on (not short-read amplicons). The caller also
/// requires that the sequencing-error null without the learned site-level excess rejects it: only
/// that excess, which the sample's own strain can make up, stops it. It then needs
/// [`BELOW_FLOOR_PARTNERS`] partners.
pub(crate) fn below_floor_linkage_eligible(
    cfg: &CallerConfig,
    filters: &[&str],
    count: usize,
    (forward, reverse): (usize, usize),
    depth: usize,
    strand_balance: f64,
) -> bool {
    cfg.linkage_rescue
        && cfg.tuning.snv_linkage_below_floor
        && filters == ["ERROR_TEST"]
        && count >= EXEMPT_MIN_COUNT
        && (count as f64) < LINKAGE_MIN_AF * depth as f64
        && forward >= 2
        && reverse >= 2
        && strand_balance >= EXEMPT_MIN_BALANCE
}

/// Query passed into [`snv_haplotype_linkage_batch`].
pub(crate) struct SnvLinkQuery {
    pub(crate) pos: u64,
    pub(crate) alt: u8,
    pub(crate) count: usize,
    pub(crate) depth: usize,
    /// Passing partners needed: 1, or [`BELOW_FLOOR_PARTNERS`] below [`LINKAGE_MIN_AF`].
    pub(crate) min_partners: usize,
}

/// Long reads: batch distant (`>= HAP_MIN_DISTANCE`, up to `HAP_MAX_REACH`) two-stranded SNV
/// haplotype linkage across all eligible SNVs in a chunk in one bounded-memory BAM pass per batch.
/// Requires both the partner allele and the double-carrier molecules to appear on both strands,
/// preventing strand-specific pore errors from rescuing one another.
/// The partner sites are the common substitutions, the batch's own queries and `partners`
/// (sorted).
pub(crate) fn snv_haplotype_linkage_batch(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    items: &[SnvLinkQuery],
    partners: &[u64],
) -> Result<Vec<Option<SiteLink>>> {
    let mut results: Vec<Option<SiteLink>> = (0..items.len()).map(|_| None).collect();
    if items.is_empty() {
        return Ok(results);
    }
    let (cfg, chunk, model) = (ctx.cfg, ctx.chunk, ctx.indel_model);
    let contig_primers = ctx.primers.of_contig(chunk.id);
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by_key(|&i| items[i].pos);
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => Some(0u8),
        b'C' => Some(1u8),
        b'G' => Some(2u8),
        b'T' => Some(3u8),
        _ => None,
    };

    let mut pos_start = 0usize;
    while pos_start < order.len() {
        let first_p = items[order[pos_start]].pos as usize;
        let probe_lo = first_p.saturating_sub(HAP_MAX_REACH);
        let probe_hi = first_p + HAP_MAX_REACH + 10_000;
        let est_partners = model
            .common_between(chunk.tid, probe_lo as u32, probe_hi as u32)
            .len();
        let batch_cap = (150_000 / est_partners.max(1)).clamp(1, 256);
        let batch = &order[pos_start..(pos_start + batch_cap).min(order.len())];
        pos_start += batch.len();

        let mut fetch_lo = usize::MAX;
        let mut fetch_hi = 0usize;
        for &idx in batch {
            let p = items[idx].pos as usize;
            fetch_lo = fetch_lo.min(p);
            fetch_hi = fetch_hi.max(p + 1);
        }
        let partner_lo = fetch_lo.saturating_sub(HAP_MAX_REACH);
        let partner_hi = fetch_hi + HAP_MAX_REACH;

        let mut positions: Vec<usize> = model
            .common_between(chunk.tid, partner_lo as u32, partner_hi as u32)
            .iter()
            .map(|e| e.0 as usize)
            .collect();
        for &idx in batch {
            positions.push(items[idx].pos as usize);
        }
        let from = partners.partition_point(|&p| (p as usize) < partner_lo);
        positions.extend(
            partners[from..]
                .iter()
                .map(|&p| p as usize)
                .take_while(|&p| p < partner_hi),
        );
        positions.sort_unstable();
        positions.dedup();
        if positions.len() <= 1 {
            continue;
        }

        struct Slot {
            out_idx: usize,
            pos: usize,
            pos_idx: usize,
            alt_code: u8,
            af: f64,
            lo: usize,
            hi: usize,
            seen: KeyMap<()>,
            /// `[partner_pos][base 0..4][carrier*2 + reverse]`
            tally: Vec<[[usize; 4]; 4]>,
        }

        let mut slots: Vec<Slot> = batch
            .iter()
            .filter_map(|&idx| {
                let q = &items[idx];
                let alt_code = code(q.alt)?;
                let pos = q.pos as usize;
                let pos_idx = positions.binary_search(&pos).ok()?;
                Some(Slot {
                    out_idx: idx,
                    pos,
                    pos_idx,
                    alt_code,
                    af: q.count as f64 / q.depth.max(1) as f64,
                    lo: pos.saturating_sub(HAP_MAX_REACH),
                    hi: pos + HAP_MAX_REACH + 1,
                    seen: KeyMap::default(),
                    tally: vec![[[0usize; 4]; 4]; positions.len()],
                })
            })
            .collect();
        if slots.is_empty() {
            continue;
        }

        bam.fetch((chunk.tid, fetch_lo as i64, fetch_hi as i64))?;
        let mut record = bam::Record::new();
        let mut scratch = Vec::new();
        let mut cap_scratch = Vec::new();
        let mut read_snvs: Vec<(usize, u8)> = Vec::new();

        while let Some(res) = bam.read(&mut record) {
            res?;
            let voff = bam.tell();
            if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates)
                || !ctx.depth_cap.keep_record_at(&record, Some(voff), &mut cap_scratch)
            {
                continue;
            }
            let span = if contig_primers.is_empty() {
                (0, 0)
            } else {
                bam_io::aligned_span(&record)
            };
            let primer_mask = bam_io::primer_mask_for_record(contig_primers, &record, span, cfg.reads == ReadKind::Long);
            let junction = bam_io::junction_bounds(&record);
            let (read_seq, qualities) = (record.seq(), record.qual());
            let (mut ref_pos, mut query_pos) = (record.pos().max(0) as usize, 0usize);
            read_snvs.clear();
            for op in record.cigar().iter() {
                match *op {
                    Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                        let (start, end) = (ref_pos, ref_pos + n as usize);
                        let from = positions.partition_point(|&p| p < start);
                        for (i, &p) in positions.iter().enumerate().skip(from) {
                            if p >= end {
                                break;
                            }
                            if bam_io::in_primer_mask(primer_mask, p as u64) {
                                continue;
                            }
                            let q = query_pos + (p - start);
                            if q < qualities.len()
                                && q >= junction.0
                                && q < junction.1
                                && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                            {
                                if let Some(b) = code(read_seq[q]) {
                                    read_snvs.push((i, b));
                                }
                            }
                        }
                        ref_pos += n as usize;
                        query_pos += n as usize;
                    }
                    Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += n as usize,
                    Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                    Cigar::HardClip(_) | Cigar::Pad(_) => {}
                }
            }
            if read_snvs.len() <= 1 {
                continue;
            }
            let key = molecule_key_at(&mut scratch, &record, Some(voff));
            let rev = usize::from(record.is_reverse());
            let first_idx = read_snvs[0].0;
            let last_idx = read_snvs[read_snvs.len() - 1].0;
            for slot in &mut slots {
                if slot.pos_idx < first_idx {
                    continue;
                }
                if slot.pos_idx > last_idx {
                    break;
                }
                let Ok(found) = read_snvs.binary_search_by_key(&slot.pos_idx, |&(pi, _)| pi) else {
                    continue;
                };
                if slot.seen.insert(key, ()).is_some() {
                    continue;
                }
                let is_carrier = read_snvs[found].1 == slot.alt_code;
                let state = usize::from(is_carrier) * 2 + rev;
                for &(pi, b) in &read_snvs {
                    let p = positions[pi];
                    if p >= slot.lo && p < slot.hi && p.abs_diff(slot.pos) >= HAP_MIN_DISTANCE {
                        slot.tally[pi][b as usize][state] += 1;
                    }
                }
            }
        }

        for slot in &slots {
            let mut examined = 0u64;
            let mut passing: Vec<SiteLink> = Vec::new();
            for (&p, t) in positions.iter().zip(&slot.tally) {
                if p < slot.lo || p >= slot.hi || p.abs_diff(slot.pos) < HAP_MIN_DISTANCE {
                    continue;
                }
                let Some(ref_code) = chunk.seq.get(p).and_then(|&b| code(b)) else {
                    continue;
                };
                let mut with_tot = 0usize;
                let mut without_tot = 0usize;
                for base_counts in t {
                    without_tot += base_counts[0] + base_counts[1];
                    with_tot += base_counts[2] + base_counts[3];
                }
                if with_tot < EXEMPT_MIN_READS || without_tot < EXEMPT_MIN_READS {
                    continue;
                }
                for (b, c) in t.iter().enumerate() {
                    if b as u8 == ref_code {
                        continue;
                    }
                    let (without_fw, without_rv, with_fw, with_rv) = (c[0], c[1], c[2], c[3]);
                    let with_alt = with_fw + with_rv;
                    let without_alt = without_fw + without_rv;
                    let share = (with_alt + without_alt) as f64 / (with_tot + without_tot) as f64;
                    if share < 0.5 * slot.af || share > (2.0 * slot.af).min(0.95) {
                        continue;
                    }
                    examined += 1;
                    // Both the partner allele and the co-carrying molecules must appear on both
                    // strands, ruling out strand-specific nanopore error pairs.
                    if with_fw + without_fw < 2
                        || with_rv + without_rv < 2
                        || with_fw == 0
                        || with_rv == 0
                    {
                        continue;
                    }
                    let carried = with_alt as f64 / with_tot as f64;
                    let outside = without_alt as f64 / without_tot as f64;
                    if carried < EXEMPT_MIN_CARRIED || outside > EXEMPT_MAX_OUTSIDE * carried {
                        continue;
                    }
                    let p_val = fisher((with_alt, with_tot), (without_alt, without_tot));
                    passing.push(SiteLink {
                        partner: (p as i64, b"ACGT"[b]),
                        with: (with_alt, with_tot),
                        without: (without_alt, without_tot),
                        corrected: p_val,
                    });
                }
            }
            results[slot.out_idx] = enough_partners(
                passing,
                examined,
                ctx.ntests as f64,
                cfg.alpha,
                items[slot.out_idx].min_partners,
            );
        }
    }
    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn split(pos: usize, with: (usize, usize), without: (usize, usize), reference: usize) -> Split {
        Split {
            pos,
            allele: "C".into(),
            with,
            without,
            without_reference: reference,
        }
    }

    #[test]
    fn ont_snv_rescue_preserves_af_strand_and_filter_guards() {
        let long = CallerConfig { reads: ReadKind::Long, ..CallerConfig::default() };
        let eligible = |cfg: &CallerConfig, filters: &[&str], count, forward| {
            long_snv_linkage_eligible(cfg, filters, count, forward, 1000, 0.5)
        };
        for filters in [&["ERROR_TEST"][..], &["STRAND_BIAS"], &["ERROR_TEST", "STRAND_BIAS"]] {
            assert!(eligible(&long, filters, 20, 10));
        }
        assert!(!eligible(&long, &["ERROR_TEST"], 20, 1));
        assert!(!eligible(&long, &["ERROR_TEST"], 9, 4));
        assert!(!eligible(&long, &["ERROR_TEST", "READ_END"], 20, 10));
        assert!(!eligible(&CallerConfig::default(), &["ERROR_TEST"], 20, 10));
        let disabled_long = CallerConfig {
            reads: ReadKind::Long,
            linkage_rescue: false,
            ..CallerConfig::default()
        };
        assert!(!eligible(&disabled_long, &["ERROR_TEST"], 20, 10));
        let short_enabled = CallerConfig {
            reads: ReadKind::Short,
            linkage_rescue: true,
            ..CallerConfig::default()
        };
        let short_disabled = CallerConfig {
            reads: ReadKind::Short,
            linkage_rescue: false,
            ..CallerConfig::default()
        };
        assert!(exemption_eligible(
            &short_enabled,
            &["ERROR_TEST"],
            20,
            (10, 10),
            1000,
            0.5,
        ));
        assert!(!exemption_eligible(
            &short_disabled,
            &["ERROR_TEST"],
            20,
            (10, 10),
            1000,
            0.5,
        ));
    }

    #[test]
    fn ont_indel_rescue_uses_a_partner_that_meets_the_context_rule() {
        let splits = [
            split(100, (20, 20), (0, 980), 980), // linked run context: require stronger support
            split(200, (20, 30), (0, 970), 970), // strongest p, but only 2/3 support
            split(300, (8, 10), (12, 990), 978), // weaker p, but meets stronger support
        ];
        assert!(
            fisher(splits[1].with, splits[1].without) < fisher(splits[2].with, splits[2].without)
        );
        let link = haplotype_linkage_from_splits(&splits, 0.02, 0.02, (95, 110), 10_000.0, 0.05)
            .expect("a valid 2% haplotype must not be hidden by a stronger invalid partner");
        assert_eq!(link.partner, "301C");
    }

    #[test]
    fn ont_indel_rescue_keeps_context_specificity_and_multiple_test_guards() {
        let context_only = [
            split(100, (20, 20), (0, 980), 980),
            split(200, (20, 30), (0, 970), 970),
        ];
        assert!(
            haplotype_linkage_from_splits(&context_only, 0.02, 0.02, (95, 110), 1.0, 0.05)
                .is_none()
        );
        let weak = [split(200, (1, 20), (19, 980), 961)];
        assert!(haplotype_linkage_from_splits(&weak, 0.02, 0.02, (95, 110), 1.0, 0.05).is_none());
        let modest = [split(200, (5, 10), (15, 990), 975)];
        assert!(haplotype_linkage_from_splits(&modest, 0.02, 0.02, (95, 110), 1.0, 0.05).is_some());
        assert!(
            haplotype_linkage_from_splits(&modest, 0.02, 0.02, (95, 110), 1_000_000.0, 0.05)
                .is_none()
        );
    }
}
