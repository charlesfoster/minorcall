//! Read-backed local haplotypes for the PASS alleles of a `minorcall call` VCF.
//!
//! Sequencing molecules (a read pair is one molecule) that cover several called
//! alleles show which of them travel together. Alleles are joined into a block
//! while at least `min_molecules` molecules are informative at every allele of
//! the block, so each haplotype frequency is a plain count over molecules that
//! saw the whole block (a block is kept unless an earlier one already contains it,
//! so neighbouring blocks overlap); there is no mixture model and nothing is inferred for
//! molecules that did not span it. Blocks are limited by what a fragment can
//! span (`max_span`), and alleles with no partner are reported as unlinked.
//! Overlapping blocks are not merged: phase beyond what one molecule spans was not observed.
//!
//! Limits: a haplotype that is rarer than the error rate of the alleles it
//! combines cannot be told from an error, hence the default thresholds on
//! molecules and fraction; a pattern below them is pooled into `other`.
//! Alleles that share a position (multiallelic sites, overlapping events) are
//! skipped rather than modelled.

use crate::bam_io;
use crate::stats;
use crate::vcf_io;
use anyhow::{bail, Context, Result};
use rust_htslib::bam::record::Cigar;
use rust_htslib::{bam, bam::Read, bcf::Read as BcfRead};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

/// The settings of `minorcall haplotype`, also used by `annotate --phase`.
impl Default for HaplotypeConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_baseq: 20,
            exclude_duplicates: true,
            max_span: 500,
            min_molecules: 10,
            min_haplotype_molecules: 5,
            min_haplotype_fraction: 0.01,
            long_reads: false,
            primers: None,
            tuning: crate::platform::PlatformTuning::default(),
        }
    }
}

pub struct HaplotypeConfig {
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub exclude_duplicates: bool,
    /// Widest stretch of reference (bp) a block may cover.
    pub max_span: i64,
    /// Molecules that must be informative at every allele of a block.
    pub min_molecules: usize,
    /// A haplotype is reported if at least this many molecules show it...
    pub min_haplotype_molecules: usize,
    /// ...and they are at least this fraction of the informative molecules.
    pub min_haplotype_fraction: f64,
    /// Long reads (nanopore): bases beside the join of a split read and substitutions within
    /// `NEAR_INDEL` bases of an indel of the read are not used.
    pub long_reads: bool,
    /// BED of primer intervals: the bases of a read that starts or ends in one are the primer, not
    /// the template, and are not used.
    pub primers: Option<std::path::PathBuf>,
    /// The settings that depend on the platform and chemistry (see [`crate::platform`]).
    pub tuning: crate::platform::PlatformTuning,
}

impl HaplotypeConfig {
    /// Validate numeric bounds before reading the BAM or phasing sites.
    pub fn validate(&self) -> Result<()> {
        if self.max_span <= 0 || self.max_span > i64::from(i32::MAX) {
            bail!("--max-span must be between 1 and {}", i32::MAX);
        }
        if !self.min_haplotype_fraction.is_finite()
            || !(0.0..=1.0).contains(&self.min_haplotype_fraction)
        {
            bail!("--min-haplotype-fraction must be a finite fraction in [0, 1]");
        }
        Ok(())
    }
}

/// Long reads: a substitution this close to an insertion or deletion of the same read is taken
/// as misaligned, not as a state of the read.
const NEAR_INDEL: i64 = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Snv,
    Ins,
    Del,
}

#[derive(Clone, Debug)]
pub(crate) struct Site {
    pub(crate) contig: String,
    /// VCF position, zero-based (the anchor base for indels).
    pub(crate) pos0: i64,
    pub(crate) reference: Vec<u8>,
    pub(crate) alt: Vec<u8>,
    pub(crate) kind: Kind,
    /// Indels: left-aligned (position, bases) of the event on the reference.
    pub(crate) event: (i64, Vec<u8>),
    /// SNVs: the other alternate bases listed at this position; a read that shows one of them does
    /// not carry this allele. Empty unless multiallelic SNVs are kept.
    pub(crate) siblings: Vec<u8>,
    /// Indels: VCF INFO/IEQ (class error Phred) when present.
    pub(crate) ieq: Option<f64>,
    /// Indels: VCF INFO/OD / INFO/DP when both are present and DP > 0.
    pub(crate) od_frac: Option<f64>,
    /// Indels: VCF INFO/HRUN (reference homopolymer run length) when present.
    pub(crate) hrun: Option<usize>,
    /// VCF INFO/AF when present.
    pub(crate) af: Option<f64>,
}

#[derive(Debug, Default)]
pub struct HaplotypeSummary {
    pub sites: usize,
    pub unsupported: usize,
    pub multiallelic: usize,
    pub blocks: usize,
    pub linked_sites: usize,
    pub unlinked_sites: usize,
    pub haplotype_rows: usize,
    pub widest_block: i64,
}

/// Shift an indel event as far left as the reference allows (both insertions and
/// deletions rotate the event bases), so equivalent placements compare equal.
pub(crate) fn normalize_event(reference: &[u8], mut p: i64, mut bases: Vec<u8>) -> (i64, Vec<u8>) {
    // A read aligned past the end of the reference has nothing to shift against.
    while p > 0
        && p <= reference.len() as i64
        && !bases.is_empty()
        && reference[(p - 1) as usize] == *bases.last().unwrap()
    {
        let last = bases.pop().unwrap();
        bases.insert(0, last);
        p -= 1;
    }
    (p, bases)
}

fn span(s: &Site) -> (i64, i64) {
    match s.kind {
        Kind::Snv => (s.pos0, s.pos0),
        Kind::Del => (s.event.0, s.event.0 + s.event.1.len() as i64 - 1),
        Kind::Ins => (s.event.0, s.event.0 - 1),
    }
}

fn conflicts(a: &Site, b: &Site) -> bool {
    if a.kind == Kind::Ins && b.kind == Kind::Ins {
        return a.event.0 == b.event.0;
    }
    let ((a0, a1), (b0, b1)) = (span(a), span(b));
    if a.kind == Kind::Ins || b.kind == Kind::Ins {
        let (ins, other) = if a.kind == Kind::Ins { (a, b) } else { (b, a) };
        return other.kind == Kind::Del
            && ins.event.0 >= span(other).0
            && ins.event.0 <= span(other).1;
    }
    a0 <= b1 && b0 <= a1
}

pub(crate) fn load_sites(
    vcf: &Path,
    reference: &HashMap<String, Vec<u8>>,
    summary: &mut HaplotypeSummary,
    keep_multiallelic_snvs: bool,
) -> Result<Vec<Site>> {
    let mut reader = vcf_io::open_reader(vcf)?;
    let mut sites = Vec::new();
    let mut record = reader.empty_record();
    while let Some(result) = reader.read(&mut record) {
        result?;
        if !vcf_io::is_explicit_pass(&record) {
            continue;
        }
        let as_filters = vcf_io::as_filters(&mut record);
        let Some(contig) = vcf_io::contig_of(&record)? else {
            continue;
        };
        let Some(seq) = reference.get(&contig) else {
            bail!("VCF contig {contig} is absent from the reference FASTA");
        };
        let alleles = record.alleles();
        let reference_allele: Vec<u8> = alleles[0].to_ascii_uppercase();
        let pos0 = record.pos();
        let dp = record
            .info(b"DP")
            .integer()
            .ok()
            .flatten()
            .and_then(|v| v.first().copied())
            .filter(|&x| x > 0);
        let od = record
            .info(b"OD")
            .integer()
            .ok()
            .flatten()
            .and_then(|v| v.first().copied())
            .filter(|&x| x >= 0);
        let od_frac = dp.zip(od).map(|(d, o)| f64::from(o) / f64::from(d));
        let hrun = record
            .info(b"HRUN")
            .integer()
            .ok()
            .flatten()
            .and_then(|v| v.first().copied())
            .filter(|&x| x >= 0)
            .map(|x| x as usize);
        let ieq_vals: Vec<f32> = record
            .info(b"IEQ")
            .float()
            .ok()
            .flatten()
            .map(|v| v.to_vec())
            .unwrap_or_default();
        let af_vals: Vec<f32> = record
            .info(b"AF")
            .float()
            .ok()
            .flatten()
            .map(|v| v.to_vec())
            .unwrap_or_default();
        for (alt_idx, alt) in alleles.iter().skip(1).enumerate() {
            if as_filters
                .as_ref()
                .is_some_and(|tags| tags.get(alt_idx).map(Vec::as_slice) != Some(b"PASS"))
            {
                continue;
            }
            let alt = alt.to_ascii_uppercase();
            summary.sites += 1;
            let valid_bases = reference_allele
                .iter()
                .all(|&b| crate::reference::is_acgt(b))
                && alt.iter().all(|&b| crate::reference::is_acgt(b));
            let in_range = pos0 >= 0
                && usize::try_from(pos0)
                    .ok()
                    .and_then(|p| p.checked_add(reference_allele.len()))
                    .is_some_and(|end| end <= seq.len())
                && seq[pos0 as usize..pos0 as usize + reference_allele.len()]
                    .eq_ignore_ascii_case(&reference_allele);
            let (kind, event) = if !in_range || !valid_bases {
                (None, (0, Vec::new()))
            } else if reference_allele.len() == 1 && alt.len() == 1 {
                (Some(Kind::Snv), (0, Vec::new()))
            } else if reference_allele.len() == 1 && alt.len() > 1 && alt[0] == reference_allele[0]
            {
                (
                    Some(Kind::Ins),
                    normalize_event(seq, pos0 + 1, alt[1..].to_vec()),
                )
            } else if alt.len() == 1 && reference_allele.len() > 1 && alt[0] == reference_allele[0]
            {
                (
                    Some(Kind::Del),
                    normalize_event(seq, pos0 + 1, reference_allele[1..].to_vec()),
                )
            } else if pos0 == 0
                && reference_allele.len() == 1
                && alt.len() > 1
                && alt.last() == Some(&reference_allele[0])
            {
                (Some(Kind::Ins), (0, alt[..alt.len() - 1].to_vec()))
            } else if pos0 == 0
                && alt.len() == 1
                && reference_allele.len() > 1
                && reference_allele.last() == Some(&alt[0])
            {
                (
                    Some(Kind::Del),
                    (0, reference_allele[..reference_allele.len() - 1].to_vec()),
                )
            } else {
                (None, (0, Vec::new()))
            };
            let Some(kind) = kind else {
                summary.unsupported += 1;
                continue;
            };
            let ieq = ieq_vals
                .get(alt_idx)
                .or_else(|| ieq_vals.first())
                .copied()
                .map(f64::from)
                .filter(|v| v.is_finite());
            let af = af_vals
                .get(alt_idx)
                .or_else(|| af_vals.first())
                .copied()
                .map(f64::from)
                .filter(|v| v.is_finite());
            sites.push(Site {
                contig: contig.clone(),
                pos0,
                reference: reference_allele.clone(),
                alt,
                kind,
                event,
                siblings: Vec::new(),
                ieq,
                od_frac,
                hrun,
                af,
            });
        }
    }
    sites.sort_by(|a, b| (&a.contig, a.pos0, &a.alt).cmp(&(&b.contig, b.pos0, &b.alt)));
    // Drop every allele that shares its position with another.
    let mut drop = vec![false; sites.len()];
    for i in 0..sites.len() {
        for j in (i + 1)..sites.len() {
            if sites[j].contig != sites[i].contig
                || sites[j].pos0 > sites[i].pos0 + 1 + sites[i].reference.len() as i64 + 1
            {
                break;
            }
            let shared_snv = keep_multiallelic_snvs
                && sites[i].kind == Kind::Snv
                && sites[j].kind == Kind::Snv
                && sites[i].pos0 == sites[j].pos0;
            let snv_and_del = keep_multiallelic_snvs
                && matches!(
                    (sites[i].kind, sites[j].kind),
                    (Kind::Snv, Kind::Del) | (Kind::Del, Kind::Snv)
                );
            if !shared_snv && !snv_and_del && conflicts(&sites[i], &sites[j]) {
                if keep_multiallelic_snvs {
                    match (sites[i].af, sites[j].af) {
                        (Some(ai), Some(aj)) if ai >= 2.0 * aj => {
                            drop[j] = true;
                            continue;
                        }
                        (Some(ai), Some(aj)) if aj >= 2.0 * ai => {
                            drop[i] = true;
                            continue;
                        }
                        _ => {}
                    }
                }
                drop[i] = true;
                drop[j] = true;
            }
        }
    }
    summary.multiallelic = drop.iter().filter(|&&d| d).count();
    let mut kept: Vec<Site> = sites
        .into_iter()
        .zip(drop)
        .filter_map(|(s, d)| (!d).then_some(s))
        .collect();
    if keep_multiallelic_snvs {
        // Sorted, so alleles at one position are neighbours.
        let mut start = 0;
        while start < kept.len() {
            let mut end = start + 1;
            while end < kept.len()
                && kept[end].contig == kept[start].contig
                && kept[end].pos0 == kept[start].pos0
            {
                end += 1;
            }
            for i in start..end {
                if kept[i].kind == Kind::Snv {
                    kept[i].siblings = (start..end)
                        .filter(|&j| j != i && kept[j].kind == Kind::Snv)
                        .map(|j| kept[j].alt[0])
                        .collect();
                }
            }
            start = end;
        }
    }
    Ok(kept)
}

pub(crate) const NA: u8 = 0;
pub(crate) const REF: u8 = 1;
pub(crate) const ALT: u8 = 2;
pub(crate) const CONFLICT: u8 = 3;

/// State of one read at each site it reaches: REF, ALT, or NA when it does not
/// show the allele or its reference unambiguously.
pub(crate) fn read_states(
    rec: &bam::Record,
    sites: &[Site],
    reference: &[u8],
    cfg: &HaplotypeConfig,
    primers: &crate::reference::Intervals,
    out: &mut [u8],
) {
    // Indexed base by base: `Seq::as_bytes` decodes the whole read on every call.
    let seq = rec.seq();
    let qual = rec.qual();
    let want_ins = sites.iter().any(|s| s.kind == Kind::Ins);
    let want_del = sites.iter().any(|s| s.kind == Kind::Del);
    let mut segments: Vec<(i64, i64, usize)> = Vec::new(); // ref start, ref end, query start
    let mut inserts: Vec<(i64, Vec<u8>)> = Vec::new();
    let mut del_events: Vec<(i64, Vec<u8>)> = Vec::new();
    let mut large_ins: Vec<(i64, i64, i64)> = Vec::new();
    let mut large_del: Vec<(i64, i64, i64)> = Vec::new();
    let junction = if cfg.long_reads {
        bam_io::junction_bounds(rec)
    } else {
        (0, rec.seq_len())
    };
    let (mut r, mut q) = (rec.pos(), 0usize);
    for op in rec.cigar().iter() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                // `=`/`X` CIGARs (minimap2 --eqx, pbmm2) split an aligned stretch at every mismatch:
                // one stretch is one segment, so the guards below see segment ends only at indels.
                match segments.last_mut() {
                    Some(last) if last.1 == r && last.2 + (last.1 - last.0) as usize == q => {
                        last.1 += i64::from(n);
                    }
                    _ => segments.push((r, r + i64::from(n), q)),
                }
                r += i64::from(n);
                q += n as usize;
            }
            Cigar::Ins(n) => {
                if cfg.long_reads && want_ins && n >= 2 {
                    large_ins.push((r, r, i64::from(n)));
                }
                if want_ins && q >= junction.0 && q + n as usize <= junction.1 {
                    let bases: Vec<u8> = (q..q + n as usize)
                        .map(|i| if i < seq.len() { seq[i] } else { b'N' })
                        .map(|b| b.to_ascii_uppercase())
                        .collect();
                    inserts.push(normalize_event(reference, r, bases));
                }
                q += n as usize;
            }
            Cigar::Del(n) => {
                if cfg.long_reads && want_del && n >= 2 {
                    large_del.push((r, r + i64::from(n), i64::from(n)));
                }
                if want_del && q >= junction.0 && q < junction.1 {
                    let end = ((r + i64::from(n)) as usize).min(reference.len());
                    let bases = reference[(r as usize).min(end)..end].to_ascii_uppercase();
                    del_events.push(normalize_event(reference, r, bases));
                }
                r += i64::from(n);
            }
            Cigar::RefSkip(n) => r += i64::from(n),
            Cigar::SoftClip(n) => q += n as usize,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    // Segments are disjoint and in reference order, so the one holding a position is found by
    // binary search: long reads have hundreds of segments and blocks hundreds of sites.
    let holding = |a: i64| {
        let i = segments.partition_point(|&(_, e, _)| e <= a);
        segments.get(i).filter(|&&(s, _, _)| s <= a)
    };
    let has_large_indel = |events: &[(i64, i64, i64)], lo: i64, hi: i64, min_len: i64| {
        let i = events.partition_point(|&(_, e, _)| e < lo);
        events[i..]
            .iter()
            .take_while(|&&(s, _, _)| s <= hi)
            .any(|&(_, _, len)| len >= min_len)
    };
    let (first_start, last_end) = (
        segments.first().map_or(0, |x| x.0),
        segments.last().map_or(0, |x| x.1),
    );
    let clean_ref = |a: i64, b: i64, kind: Kind, event_len: i64| {
        holding(a).is_some_and(|&(s, e, qs)| {
            b < e
                && (!cfg.long_reads
                    || ((s == first_start || a - s >= NEAR_INDEL)
                        && (e == last_end || e - 1 - b >= NEAR_INDEL)
                        && (event_len < 2 || {
                            let pad = (event_len + NEAR_INDEL).min(30);
                            let min_len = (event_len / 2).max(2);
                            let events = match kind {
                                Kind::Ins => &large_ins[..],
                                Kind::Del => &large_del[..],
                                Kind::Snv => &[],
                            };
                            !has_large_indel(events, a - pad, b + pad, min_len)
                        })
                        && {
                            let qa = qs + (a - s) as usize;
                            let qb = qs + (b - s) as usize;
                            qa >= junction.0 && qb < junction.1
                        }))
        })
    };
    // An indel in a repeat can sit anywhere along it: the read is REF only if the whole stretch
    // the allele can occupy, and the base after it, aligns without an indel.
    let stretch_end = |site: &Site| {
        let (deleted, inserted) = match site.kind {
            Kind::Del => (site.event.1.clone(), Vec::new()),
            _ => (Vec::new(), site.event.1.clone()),
        };
        let event = crate::indel::Event {
            start: site.event.0.max(0) as usize,
            deleted,
            inserted,
        };
        (event.span_end(reference) as i64)
            .min(reference.len() as i64 - 1)
            .max((site.event.0 - 1).max(0))
    };
    let contig_primers = sites
        .first()
        .map_or(&[][..], |s| primers.of_contig(&s.contig));
    let primer_mask = if contig_primers.is_empty() {
        (0, u64::MAX)
    } else {
        let span = if segments.is_empty() {
            bam_io::aligned_span(rec)
        } else {
            (rec.pos().max(0) as u64, r.max(0) as u64)
        };
        bam_io::primer_mask_for_record(contig_primers, rec, span, cfg.long_reads)
    };
    for (slot, site) in out.iter_mut().zip(sites) {
        let a = (site.event.0 - 1).max(0);
        let pos0 = site.pos0.max(0) as u64;
        let in_primer = bam_io::in_primer_mask(primer_mask, pos0);
        *slot = if in_primer {
            NA
        } else {
            match site.kind {
                Kind::Snv => holding(site.pos0)
                    .and_then(|&(s, e, qs)| {
                        let qi = qs + (site.pos0 - s) as usize;
                        // Long reads: the aligned ends beside an indel of the read, and the bases
                        // beside the join of a split read, are not used.
                        let misaligned = cfg.long_reads
                            && ((s != first_start && site.pos0 - s < NEAR_INDEL)
                                || (e != last_end && e - 1 - site.pos0 < NEAR_INDEL)
                                || qi < junction.0
                                || qi >= junction.1);
                        (!misaligned
                            && qi < qual.len()
                            && crate::bam_io::usable_bq(qual[qi], cfg.min_baseq))
                            .then(|| seq[qi].to_ascii_uppercase())
                    })
                    .map_or(NA, |b| {
                        if b == site.reference[0] || site.siblings.contains(&b) {
                            REF
                        } else if b == site.alt[0] {
                            ALT
                        } else {
                            NA
                        }
                    }),
                Kind::Ins => {
                    if inserts.contains(&site.event) {
                        ALT
                    } else if clean_ref(
                        a,
                        stretch_end(site),
                        Kind::Ins,
                        site.event.1.len() as i64,
                    ) {
                        REF
                    } else {
                        NA
                    }
                }
                Kind::Del => {
                    let len = site.event.1.len() as i64;
                    if del_events.contains(&site.event) {
                        ALT
                    } else if clean_ref(a, stretch_end(site), Kind::Del, len) {
                        REF
                    } else {
                        NA
                    }
                }
            }
        };
    }
}

/// Reads a cached stretch aims to hold, which bounds the memory it uses.
const CACHE_READS: usize = 100_000;
/// Length of the probe that estimates how many reads start per base.
const PROBE_BP: i64 = 300;
/// A stretch stops growing at this many reads (about 25 MB), whatever the probe suggested: coverage
/// is uneven, so the density at its start says little about the rest.
const HARD_CAP_READS: usize = 400_000;

/// The window of alleles that start at `i`: the index of its last allele and the reference interval
/// `[lo, hi)` whose reads bear on it.
pub(crate) fn window_bounds(sites: &[Site], i: usize, max_span: i64) -> (usize, i64, i64) {
    let mut j = i;
    while j + 1 < sites.len()
        && sites[j + 1].contig == sites[i].contig
        && sites[j + 1].pos0 - sites[i].pos0 <= max_span
    {
        j += 1;
    }
    let lo = sites[i].pos0.max(0);
    let hi = sites[i..=j]
        .iter()
        .map(|s| s.pos0 + s.reference.len() as i64 + 1)
        .max()
        .unwrap_or(lo + 1);
    (j, lo, hi)
}

/// A read's state at the alleles near it, worked out once.
struct CachedRead {
    start: i32,
    end: i32,
    /// The read name, hashed: reads of one molecule share it.
    key: u128,
    /// Index of the first allele described, and where its states sit in the cache's arena.
    first: usize,
    offset: usize,
    len: usize,
}

/// The usable reads of one stretch of a contig with their state at every allele they can bear on,
/// so that the overlapping windows of neighbouring alleles share one pass over the BAM.
pub(crate) struct ReadCache {
    pub(crate) contig: String,
    /// Starts `[from, to)` whose windows this cache can answer.
    pub(crate) from: usize,
    pub(crate) to: usize,
    /// Sorted by start.
    reads: Vec<CachedRead>,
    /// The states of all reads, back to back.
    arena: Vec<u8>,
    max_len: i32,
}

impl ReadCache {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn build(
        bam: &mut bam::IndexedReader,
        tid: u32,
        reference: &HashMap<String, Vec<u8>>,
        sites: &[Site],
        from: usize,
        cfg: &HaplotypeConfig,
        primers: &crate::reference::Intervals,
        max_ref: i64,
    ) -> Result<Self> {
        let contig = sites[from].contig.clone();
        let seq: Vec<u8> = reference[&contig].to_ascii_uppercase();
        // As wide as keeps about CACHE_READS reads in memory, but wide enough that few windows
        // start near the end of a stretch (at least twice the window).
        let probe_hi = sites[from].pos0.max(0) + PROBE_BP;
        bam.fetch((tid, sites[from].pos0.max(0), probe_hi))?;
        let density = bam.records().filter_map(Result::ok).count() as f64 / PROBE_BP as f64;
        let span = if density > 0.0 {
            let two_span = cfg.max_span.saturating_mul(2);
            ((CACHE_READS as f64 / density) as i64)
                .clamp(two_span.max(1_000), 5_000.max(two_span))
        } else {
            5_000.max(cfg.max_span.saturating_mul(2))
        };
        let mut to = from;
        while to < sites.len()
            && sites[to].contig == contig
            && sites[to].pos0 - sites[from].pos0 <= span
        {
            to += 1;
        }
        // The last allele a window starting before `to` can reach.
        let reach = sites[to - 1].pos0 + cfg.max_span;
        let mut last = to - 1;
        while last + 1 < sites.len()
            && sites[last + 1].contig == contig
            && sites[last + 1].pos0 <= reach
        {
            last += 1;
        }
        // A read bears on alleles from this far left of its start (a window reaches back to its first
        // allele, and an indel can be written left of the read) up to just past its end.
        let margin = cfg.max_span + max_ref + 1;
        let (lo, hi) = (sites[from].pos0.max(0), sites[last].pos0 + max_ref + 2);
        bam.fetch((tid, lo, hi))?;
        let scope = &sites[from..=last];
        // The first window is complete once reads are in up to its `hi`; only then may the cap cut.
        let first_hi = window_bounds(sites, from, cfg.max_span).2;
        let mut cut: Option<i64> = None;
        let mut reads = Vec::new();
        let mut arena: Vec<u8> = Vec::new();
        let mut states: Vec<u8> = Vec::new();
        let mut mol_scratch: Vec<u8> = Vec::new();
        let mut rec = bam::Record::new();
        while let Some(res) = bam.read(&mut rec) {
            res?;
            let voff = bam.tell();
            if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
                continue;
            }
            let (start, end) = (rec.pos(), rec.cigar().end_pos());
            if reads.len() >= HARD_CAP_READS && start >= first_hi {
                cut = Some(start);
                break;
            }
            let first = scope.partition_point(|s| s.pos0 < start - margin);
            let stop = scope.partition_point(|s| s.pos0 <= end + 2);
            if first >= stop {
                continue;
            }
            states.clear();
            states.resize(stop - first, NA);
            read_states(&rec, &scope[first..stop], &seq, cfg, primers, &mut states);
            if states.iter().all(|&s| s == NA) {
                continue;
            }
            reads.push(CachedRead {
                start: start as i32,
                end: end as i32,
                key: crate::read_identity::molecule_key_at(&mut mol_scratch, &rec, Some(voff)),
                first: from + first,
                offset: arena.len(),
                len: states.len(),
            });
            arena.extend_from_slice(&states);
        }
        // After a cut, only windows whose reads all start before the cut are complete.
        if let Some(position) = cut {
            let mut complete = from + 1;
            while complete < to && window_bounds(sites, complete, cfg.max_span).2 <= position {
                complete += 1;
            }
            to = complete;
        }
        reads.sort_by_key(|r| r.start);
        let max_len = reads.iter().map(|r| r.end - r.start).max().unwrap_or(0);
        Ok(Self {
            contig,
            from,
            to,
            reads,
            arena,
            max_len,
        })
    }

    /// Reads overlapping the half-open reference interval `[lo, hi)`.
    fn overlapping(&self, lo: i64, hi: i64) -> impl Iterator<Item = &CachedRead> {
        let begin = self
            .reads
            .partition_point(|r| i64::from(r.start) <= lo - i64::from(self.max_len));
        let stop = self.reads.partition_point(|r| i64::from(r.start) < hi);
        self.reads[begin..stop]
            .iter()
            .filter(move |r| i64::from(r.end) > lo)
    }

    fn states(&self, read: &CachedRead) -> &[u8] {
        &self.arena[read.offset..read.offset + read.len]
    }
}

/// The state of every molecule at the alleles `i..=j`, mates combined (`CONFLICT` where they disagree).
/// `pos:REF>ALT` of each allele, comma-separated (the `sites` column of the tables).
pub(crate) fn block_label(block: &[Site]) -> String {
    block
        .iter()
        .map(|s| {
            format!(
                "{}:{}>{}",
                s.pos0 + 1,
                String::from_utf8_lossy(&s.reference),
                String::from_utf8_lossy(&s.alt)
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

pub(crate) fn window_molecules(
    cache: &ReadCache,
    i: usize,
    j: usize,
    lo: i64,
    hi: i64,
) -> HashMap<u128, Vec<u8>> {
    let width = j + 1 - i;
    let mut molecules: HashMap<u128, Vec<u8>> = HashMap::new();
    let mut states = vec![NA; width];
    for read in cache.overlapping(lo, hi) {
        states.fill(NA);
        let (first, read_states) = (read.first, cache.states(read));
        let (from_site, to_site) = (first.max(i), (first + read_states.len()).min(j + 1));
        if from_site < to_site {
            states[from_site - i..to_site - i]
                .copy_from_slice(&read_states[from_site - first..to_site - first]);
        }
        if states.iter().all(|&s| s == NA) {
            continue;
        }
        let entry = molecules.entry(read.key).or_insert_with(|| vec![NA; width]);
        for (slot, &s) in entry.iter_mut().zip(&states) {
            *slot = match (*slot, s) {
                (x, NA) => x,
                (NA, y) => y,
                (x, y) if x == y => x,
                _ => CONFLICT,
            };
        }
    }
    molecules
}

pub fn run(
    reference_path: &Path,
    bam_path: &Path,
    vcf_path: &Path,
    output: &Path,
    cfg: &HaplotypeConfig,
) -> Result<HaplotypeSummary> {
    cfg.validate()?;
    crate::read_identity::validate_anonymous_pairs(bam_path)?;
    let (_, reference) = crate::reference::read_fasta(reference_path)?;
    let primers = match &cfg.primers {
        Some(path) => crate::reference::Intervals::read(path, &reference)?,
        None => crate::reference::Intervals::default(),
    };
    let mut summary = HaplotypeSummary::default();
    let sites = load_sites(vcf_path, &reference, &mut summary, false)?;
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening {}", bam_path.display()))?;
    let header = bam.header().clone();
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(output).with_context(|| format!("creating {}", output.display()))?,
    );
    writeln!(
        out,
        "block\tcontig\tfirst_pos\tlast_pos\tn_sites\tsites\thaplotype\tpattern\tmolecules\tinformative_molecules\tfrequency\tci_low\tci_high"
    )?;
    let mut block_id = 0usize;
    // Index one past the last allele of the latest block, per contig run: a block that
    // ends no later than that is contained in it and adds nothing.
    let mut covered_to = 0usize;
    let mut linked = vec![false; sites.len()];
    let max_ref = sites
        .iter()
        .map(|s| s.reference.len() as i64)
        .max()
        .unwrap_or(1);
    let mut cache: Option<ReadCache> = None;
    let mut i = 0usize;
    while i < sites.len() {
        let contig = sites[i].contig.clone();
        if cache
            .as_ref()
            .is_none_or(|c| i >= c.to || c.contig != contig)
        {
            let Some(tid) = header.tid(contig.as_bytes()) else {
                bail!("VCF contig {contig} is absent from the BAM");
            };
            cache = Some(ReadCache::build(
                &mut bam, tid, &reference, &sites, i, cfg, &primers, max_ref,
            )?);
        }
        let cache_ref = cache.as_ref().expect("cache built above");
        let (j, lo, hi) = window_bounds(&sites, i, cfg.max_span);
        let window = &sites[i..=j];
        let molecules = window_molecules(cache_ref, i, j, lo, hi);
        // Longest run of sites that at least min_molecules molecules all inform.
        let informative =
            |m: &Vec<u8>, upto: usize| m[..=upto].iter().all(|&s| s == REF || s == ALT);
        let mut k = 0usize;
        for upto in 1..window.len() {
            if molecules.values().filter(|m| informative(m, upto)).count() >= cfg.min_molecules {
                k = upto;
            } else {
                break;
            }
        }
        if k == 0 || i + k < covered_to {
            i += 1;
            continue;
        }
        covered_to = i + k + 1;
        for flag in &mut linked[i..=i + k] {
            *flag = true;
        }
        block_id += 1;
        summary.blocks += 1;
        let block = &window[..=k];
        summary.widest_block = summary.widest_block.max(block[k].pos0 - block[0].pos0 + 1);
        let mut patterns: HashMap<Vec<u8>, usize> = HashMap::new();
        for m in molecules.values().filter(|m| informative(m, k)) {
            *patterns.entry(m[..=k].to_vec()).or_insert(0) += 1;
        }
        let total: usize = patterns.values().sum();
        let mut rows: Vec<(Vec<u8>, usize)> = patterns.into_iter().collect();
        rows.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        let label = block_label(block);
        let (mut other, mut shown) = (0usize, 0usize);
        for (pattern, count) in &rows {
            if *count < cfg.min_haplotype_molecules
                || (*count as f64) < cfg.min_haplotype_fraction * total as f64
            {
                other += count;
                continue;
            }
            shown += 1;
            let text: String = pattern
                .iter()
                .map(|&s| if s == ALT { '1' } else { '0' })
                .collect();
            let (lo_ci, hi_ci) = stats::wilson(*count, total);
            writeln!(
                out,
                "{block_id}\t{contig}\t{}\t{}\t{}\t{label}\tH{shown}\t{text}\t{count}\t{total}\t{:.6}\t{lo_ci:.6}\t{hi_ci:.6}",
                block[0].pos0 + 1,
                block[k].pos0 + 1,
                k + 1,
                *count as f64 / total as f64
            )?;
            summary.haplotype_rows += 1;
        }
        if other > 0 {
            let (lo_ci, hi_ci) = stats::wilson(other, total);
            writeln!(
                out,
                "{block_id}\t{contig}\t{}\t{}\t{}\t{label}\tother\t.\t{other}\t{total}\t{:.6}\t{lo_ci:.6}\t{hi_ci:.6}",
                block[0].pos0 + 1,
                block[k].pos0 + 1,
                k + 1,
                other as f64 / total as f64
            )?;
        }
        i += 1;
    }
    summary.linked_sites = linked.iter().filter(|&&l| l).count();
    summary.unlinked_sites = sites.len() - summary.linked_sites;
    out.flush()?;
    Ok(summary)
}

pub fn render_summary(s: &HaplotypeSummary) -> String {
    let n = |v: usize| crate::report::thousands(v as u64);
    let blocks = match s.blocks {
        1 => format!("1 phase block ({} bp)", n(s.widest_block as usize)),
        b => format!("{} overlapping phase blocks (widest {} bp)", n(b), n(s.widest_block as usize)),
    };
    let mut out = format!("  Alleles: {} phased in {blocks}", n(s.linked_sites));
    if s.unlinked_sites > 0 {
        out += &format!(", {} with no partner", n(s.unlinked_sites));
    }
    let mut left_out = Vec::new();
    if s.unsupported > 0 {
        left_out.push(format!("{} of unsupported types", n(s.unsupported)));
    }
    if s.multiallelic > 0 {
        left_out.push(format!("{} sharing a position", n(s.multiallelic)));
    }
    if !left_out.is_empty() {
        out += &format!("; left out: {}", left_out.join(", "));
    }
    out + &format!("\n  Haplotypes: {}\n", n(s.haplotype_rows))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;

    #[test]
    fn long_read_shifted_indel_is_na_not_ref() {
        let reference = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let sites = vec![
            Site {
                contig: "ctg".into(),
                pos0: 15,
                reference: vec![reference[15]],
                alt: vec![reference[15], b'G', b'G', b'A'],
                kind: Kind::Ins,
                event: (16, b"GGA".to_vec()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            },
            Site {
                contig: "ctg".into(),
                pos0: 15,
                reference: reference[15..19].to_vec(),
                alt: vec![reference[15]],
                kind: Kind::Del,
                event: (16, reference[16..19].to_vec()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            },
        ];
        let primers = crate::reference::Intervals::default();
        let cfg = HaplotypeConfig {
            long_reads: true,
            ..HaplotypeConfig::default()
        };
        let make = |cigar: CigarString, seq: &[u8]| {
            let mut rec = bam::Record::new();
            rec.set(b"r", Some(&cigar), seq, &vec![30u8; seq.len()]);
            rec.set_tid(0);
            rec.set_pos(0);
            rec
        };
        let mut state = vec![NA; 2];

        // Clean reference read spans the loci with intact flanks.
        let clean = make(CigarString(vec![Cigar::Match(30)]), &reference[..30]);
        read_states(&clean, &sites, reference, &cfg, &primers, &mut state);
        assert_eq!(state, vec![REF, REF]);

        // Insertion shifted 1 bp left (at pos0=14): anchor 15.. sits 1 bp after the segment start -> NA, not REF.
        let mut seq_ins_left = reference[..15].to_vec();
        seq_ins_left.extend_from_slice(b"CCA");
        seq_ins_left.extend_from_slice(&reference[15..30]);
        let shifted_ins = make(
            CigarString(vec![Cigar::Match(15), Cigar::Ins(3), Cigar::Match(15)]),
            &seq_ins_left,
        );
        read_states(&shifted_ins, &sites, reference, &cfg, &primers, &mut state);
        assert_eq!(state, vec![NA, NA]);

        // Shifted deletion touching the downstream flank of the insertion site (1 bp after pos0+1) -> NA, not REF.
        let mut seq_del_right = reference[..17].to_vec();
        seq_del_right.extend_from_slice(&reference[20..30]);
        let shifted_del = make(
            CigarString(vec![Cigar::Match(17), Cigar::Del(3), Cigar::Match(10)]),
            &seq_del_right,
        );
        read_states(&shifted_del, &sites, reference, &cfg, &primers, &mut state);
        assert_eq!(state, vec![NA, NA]);

        // Exact insertion and exact deletion still evaluate as ALT for their own site.
        let mut seq_ins_exact = reference[..16].to_vec();
        seq_ins_exact.extend_from_slice(b"GGA");
        seq_ins_exact.extend_from_slice(&reference[16..30]);
        let exact_ins = make(
            CigarString(vec![Cigar::Match(16), Cigar::Ins(3), Cigar::Match(14)]),
            &seq_ins_exact,
        );
        read_states(&exact_ins, &sites, reference, &cfg, &primers, &mut state);
        assert_eq!(state, vec![ALT, NA]);
    }

    #[test]
    fn long_read_multi_bp_shifted_indel_pad() {
        let reference = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let ins_seq = b"GGATCCAA".to_vec();
        let mut alt = vec![reference[15]];
        alt.extend_from_slice(&ins_seq);
        let sites = vec![Site {
            contig: "ctg".into(),
            pos0: 15,
            reference: vec![reference[15]],
            alt,
            kind: Kind::Ins,
            event: (16, ins_seq),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let primers = crate::reference::Intervals::default();
        let long_cfg = HaplotypeConfig {
            long_reads: true,
            ..HaplotypeConfig::default()
        };
        let short_cfg = HaplotypeConfig::default();
        let make = |cigar: CigarString, seq: &[u8]| {
            let mut rec = bam::Record::new();
            rec.set(b"r", Some(&cigar), seq, &vec![30u8; seq.len()]);
            rec.set_tid(0);
            rec.set_pos(0);
            rec
        };
        let mut state = vec![NA; 1];

        // 8-bp insertion placed 6 bp downstream (r=22): within pad=10 of [15..16] -> NA on long reads.
        let mut seq_8 = reference[..22].to_vec();
        seq_8.extend_from_slice(b"GGATCCAA");
        seq_8.extend_from_slice(&reference[22..32]);
        let shifted_8 = make(
            CigarString(vec![Cigar::Match(22), Cigar::Ins(8), Cigar::Match(10)]),
            &seq_8,
        );
        read_states(&shifted_8, &sites, reference, &long_cfg, &primers, &mut state);
        assert_eq!(state, vec![NA]);

        // Short reads are unaffected by the long-read shifted-indel pad.
        read_states(&shifted_8, &sites, reference, &short_cfg, &primers, &mut state);
        assert_eq!(state, vec![REF]);

        // Random 1-bp insertion 6 bp downstream (r=22) does not suppress REF on long reads.
        let mut seq_1 = reference[..22].to_vec();
        seq_1.push(b'G');
        seq_1.extend_from_slice(&reference[22..32]);
        let err_1 = make(
            CigarString(vec![Cigar::Match(22), Cigar::Ins(1), Cigar::Match(10)]),
            &seq_1,
        );
        read_states(&err_1, &sites, reference, &long_cfg, &primers, &mut state);
        assert_eq!(state, vec![REF]);
    }

    #[test]
    fn eqx_cigar_mismatch_reads_as_alt_on_long_reads() {
        let reference = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 10,
            reference: vec![b'G'],
            alt: vec![b'A'],
            kind: Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cfg = HaplotypeConfig {
            long_reads: true,
            ..HaplotypeConfig::default()
        };
        let mut seq = reference.to_vec();
        seq[10] = b'A';
        let mut rec = bam::Record::new();
        let cigar = CigarString(vec![Cigar::Equal(10), Cigar::Diff(1), Cigar::Equal(21)]);
        rec.set(b"r", Some(&cigar), &seq, &vec![30u8; seq.len()]);
        rec.set_pos(0);
        let mut state = vec![NA; 1];
        read_states(&rec, &sites, reference, &cfg, &crate::reference::Intervals::default(), &mut state);
        assert_eq!(state, vec![ALT]);
    }

    #[test]
    fn long_read_indel_pad_requires_same_kind_and_commensurate_size() {
        let reference = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let ins_seq = b"GGATCCAA".to_vec();
        let mut alt = vec![reference[15]];
        alt.extend_from_slice(&ins_seq);
        let sites = vec![Site {
            contig: "ctg".into(),
            pos0: 15,
            reference: vec![reference[15]],
            alt,
            kind: Kind::Ins,
            event: (16, ins_seq),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let primers = crate::reference::Intervals::default();
        let long_cfg = HaplotypeConfig {
            long_reads: true,
            ..HaplotypeConfig::default()
        };
        let make = |cigar: CigarString, seq: &[u8]| {
            let mut rec = bam::Record::new();
            rec.set(b"r", Some(&cigar), seq, &vec![30u8; seq.len()]);
            rec.set_tid(0);
            rec.set_pos(0);
            rec
        };
        let mut state = vec![NA; 1];

        // Opposite-kind 8-bp deletion nearby does not mask Kind::Ins REF.
        let del_seq = [&reference[..22], &reference[30..40]].concat();
        let opp_del = make(
            CigarString(vec![Cigar::Match(22), Cigar::Del(8), Cigar::Match(10)]),
            &del_seq,
        );
        read_states(&opp_del, &sites, reference, &long_cfg, &primers, &mut state);
        assert_eq!(state, vec![REF]);

        // Same-kind 2-bp insertion near an 8-bp insertion (min_len=4) stays REF.
        let ins2_seq = [&reference[..22], b"GG".as_slice(), &reference[22..40]].concat();
        let small_ins = make(
            CigarString(vec![Cigar::Match(22), Cigar::Ins(2), Cigar::Match(18)]),
            &ins2_seq,
        );
        read_states(&small_ins, &sites, reference, &long_cfg, &primers, &mut state);
        assert_eq!(state, vec![REF]);

        // Same-kind commensurate 4-bp insertion near an 8-bp insertion masks to NA.
        let ins4_seq = [&reference[..22], b"GGAT".as_slice(), &reference[22..40]].concat();
        let comm_ins = make(
            CigarString(vec![Cigar::Match(22), Cigar::Ins(4), Cigar::Match(18)]),
            &ins4_seq,
        );
        read_states(&comm_ins, &sites, reference, &long_cfg, &primers, &mut state);
        assert_eq!(state, vec![NA]);
    }

    #[test]
    fn load_sites_handles_bnd_right_padded_del_and_spanning_star() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_load_sites_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        // Contig starts with G followed by A so right-padded POS=1 GA->A deletes leading G.
        let ref_seq = b"GATCGTACGTACGTACGT".to_vec();
        let vcf_path = dir.join("edge.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=ctg,length=18>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t0\t.\tG\tG[ctg:5[\t60\tPASS\t.\n\
             ctg\t1\t.\tGA\tA\t60\tPASS\t.\n\
             ctg\t5\t.\tG\tC,*\t60\tPASS\t.\n",
        )
        .unwrap();
        let reference = HashMap::from([("ctg".to_owned(), ref_seq)]);
        let mut summary = HaplotypeSummary::default();
        let sites = load_sites(&vcf_path, &reference, &mut summary, true).unwrap();
        assert_eq!(summary.sites, 4);
        assert_eq!(summary.unsupported, 2, "POS=0 breakend and * placeholder are unsupported");
        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].pos0, 0);
        assert_eq!(sites[0].kind, Kind::Del);
        assert_eq!(sites[0].event, (0, b"G".to_vec()));
        assert_eq!(sites[1].pos0, 4);
        assert_eq!(sites[1].kind, Kind::Snv);
        assert_eq!(sites[1].alt, b"C");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn read_cache_handles_more_than_65535_sites_without_wrapping() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_cache_u16_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let n_sites = 65_536usize;
        let contig_len = 70_000usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let sites: Vec<Site> = (0..n_sites)
            .map(|p| Site {
                contig: "ctg".into(),
                pos0: p as i64,
                reference: vec![ref_seq[p]],
                alt: vec![if ref_seq[p] == b'A' { b'G' } else { b'A' }],
                kind: Kind::Snv,
                event: (0, Vec::new()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            })
            .collect();

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; contig_len];
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            let mut rec = bam::Record::new();
            rec.set(b"longread", Some(&cigar), &ref_seq, &qual);
            rec.set_tid(0);
            rec.set_pos(0);
            rec.set_mapq(60);
            writer.write(&rec).unwrap();
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let reference = HashMap::from([("ctg".to_owned(), ref_seq)]);
        let mut bam = bam::IndexedReader::from_path(&bam_path).unwrap();
        let cfg = HaplotypeConfig {
            long_reads: true,
            max_span: 70_000,
            ..HaplotypeConfig::default()
        };
        let cache = ReadCache::build(
            &mut bam,
            0,
            &reference,
            &sites,
            0,
            &cfg,
            &crate::reference::Intervals::default(),
            1,
        )
        .unwrap();
        assert_eq!(cache.reads.len(), 1);
        assert_eq!(cache.states(&cache.reads[0]).len(), n_sites);
        let mols = window_molecules(&cache, 0, 1, 0, 2);
        assert_eq!(mols.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn haplotype_config_rejects_invalid_span_and_nan_fraction() {
        for bad_span in [0, -10, i64::MAX] {
            let cfg = HaplotypeConfig {
                max_span: bad_span,
                ..HaplotypeConfig::default()
            };
            assert!(cfg.validate().is_err(), "expected error for max_span={bad_span}");
        }
        for bad_frac in [f64::NAN, f64::INFINITY, -0.1, 1.5] {
            let cfg = HaplotypeConfig {
                min_haplotype_fraction: bad_frac,
                ..HaplotypeConfig::default()
            };
            assert!(cfg.validate().is_err(), "expected error for min_haplotype_fraction={bad_frac}");
        }
    }

    #[test]
    fn load_sites_rejects_dot_filter_and_non_pass_as_filter_alleles() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_as_filter_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq = b"ACGTACGTAC".to_vec();
        let vcf_path = dir.join("sites.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=10>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             ##INFO=<ID=AS_FILTER,Number=A,Type=String,Description=\"Per-ALT filter\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t2\t.\tC\tA,G\t60\tPASS\tAF=0.1,0.9;AS_FILTER=PASS,LOW_DEPTH\n\
             ctg\t5\t.\tA\tT\t60\t.\tAF=0.5\n",
        )
        .unwrap();
        let reference = HashMap::from([("ctg".to_owned(), ref_seq)]);
        let mut summary = HaplotypeSummary::default();
        let sites = load_sites(&vcf_path, &reference, &mut summary, true).unwrap();
        assert_eq!(sites.len(), 1);
        assert_eq!((sites[0].pos0, sites[0].alt.as_slice()), (1, b"A".as_slice()));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
