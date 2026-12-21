//! Context- and heterogeneity-aware substitution error model.
//!
//! The calibrated model of [`crate::snv_model`] gives one error rate per
//! (quality, reference base, alternate base). Real sequencing errors also depend
//! on the bases being read (in sequencing order), the cycle, the strand and
//! mate, and they differ from site to site. This module adds both:
//!
//! * a multiplicative context model, `rate = calibrated(q, r, a) * m1 * m2 * ...`,
//!   with factors for the read-oriented trimer and alternate, the preceding two
//!   bases, quality-bin by cycle-bin by strand, and strand/mate by alternate.
//!   Factors are fitted from counts by iterative proportional fitting of a
//!   Poisson log-linear model (shrunk to one when data are sparse);
//! * site-to-site variation ([`SiteMixing`]): a site's error rate is the context
//!   model's times a gamma multiplier of mean 1 and variance `phi`, and a site may
//!   also carry an excess on a share of its molecules. Both are fitted by maximum
//!   likelihood on every training site, with no censoring of large counts; excesses
//!   on [`EXCESS_SPLIT`] or more of the molecules are set aside as possible variants,
//!   and the allele test is widened by the tail of what remains.
//!
//! Calibrated base rates and context coefficients are cross-fitted over five
//! folds of contiguous reference blocks. Context factors are selected from
//! their combined held-out gains. The site variation is one pooled fit to residuals
//! against those cross-fitted means; it does not withhold the tested fold.
//! This is not fully nested model selection or dispersion fitting. Sites that
//! look like variants are excluded as for the calibrated model.

use crate::bam_io;
use crate::chunk::Chunk;
use crate::config::{CallerConfig, ReadKind};
use crate::depth_cap::DepthCap;
use crate::pileup::ColumnPileup;
use crate::read_identity::KeyMap;
use crate::reference::{base_index, is_acgt, Intervals};
use crate::snv_caller::Observation;
use crate::snv_model::{
    estimate, Counts, SnvCalibrationSummary, SnvErrorModel, MAX_Q, MIN_SITE_DEPTH,
    VARIANT_SITE_COUNT, VARIANT_SITE_FRACTION,
};
use anyhow::{Context, Result};
use rust_htslib::bam;
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Number of cross-fitting folds.
pub(crate) const FOLDS: usize = 5;
/// The lowest tail probability the caller reports.
const P_FLOOR: f64 = 1e-30;
/// Contiguous reference block assigned to one fold.
const BLOCK: u64 = 1_000;
const QUALITY_BINS: usize = 9;
const CYCLE_BINS: usize = 16;
/// Cells: quality bin x (two preceding bases, read-oriented trimer) x cycle bin
/// x (strand, mate).
const CELLS: usize = QUALITY_BINS * 256 * CYCLE_BINS * 4;
/// Factor 0 is the baseline (quality bin, reference, alternate); the rest are
/// the context multipliers.
const FACTORS: usize = 5;
const GROUPS: [usize; FACTORS] = [
    QUALITY_BINS * 16,
    256,
    256,
    QUALITY_BINS * CYCLE_BINS * 2,
    16,
];
/// Pseudo-count (in expected errors) pulling a multiplier towards one.
const SHRINK: f64 = 8.0;
const SWEEPS: usize = 8;
/// Cap on the mismatches one site contributes per alternate to the context fit.
const WINSOR_MIN: usize = 5;
const WINSOR_FRACTION: f64 = 0.01;
const MULTIPLIER_RANGE: (f64, f64) = (0.1, 50.0);

pub(crate) fn block_size(total_ref_bp: u64) -> u64 {
    (total_ref_bp / FOLDS as u64).clamp(50, BLOCK)
}

pub(crate) fn fold_of(tid: u32, pos: u64, block_bp: u64) -> usize {
    ((tid as u64 * 7919 + pos / block_bp.max(1)) % FOLDS as u64) as usize
}

/// A contig's name and the `[start, end)` reference ranges its chunks cover.
type ContigRanges<'a> = (&'a str, Vec<(u64, u64)>);

/// Maps targeted reference coordinates to contiguous 0-based target offsets so `--targets`
/// populates all folds and runs dispersion estimation even on small panels within large genomes.
#[derive(Clone, Debug)]
struct TargetFolds {
    /// Per contig (`tid`), sorted non-overlapping `(start, end, cum_offset)`.
    by_tid: Vec<Vec<(u64, u64, u64)>>,
    total_bp: u64,
}

impl TargetFolds {
    fn from_chunks(chunks: &[Chunk<'_>], targets: Option<&Intervals>) -> Option<Self> {
        let targets = targets?;
        let contigs = chunks.iter().map(|c| c.tid as usize + 1).max().unwrap_or(0);
        let mut ranges_by_tid: Vec<Option<ContigRanges<'_>>> = vec![None; contigs];
        for c in chunks {
            let slot = &mut ranges_by_tid[c.tid as usize];
            match slot {
                Some((_, v)) => v.push((c.start, c.end)),
                None => *slot = Some((c.id, vec![(c.start, c.end)])),
            }
        }
        let mut by_tid = vec![Vec::new(); contigs];
        let mut cum = 0u64;
        for (tid, entry) in ranges_by_tid.into_iter().enumerate() {
            let Some((id, mut chunk_ranges)) = entry else {
                continue;
            };
            chunk_ranges.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::new();
            for (s, e) in chunk_ranges {
                if let Some(last) = merged.last_mut() {
                    if s <= last.1 {
                        last.1 = last.1.max(e);
                        continue;
                    }
                }
                merged.push((s, e));
            }
            for &(ts, te) in targets.of_contig(id) {
                for &(cs, ce) in &merged {
                    let s = ts.max(cs);
                    let e = te.min(ce);
                    if s < e {
                        by_tid[tid].push((s, e, cum));
                        cum += e - s;
                    }
                }
            }
        }
        Some(Self {
            by_tid,
            total_bp: cum,
        })
    }

    fn target_pos(&self, tid: u32, pos: u64) -> Option<u64> {
        let spans = self.by_tid.get(tid as usize)?;
        let i = spans.partition_point(|&(s, _, _)| s <= pos);
        if i > 0 {
            let (s, e, cum) = spans[i - 1];
            if pos < e {
                return Some(cum + (pos - s));
            }
        }
        None
    }

    fn fold_of(&self, tid: u32, pos: u64, block_bp: u64) -> usize {
        match self.target_pos(tid, pos) {
            Some(tp) => ((tp / block_bp.max(1)) % FOLDS as u64) as usize,
            None => fold_of(tid, pos, block_bp),
        }
    }
}

fn quality_bin(q: u8) -> usize {
    match q {
        0..=14 => 0,
        15..=19 => 1,
        20..=24 => 2,
        25..=29 => 3,
        30..=33 => 4,
        34..=36 => 5,
        37..=38 => 6,
        39..=40 => 7,
        _ => 8,
    }
}

fn at(seq: &[u8], pos: i64) -> usize {
    if pos < 0 || pos as usize >= seq.len() {
        0
    } else {
        base_index(seq[pos as usize])
    }
}

fn at_with(seq: &[u8], consensus: &[(u32, u8)], pos: i64) -> usize {
    if pos < 0 || pos as usize >= seq.len() {
        0
    } else if !consensus.is_empty() {
        match consensus.binary_search_by_key(&(pos as u32), |&(p, _)| p) {
            Ok(i) => consensus[i].1 as usize,
            Err(_) => base_index(seq[pos as usize]),
        }
    } else {
        base_index(seq[pos as usize])
    }
}

/// Reference context of a site in both read orientations. A reverse read
/// shows the reverse complement, so its "preceding" bases are the complement of
/// the following reference bases.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SiteContext {
    fold: u8,
    /// Reference base index.
    reference: u8,
    /// Two preceding bases and trimer, as `p2 * 64 + p1 * 16 + r * 4 + n1`.
    forward: u8,
    reverse: u8,
}

impl SiteContext {
    #[cfg(test)]
    fn new(seq: &[u8], tid: u32, pos: u64, block_bp: u64) -> Self {
        Self::with_consensus_and_fold(seq, &[], pos, fold_of(tid, pos, block_bp), at(seq, pos as i64))
    }

    /// Context using the sample's majority bases at flanking positions (`pos ± 1, ± 2`) so a
    /// consensus substitution updates the k-mer context seen by neighbouring bases.
    fn with_consensus_and_fold(
        seq: &[u8],
        consensus: &[(u32, u8)],
        pos: u64,
        fold: usize,
        center: usize,
    ) -> Self {
        let p = pos as i64;
        let (m2, m1, r, n1, n2) = (
            at_with(seq, consensus, p - 2),
            at_with(seq, consensus, p - 1),
            center,
            at_with(seq, consensus, p + 1),
            at_with(seq, consensus, p + 2),
        );
        let pack = |a: usize, b: usize, c: usize, d: usize| (a * 64 + b * 16 + c * 4 + d) as u8;
        Self {
            fold: fold as u8,
            reference: r as u8,
            forward: pack(m2, m1, r, n1),
            reverse: pack(3 - n2, 3 - n1, 3 - r, 3 - m1),
        }
    }

    fn context(&self, reverse: bool) -> usize {
        (if reverse { self.reverse } else { self.forward }) as usize
    }
}

fn cell_index(qb: usize, ctx: usize, cb: usize, reverse: bool, second: bool) -> usize {
    ((qb * 256 + ctx) * CYCLE_BINS + cb) * 4 + (reverse as usize) * 2 + second as usize
}

/// Group of each factor for a (quality bin, context, cycle bin, strand, mate)
/// and the ref-oriented alternate `alt`.
fn group_ids(
    qb: usize,
    ctx: usize,
    cb: usize,
    reverse: bool,
    second: bool,
    alt: usize,
) -> [usize; FACTORS] {
    let rev = reverse as usize;
    let rr = (ctx >> 2) & 3;
    let reference = if reverse { 3 - rr } else { rr };
    let ra = if reverse { 3 - alt } else { alt };
    [
        (qb * 4 + reference) * 4 + alt,
        ra * 64 + (ctx & 63),
        ra * 64 + (ctx >> 2),
        (qb * CYCLE_BINS + cb) * 2 + rev,
        (rev * 2 + second as usize) * 4 + ra,
    ]
}

fn decode(cell: usize) -> (usize, usize, usize, bool, bool) {
    let flags = cell & 3;
    let rest = cell >> 2;
    let cb = rest % CYCLE_BINS;
    let rest = rest / CYCLE_BINS;
    (rest >> 8, rest & 255, cb, flags >> 1 == 1, flags & 1 == 1)
}

// ---------------------------------------------------------------- counting

/// One usable read base at a training site.
#[derive(Clone, Copy)]
struct ReadBase {
    quality: u8,
    base: u8,
    reverse: bool,
    second: bool,
    cycle: u16,
}

/// Callback for one qualifying site: position, reference index, usable read
/// bases and whether the site looks like a variant.
type Visit<'a> = dyn FnMut(u64, usize, &[ReadBase], bool) + 'a;

/// Visit every site that qualifies for training (or for exclusion): passes the
/// position, the reference index, the usable read bases, the per-base counts
/// and whether the site looks like a variant.
fn scan_chunk(
    reader: &mut bam::IndexedReader,
    chunk: &Chunk<'_>,
    targets: Option<&Intervals>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
    visit: &mut Visit<'_>,
) -> Result<()> {
    let mut pileups = ColumnPileup::new(
        reader,
        chunk.tid,
        chunk.start,
        chunk.end,
        true,
        cfg.reads == ReadKind::Long,
        cfg.min_mapq,
        cfg.exclude_duplicates,
        depth_cap,
    )?;
    let mut observed: Vec<ReadBase> = Vec::new();
    // Calling counts one observation per molecule (mates that agree keep the better base, mates
    // that disagree are dropped); training counts the same, so the rates it learns are those of
    // the population it tests.
    let mut by_molecule: KeyMap<usize> = KeyMap::default();
    let mut dead: Vec<bool> = Vec::new();
    while let Some(pos) = pileups.next_column()? {
        if pos as usize >= chunk.seq.len() {
            continue;
        }
        let ref_base = chunk.seq[pos as usize];
        if !is_acgt(ref_base) || targets.is_some_and(|t| !t.contains(chunk.id, pos)) {
            continue;
        }
        let contig_primers = primers.of_contig(chunk.id);
        observed.clear();
        by_molecule.clear();
        dead.clear();
        for aln in pileups.entries() {
            let Some(qpos) = aln.qpos else { continue };
            let rec = aln.record;
            let seq = rec.seq();
            let (true, Some(&bq)) = (qpos < seq.len(), rec.qual().get(qpos)) else {
                continue;
            };
            let base = seq[qpos].to_ascii_uppercase();
            if !is_acgt(base) || bq == 255 || bq < cfg.min_baseq {
                continue;
            }
            if bam_io::in_primer_end_rec(
                contig_primers,
                rec,
                (rec.pos().max(0) as u64, aln.end_pos),
                pos,
                cfg.reads == ReadKind::Long,
            ) || aln.junction_masked
                || aln.indel_masked
            {
                continue;
            }
            let reverse = rec.is_reverse();
            let cycle = if reverse { seq.len() - 1 - qpos } else { qpos };
            let read_base = ReadBase {
                quality: bq,
                base: base_index(base) as u8,
                reverse,
                second: rec.is_last_in_template(),
                cycle: cycle.min(u16::MAX as usize) as u16,
            };
            match by_molecule.get(&aln.molecule) {
                Some(&i) if observed[i].base != read_base.base => dead[i] = true,
                Some(&i) => {
                    if read_base.quality > observed[i].quality {
                        observed[i] = read_base;
                    }
                }
                None => {
                    by_molecule.insert(aln.molecule, observed.len());
                    observed.push(read_base);
                    dead.push(false);
                }
            }
        }
        let mut index = 0;
        observed.retain(|_| {
            index += 1;
            !dead[index - 1]
        });
        let mut per_base = [0usize; 4];
        for o in &observed {
            per_base[o.base as usize] += 1;
        }
        if observed.len() < MIN_SITE_DEPTH {
            continue;
        }
        let r = base_index(ref_base);
        let strongest_alt = (0..4)
            .filter(|&b| b != r)
            .map(|b| per_base[b])
            .max()
            .unwrap_or(0);
        let variant_like = strongest_alt >= VARIANT_SITE_COUNT
            && strongest_alt as f64 >= VARIANT_SITE_FRACTION * observed.len() as f64;
        visit(pos, r, &observed, variant_like);
    }
    Ok(())
}

/// Cross-tabulated counts of one fold.
#[derive(Clone)]
struct CrossTab {
    n: Vec<u64>,
    /// errors[cell * 4 + alternate]
    e: Vec<u64>,
}

impl CrossTab {
    fn new() -> Self {
        Self {
            n: vec![0; CELLS],
            e: vec![0; CELLS * 4],
        }
    }
}

#[derive(Clone)]
struct FoldCounts {
    tab: CrossTab,
    plain: Counts,
}

impl FoldCounts {
    fn new() -> Self {
        Self {
            tab: CrossTab::new(),
            plain: Counts::new(),
        }
    }

    fn merge(&mut self, other: &Self) {
        for (a, b) in self.tab.n.iter_mut().zip(&other.tab.n) {
            *a += b;
        }
        for (a, b) in self.tab.e.iter_mut().zip(&other.tab.e) {
            *a += b;
        }
        self.plain.merge(&other.plain);
    }
}

fn subtract_plain(total: &Counts, part: &Counts) -> Counts {
    let mut out = total.clone();
    for q in 0..=MAX_Q {
        for r in 0..4 {
            out.observations[q][r] -= part.observations[q][r];
            for a in 0..4 {
                out.errors[q][r][a] -= part.errors[q][r][a];
            }
        }
    }
    out.sites -= part.sites;
    out.excluded_sites -= part.excluded_sites;
    out
}

type ConsensusBases = Vec<Vec<(u32, u8)>>;
type WorkerCounts = (Vec<FoldCounts>, Vec<(u32, u32, u8)>);

#[allow(clippy::too_many_arguments)]
fn count_chunks(
    bam_path: &Path,
    chunks: &[Chunk<'_>],
    targets: Option<&Intervals>,
    target_folds: Option<&TargetFolds>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
    block_bp: u64,
) -> Result<(Vec<FoldCounts>, ConsensusBases)> {
    let next = AtomicUsize::new(0);
    let workers = cfg.threads.min(chunks.len()).max(1);
    let contigs = chunks.iter().map(|c| c.tid as usize + 1).max().unwrap_or(0);
    std::thread::scope(|scope| -> Result<(Vec<FoldCounts>, ConsensusBases)> {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                let next = &next;
                scope.spawn(move || -> Result<WorkerCounts> {
                    let mut reader = bam::IndexedReader::from_path(bam_path)
                        .context("opening BAM for the SNV context model")?;
                    bam_io::set_extra_threads(&mut reader, workers);
                    let mut folds = vec![FoldCounts::new(); FOLDS];
                    let mut majority = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(chunk) = chunks.get(i) else { break };
                        scan_chunk(
                            &mut reader,
                            chunk,
                            targets,
                            primers,
                            cfg,
                            depth_cap,
                            &mut |pos, r, observed, variant_like| {
                                let fold_idx = target_folds.map_or_else(
                                    || fold_of(chunk.tid, pos, block_bp),
                                    |tf| tf.fold_of(chunk.tid, pos, block_bp),
                                );
                                let site = SiteContext::with_consensus_and_fold(
                                    chunk.seq,
                                    &[],
                                    pos,
                                    fold_idx,
                                    at(chunk.seq, pos as i64),
                                );
                                let fold = &mut folds[site.fold as usize];
                                if variant_like {
                                    fold.plain.excluded_sites += 1;
                                    let mut per_base = [0usize; 4];
                                    for o in observed {
                                        per_base[o.base as usize] += 1;
                                    }
                                    if let Some((best, &n)) = per_base
                                        .iter()
                                        .enumerate()
                                        .filter(|&(b, _)| b != r)
                                        .max_by_key(|&(_, &n)| n)
                                    {
                                        if n * 2 > observed.len() {
                                            majority.push((chunk.tid, pos as u32, best as u8));
                                        }
                                    }
                                    return;
                                }
                                fold.plain.sites += 1;
                                // Winsorize: a site/alternate contributes at most
                                // `cap` mismatches to the context fit, so a few
                                // hot sites cannot pull the factors around.
                                let cap = WINSOR_MIN
                                    .max((WINSOR_FRACTION * observed.len() as f64).ceil() as usize);
                                let mut kept = [0usize; 4];
                                for o in observed {
                                    let q = (o.quality as usize).min(MAX_Q);
                                    let b = o.base as usize;
                                    fold.plain.observations[q][r] += 1;
                                    let cell = cell_index(
                                        quality_bin(o.quality),
                                        site.context(o.reverse),
                                        (o.cycle as usize / 10).min(CYCLE_BINS - 1),
                                        o.reverse,
                                        o.second,
                                    );
                                    fold.tab.n[cell] += 1;
                                    if b != r {
                                        fold.plain.errors[q][r][b] += 1;
                                        if kept[b] < cap {
                                            kept[b] += 1;
                                            fold.tab.e[cell * 4 + b] += 1;
                                        }
                                    }
                                }
                            },
                        )?;
                    }
                    Ok((folds, majority))
                })
            })
            .collect();
        let mut total = vec![FoldCounts::new(); FOLDS];
        let mut consensus: ConsensusBases = vec![Vec::new(); contigs];
        for handle in handles {
            let (part, majority) = handle.join().expect("SNV context worker panicked")?;
            for (t, p) in total.iter_mut().zip(&part) {
                t.merge(p);
            }
            for (tid, pos, base) in majority {
                consensus[tid as usize].push((pos, base));
            }
        }
        for list in &mut consensus {
            list.sort_unstable_by_key(|&(pos, _)| pos);
            list.dedup_by_key(|(pos, _)| *pos);
        }
        Ok((total, consensus))
    })
}

// ------------------------------------------------------------------ fitting

struct Row {
    cell: u32,
    alt: u8,
    groups: [u16; FACTORS],
}

fn build_rows(total: &CrossTab) -> Vec<Row> {
    let mut rows = Vec::new();
    for (cell, &n) in total.n.iter().enumerate().take(CELLS) {
        if n == 0 {
            continue;
        }
        let (qb, ctx, cb, reverse, second) = decode(cell);
        let rr = (ctx >> 2) & 3;
        let reference = if reverse { 3 - rr } else { rr };
        for alt in (0..4).filter(|&a| a != reference) {
            let g = group_ids(qb, ctx, cb, reverse, second, alt);
            rows.push(Row {
                cell: cell as u32,
                alt: alt as u8,
                groups: g.map(|x| x as u16),
            });
        }
    }
    rows
}

#[derive(Clone)]
struct Multipliers {
    /// m[f][group], factor 0 is the quality-bin baseline rate.
    m: [Vec<f64>; FACTORS],
    /// Overall rate the baseline factor is relative to.
    rate0: f64,
}

/// Fit the log-linear model to `train` by iterative proportional fitting.
fn fit(rows: &[Row], train: &CrossTab, active: [bool; FACTORS]) -> Multipliers {
    let exposure: Vec<f64> = rows
        .iter()
        .map(|r| train.n[r.cell as usize] as f64)
        .collect();
    let observed: Vec<f64> = rows
        .iter()
        .map(|r| train.e[r.cell as usize * 4 + r.alt as usize] as f64)
        .collect();
    let total_o: f64 = observed.iter().sum();
    let total_x: f64 = exposure.iter().sum();
    let rate0 = if total_x > 0.0 {
        total_o / total_x
    } else {
        0.0
    };
    let mut mu: Vec<f64> = exposure.iter().map(|x| x * rate0).collect();
    let mut m: [Vec<f64>; FACTORS] = std::array::from_fn(|f| vec![1.0; GROUPS[f]]);
    for _ in 0..SWEEPS {
        for f in (0..FACTORS).filter(|&f| active[f]) {
            let shrink = if f == 0 { 0.5 } else { SHRINK };
            let mut ob = vec![0.0; GROUPS[f]];
            let mut xb = vec![0.0; GROUPS[f]];
            for (i, r) in rows.iter().enumerate() {
                let g = r.groups[f] as usize;
                ob[g] += observed[i];
                xb[g] += mu[i];
            }
            let ratio: Vec<f64> = (0..GROUPS[f])
                .map(|g| (ob[g] + shrink) / (xb[g] + shrink))
                .collect();
            for (i, r) in rows.iter().enumerate() {
                mu[i] *= ratio[r.groups[f] as usize];
            }
            for g in 0..GROUPS[f] {
                m[f][g] *= ratio[g];
            }
        }
    }
    // Make each context factor average one over the data, moving the scale
    // into the baseline; the calling-time baseline is the calibrated rate.
    for f in (1..FACTORS).filter(|&f| active[f]) {
        let mut xb = vec![0.0; GROUPS[f]];
        for (i, r) in rows.iter().enumerate() {
            xb[r.groups[f] as usize] += mu[i];
        }
        let total: f64 = xb.iter().sum();
        let without: f64 = (0..GROUPS[f]).map(|g| xb[g] / m[f][g]).sum();
        if total > 0.0 && without > 0.0 {
            let scale = total / without;
            for v in m[f].iter_mut() {
                *v = (*v / scale).clamp(MULTIPLIER_RANGE.0, MULTIPLIER_RANGE.1);
            }
            for v in m[0].iter_mut() {
                *v *= scale;
            }
        }
    }
    Multipliers { m, rate0 }
}

/// Held-out Poisson log-likelihood of `held` (up to a constant) under a fitted
/// model that uses its first `factors` factors.
fn heldout_loglik(rows: &[Row], held: &CrossTab, fit: &Multipliers) -> f64 {
    let mut ll = 0.0;
    for r in rows {
        let n = held.n[r.cell as usize] as f64;
        if n == 0.0 {
            continue;
        }
        let o = held.e[r.cell as usize * 4 + r.alt as usize] as f64;
        let mut mu = n * fit.rate0;
        for f in 0..FACTORS {
            mu *= fit.m[f][r.groups[f] as usize];
        }
        if mu > 0.0 {
            ll += o * mu.ln() - mu;
        }
    }
    ll
}

// -------------------------------------------------------------- the model

struct FoldModel {
    calibrated: SnvErrorModel,
    /// Context multipliers for factors 1.., as f32 for cache.
    multiplier: [Vec<f32>; FACTORS - 1],
}

/// Context-aware error model with cross-fitted folds and site dispersion.
pub(crate) struct ContextModel {
    folds: Vec<FoldModel>,
    /// Distribution of the site-level multiplier of the error rate.
    site_mixing: SiteMixing,
    contextual: bool,
    block_bp: u64,
    /// Per contig, sorted `(pos, base_index)` of non-reference majority bases (`>50%` of usable
    /// molecules) so flanking k-mer contexts reflect the sample's consensus sequence.
    consensus: ConsensusBases,
    target_folds: Option<TargetFolds>,
}

const FACTOR_NAMES: [&str; FACTORS] = [
    "quality_reference_alt",
    "trimer_alt",
    "preceding_bases_alt",
    "quality_cycle_strand",
    "strand_mate_alt",
];
/// A factor is used when it gains at least this many nats of held-out
/// log-likelihood per held-out mismatch.
const MIN_FACTOR_GAIN: f64 = 0.002;

#[derive(Clone, Debug, Serialize)]
pub struct FactorSummary {
    pub name: &'static str,
    /// Held-out log-likelihood gained over the quality/reference baseline when
    /// this factor alone is added, summed over folds.
    pub heldout_loglik_gain: f64,
    pub used: bool,
    pub multiplier_min: f64,
    pub multiplier_max: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct ContextSummary {
    pub folds: u32,
    pub block_bp: u64,
    pub training_sites: u64,
    pub heldout_mismatches: u64,
    /// Held-out log-likelihood gained by the factors in use together.
    pub heldout_loglik_gain: f64,
    /// Whether any context factor predicts held-out blocks better than the
    /// quality/reference baseline.
    pub context_used: bool,
    pub factors: Vec<FactorSummary>,
    /// Distribution of the site-level multiplier of the error rate (empty = none).
    pub site_mixing: SiteMixing,
    pub dispersion_sites: u64,
}

/// The distribution of a site's error count, learned from the training sites. A site's error rate is
/// the context model's times a gamma multiplier of mean 1 and variance `phi`; on top of that, a site
/// may carry an excess on a share `F` of its molecules (amplification errors and the like, whose share
/// does not depend on the base-call error rate). Both keep their meaning when reads are thinned, so
/// the fit does not depend on sequencing depth. A sample's own variants too rare to look variant-like
/// are training sites too, and their counts cannot be told from an excess; so excesses on
/// `EXCESS_SPLIT` or more of the molecules are set aside as possible variants, not counted as error.
#[derive(Clone, Debug, Default, Serialize)]
pub struct SiteMixing {
    /// Variance of the site's error-rate multiplier.
    pub phi: f64,
    /// `(share of molecules, weight)` of a site's excess, share 0 for none; the weights sum to 1.
    pub excess: Vec<(f64, f64)>,
    /// Share of training sites with an excess on `EXCESS_SPLIT` or more of their molecules.
    pub set_aside: f64,
}

impl SiteMixing {
    pub(crate) fn is_empty(&self) -> bool {
        self.excess.is_empty()
    }

    /// Mean, gamma variance and weight of each component's count: an excess adds `depth F` to the
    /// mean, and only the `scaled` part of the expected count varies with the site's error rate.
    fn components(&self, fixed: f64, scaled: f64, depth: f64) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        self.excess.iter().map(move |&(f, w)| {
            let mean = fixed + scaled + depth * f;
            let phi = if mean > 0.0 { self.phi * (scaled / mean).powi(2) } else { 0.0 };
            (mean, if phi < 1e-9 { 0.0 } else { phi }, w)
        })
    }

    /// Variance of the site's expected count.
    pub(crate) fn variance(&self, scaled: f64, depth: f64) -> f64 {
        let (m1, m2) = self.excess.iter().fold((0.0, 0.0), |(a, b), &(f, w)| (a + w * f, b + w * f * f));
        self.phi * scaled * scaled + depth * depth * (m2 - m1 * m1).max(0.0)
    }

    /// `ln P(K >= k)` for the count of a site of `depth` molecules whose context-model expected
    /// count is `fixed + scaled`, `scaled` being the part that varies with the site's error rate.
    pub(crate) fn ln_tail(&self, k: usize, fixed: f64, scaled: f64, depth: f64) -> f64 {
        if k == 0 {
            return 0.0;
        }
        let terms: Vec<f64> = self
            .components(fixed, scaled, depth)
            .map(|(mean, phi, w)| {
                if mean <= 0.0 {
                    f64::NEG_INFINITY
                } else {
                    w.ln() + ln_count_tail(k, mean, phi)
                }
            })
            .collect();
        let top = terms.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !top.is_finite() {
            return top;
        }
        (top + terms.iter().map(|t| (t - top).exp()).sum::<f64>().ln()).min(0.0)
    }

    /// The distribution with excesses on `split` or more of the molecules set aside.
    fn set_aside_from(mut self, split: f64) -> Self {
        let aside: f64 = self.excess.iter().filter(|e| e.0 >= split).map(|e| e.1).sum();
        if aside > 0.0 && aside < 1.0 {
            self.excess.retain(|e| e.0 < split);
            self.excess.iter_mut().for_each(|e| e.1 /= 1.0 - aside);
            self.set_aside = aside;
        }
        self
    }
}

impl ContextModel {
    fn site(&self, seq: &[u8], tid: u32, pos: u64) -> SiteContext {
        self.site_with_base(seq, tid, pos, at(seq, pos as i64))
    }

    fn site_with_base(&self, seq: &[u8], tid: u32, pos: u64, center: usize) -> SiteContext {
        let consensus = self.consensus.get(tid as usize).map_or(&[][..], Vec::as_slice);
        let fold = self.target_folds.as_ref().map_or_else(
            || fold_of(tid, pos, self.block_bp),
            |tf| tf.fold_of(tid, pos, self.block_bp),
        );
        SiteContext::with_consensus_and_fold(seq, consensus, pos, fold, center)
    }

    fn base_rate(&self, site: &SiteContext, o: &ReadBase, alt: usize) -> f64 {
        let fold = &self.folds[site.fold as usize];
        let mut rate = fold
            .calibrated
            .rate(o.quality, site.reference as usize, alt);
        if self.contextual {
            let ctx = site.context(o.reverse);
            let g = group_ids(
                quality_bin(o.quality),
                ctx,
                (o.cycle as usize / 10).min(CYCLE_BINS - 1),
                o.reverse,
                o.second,
                alt,
            );
            for (table, group) in fold.multiplier.iter().zip(&g[1..]) {
                rate *= table[*group] as f64;
            }
        }
        rate.min(1.0)
    }
}

/// The error model used by the caller.
pub(crate) struct ErrorModel(ContextModel);

impl ErrorModel {
    /// Distribution of the site-level multiplier of the error rate.
    pub(crate) fn site_mixing(&self) -> &SiteMixing {
        &self.0.site_mixing
    }

    pub(crate) fn site(&self, seq: &[u8], tid: u32, pos: u64) -> SiteContext {
        self.0.site(seq, tid, pos)
    }

    pub(crate) fn site_with_base(&self, seq: &[u8], tid: u32, pos: u64, center: usize) -> SiteContext {
        self.0.site_with_base(seq, tid, pos, center)
    }

    /// Fill `probs` with the error probability of each molecule showing `alt`
    /// without a real variant; returns the part of their sum that is scaled by
    /// site-level variation.
    pub(crate) fn probabilities(
        &self,
        site: &SiteContext,
        observations: &[Observation],
        alt: usize,
        probs: &mut Vec<f64>,
    ) -> f64 {
        self.probabilities_with_dominant(site, None, observations, alt, probs)
    }

    /// Like [`Self::probabilities`], blending with a non-reference dominant base `(dom_site, weight)`
    /// when a fixed/majority substitution replaces the reference base at the site itself.
    pub(crate) fn probabilities_with_dominant(
        &self,
        site: &SiteContext,
        dominant: Option<(&SiteContext, f64)>,
        observations: &[Observation],
        alt: usize,
        probs: &mut Vec<f64>,
    ) -> f64 {
        let mut scaled = 0.0;
        probs.clear();
        probs.extend(observations.iter().map(|o| {
            let rb = ReadBase {
                quality: o.bq,
                base: 0,
                reverse: o.reverse,
                second: o.second,
                cycle: o.cycle,
            };
            let base = match dominant {
                Some((dom_site, w)) => {
                    let p_dom = self.0.base_rate(dom_site, &rb, alt);
                    if w >= 1.0 {
                        p_dom
                    } else {
                        w * p_dom + (1.0 - w) * self.0.base_rate(site, &rb, alt)
                    }
                }
                None => self.0.base_rate(site, &rb, alt),
            };
            scaled += base * (1.0 - o.other_error());
            o.error_probability_with(base)
        }));
        scaled
    }

    /// Widen a Poisson-binomial tail for site-level over-dispersion. `p` is the
    /// tail floored at [`P_FLOOR`], `total` the expected count and `scaled` the
    /// part of it that varies from site to site.
    #[cfg(test)]
    pub(crate) fn widen(&self, p: f64, count: usize, total: f64, scaled: f64, depth: usize) -> f64 {
        self.widen_scored(p, p.ln(), count, total, scaled, depth).0
    }

    /// [`ErrorModel::widen`] plus a floor-free log-scale companion for the
    /// reported score. `ln_p` is the natural log of the unfloored tail. The
    /// second value uses the exact tail times the wide-to-Poisson ratio
    /// throughout, so it is continuous across the floor; it is never less
    /// significant than `ln` of the (floored, more conservative) first value.
    /// `depth` is the site's molecule count.
    pub(crate) fn widen_scored(
        &self,
        p: f64,
        ln_p: f64,
        count: usize,
        total: f64,
        scaled: f64,
        depth: usize,
    ) -> (f64, f64) {
        widen_with(&self.0.site_mixing, p, ln_p, count, total, scaled, depth)
    }

    /// [`ErrorModel::widen_scored`] under the sequencing-error null alone: the gamma spread of
    /// the site's rate without the learned site-level excess, which a sample's own minor strain
    /// can make up.
    pub(crate) fn widen_scored_without_excess(
        &self,
        p: f64,
        ln_p: f64,
        count: usize,
        total: f64,
        scaled: f64,
        depth: usize,
    ) -> (f64, f64) {
        let mixing = &self.0.site_mixing;
        if mixing.is_empty() {
            return (p, ln_p);
        }
        let spread = SiteMixing {
            phi: mixing.phi,
            excess: vec![(0.0, 1.0)],
            set_aside: 0.0,
        };
        widen_with(&spread, p, ln_p, count, total, scaled, depth)
    }
}

fn widen_with(
    mixing: &SiteMixing,
    p: f64,
    ln_p: f64,
    count: usize,
    total: f64,
    scaled: f64,
    depth: usize,
) -> (f64, f64) {
    if mixing.is_empty() || count as f64 <= total || total <= 0.0 {
        return (p, ln_p);
    }
    let depth = depth as f64;
    let rel_var = mixing.variance(scaled, depth) / total.powi(2);
    if rel_var < 1e-9 {
        return (p, ln_p);
    }
    let ln_wide = mixing.ln_tail(count, total - scaled, scaled, depth);
    let ln_narrow = ln_count_tail(count, total, 0.0);
    combine_widened(ln_p, total, ln_wide, ln_narrow, rel_var)
}

/// [`ErrorModel::widen_scored`] for a given gamma variance `phi` of the
/// site-varying part of the error rate; used by the indel model.
pub(crate) fn widen_scored_tail(
    p: f64,
    ln_p: f64,
    count: usize,
    total: f64,
    scaled: f64,
    phi: f64,
) -> (f64, f64) {
    if phi <= 0.0 {
        return (p, ln_p);
    }
    let Some((ln_wide, ln_narrow, phi_eff)) = dispersion_tails(count, total, scaled, phi) else {
        return (p, ln_p);
    };
    combine_widened(ln_p, total, ln_wide, ln_narrow, phi_eff)
}

/// The widened tail `(p, ln p)` from the exact log tail `ln_p` of the count, the log tails of the count with
/// site variation (`ln_wide`) and of a Poisson count with the same mean (`ln_narrow`), and the
/// relative variance `rel_var` of the site multiplier.
fn combine_widened(
    ln_p: f64,
    total: f64,
    ln_wide: f64,
    ln_narrow: f64,
    rel_var: f64,
) -> (f64, f64) {
    if !ln_p.is_finite() {
        return if ln_p.is_sign_negative() {
            (P_FLOOR, ln_p)
        } else {
            (1.0, 0.0)
        };
    }
    // Scale negative Poisson-binomial vs Poisson shot-noise differences by the shot-noise
    // share of the variance, 1 / (1 + rel_var * total), so high-error-rate bases (where
    // Var(PB) << Var(Poisson) makes ln_p << ln_narrow) do not erase the site variation, while
    // keeping rel_var -> 0 exact and preserving positive Chernoff upper-bound margins.
    let shot_share = 1.0 / (1.0 + rel_var * total);
    let diff = ln_p - ln_narrow;
    let ln_scored = (ln_wide + if diff >= 0.0 { diff } else { shot_share * diff })
        .min(0.0)
        .max(ln_p);
    (ln_scored.exp().clamp(P_FLOOR, 1.0), ln_scored)
}

// ---------------------------------------------------------- special functions

/// Natural log of the gamma function (Lanczos, g = 7).
fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// `ln P(X >= k)` for a negative binomial with mean `mu` and variance
/// `mu + phi mu^2` (`phi == 0` is Poisson). Above the mean the pmf is summed
/// upward from `k`; at or below it, one minus the pmf summed downward from
/// `k - 1`, since summing upward from far below the mode overflows (a count
/// censored at 10 with a mean of 1,600 gave +inf and collapsed the dispersion
/// fit to its lower bound).
pub(crate) fn ln_count_tail(k: usize, mu: f64, phi: f64) -> f64 {
    let r = 1.0 / phi;
    let q = mu / (r + mu);
    let ln_pmf = |x: f64| {
        if phi > 0.0 {
            ln_gamma(x + r) - ln_gamma(r) - ln_gamma(x + 1.0) + r * (r / (r + mu)).ln() + x * q.ln()
        } else {
            x * mu.ln() - mu - ln_gamma(x + 1.0)
        }
    };
    // pmf(x + 1) / pmf(x)
    let ratio = |x: f64| {
        if phi > 0.0 {
            (x + r) / (x + 1.0) * q
        } else {
            mu / (x + 1.0)
        }
    };
    let kf = k as f64;
    if k == 0 {
        return 0.0;
    }
    if kf <= mu {
        let (mut term, mut sum, mut x) = (1.0f64, 1.0f64, kf - 1.0);
        while x >= 1.0 {
            term /= ratio(x - 1.0);
            sum += term;
            x -= 1.0;
            if term < 1e-16 * sum {
                break;
            }
        }
        return (-(ln_pmf(kf - 1.0) + sum.ln()).exp()).ln_1p();
    }
    let (mut term, mut sum, mut x) = (1.0f64, 1.0f64, kf);
    let mut converged = false;
    for _ in 0..200_000 {
        term *= ratio(x);
        sum += term;
        x += 1.0;
        if term < 1e-16 * sum {
            converged = true;
            break;
        }
    }
    if !converged {
        // The terms decay too slowly to sum (a large mean with large variation). Bound what is left
        // by a geometric series at the larger of the present ratio and the limit `q`, so the tail is
        // never understated.
        let up = if phi > 0.0 { ratio(x).max(q) } else { ratio(x) };
        if up < 1.0 {
            sum += term * up / (1.0 - up);
        }
    }
    ln_pmf(kf) + sum.ln()
}

/// `(ln wide, ln narrow, phi_eff)`: the log upper tails at `k` of the count with gamma
/// site variation `phi` on its scaled part, and of a Poisson count with the same
/// mean, together with the effective variance parameter `phi_eff`. `None` when the
/// count is not above its expectation or there is no variation to speak of.
fn dispersion_tails(k: usize, total: f64, scaled: f64, phi: f64) -> Option<(f64, f64, f64)> {
    if k as f64 <= total || total <= 0.0 {
        return None;
    }
    let phi_eff = phi * (scaled / total).powi(2);
    if phi_eff < 1e-9 {
        return None;
    }
    Some((
        ln_count_tail(k, total, phi_eff),
        ln_count_tail(k, total, 0.0),
        phi_eff,
    ))
}

/// Assumed share of site/alternate entries that are unrecognised real variants.
const CONTAMINATION: f64 = 1e-3;

/// Smallest excess share on the grid (one molecule in 100,000); the grid runs in steps of `exp(0.1)`
/// up to the largest share a training site can show, so every training count has a place.
const EXCESS_MIN_FRACTION: f64 = 1e-5;
/// Excesses on this share of molecules or more are set aside as possible variants (see
/// [`SiteMixing`]).
pub(crate) const EXCESS_SPLIT: f64 = 0.005;
/// Range of `log10 phi` searched for the site mixing and its coarse grid step.
const MIXING_LOG_PHI: (f64, f64, f64) = (-4.0, 1.6, 0.4);
/// Most Newton steps of the excess weights at one `phi`; they stop earlier once a step is predicted
/// to gain less than [`MIXING_TOLERANCE`] in log-likelihood.
const MIXING_NEWTON_STEPS: usize = 200;
const MIXING_TOLERANCE: f64 = 1e-9;

/// The largest count of an alternate at a training site of `depth` molecules: higher counts make the
/// site variant-like, and variant-like sites are not used for training.
fn largest_training_count(depth: u32) -> u32 {
    let fraction = (VARIANT_SITE_FRACTION * f64::from(depth)).ceil() as u32;
    (VARIANT_SITE_COUNT as u32 - 1).max(fraction.saturating_sub(1))
}

/// `ln` of the negative binomial (gamma-Poisson) probability of `k` at `mean` and gamma variance
/// `phi` (Poisson when `phi` is 0); `ln_kfact` is `ln k!`. [`estimate_site_mixing`] computes the
/// same with the terms that do not depend on `k` taken out.
#[cfg(test)]
fn ln_nb_pmf(k: f64, ln_kfact: f64, mean: f64, phi: f64) -> f64 {
    if mean <= 0.0 {
        return if k == 0.0 { 0.0 } else { f64::NEG_INFINITY };
    }
    // Gamma variance below 1e-4 of the Poisson variance changes nothing that matters here.
    if phi * mean < 1e-4 {
        return k * mean.ln() - mean - ln_kfact;
    }
    let r = 1.0 / phi;
    ln_gamma(k + r) - ln_gamma(r) - ln_kfact + r * (r / (r + mean)).ln() + k * (mean / (r + mean)).ln()
}

/// Maximum-likelihood [`SiteMixing`] for site/alternate `(count, expected count, depth)`: the
/// gamma variance by a search over `log10 phi`, the excess weights by Newton steps at each. A share
/// [`CONTAMINATION`] of the entries is taken to be real variants whose count is uniform over the
/// counts a training site can have. Empty when the counts are not over-dispersed. The likelihoods
/// are filled on up to `workers` threads.
fn estimate_site_mixing(stats: &[(u32, f64, u32)], workers: usize) -> SiteMixing {
    // (count, ln-expected bin, ln-depth bin) -> (entries, summed uniform variant likelihood)
    let mut grouped: BTreeMap<(u32, i32, i32), (f64, f64)> = BTreeMap::new();
    let mut widest = 0.0f64;
    for &(k, mu, depth) in stats {
        if mu >= 1e-3 && depth > 0 {
            let largest = f64::from(largest_training_count(depth));
            widest = widest.max(largest / f64::from(depth));
            let key = (
                k,
                (mu.ln() * 10.0).round() as i32,
                (f64::from(depth).ln() * 10.0).round() as i32,
            );
            let g = grouped.entry(key).or_insert((0.0, 0.0));
            g.0 += 1.0;
            g.1 += if f64::from(k) <= largest { 1.0 / (largest + 1.0) } else { 0.0 };
        }
    }
    if !grouped.keys().any(|&(k, bin, _)| k >= 2 && f64::from(k) > (f64::from(bin) / 10.0).exp()) {
        return SiteMixing::default();
    }
    let fs: Vec<f64> = std::iter::once(0.0)
        .chain(
            (0..)
                .map(|l| EXCESS_MIN_FRACTION * (0.1 * f64::from(l)).exp())
                .take_while(|&f| f <= widest.min(1.0)),
        )
        .collect();
    let columns = fs.len();
    // Training sites are the ones that do not look variant-like, so each count is conditioned on
    // being at most the largest training count of its depth: one normaliser per (expected count,
    // depth) cell and grid point.
    let mut cells: BTreeMap<(i32, i32), usize> = BTreeMap::new();
    for &(_, mu_bin, depth_bin) in grouped.keys() {
        let next = cells.len();
        cells.entry((mu_bin, depth_bin)).or_insert(next);
    }
    let cell_values: Vec<(f64, f64, usize)> = {
        let mut v = vec![(0.0, 0.0, 0); cells.len()];
        for (&(mu_bin, depth_bin), &i) in &cells {
            let depth = (f64::from(depth_bin) / 10.0).exp();
            let largest = largest_training_count(depth.round().max(1.0) as u32) as usize;
            v[i] = ((f64::from(mu_bin) / 10.0).exp(), depth, largest);
        }
        v
    };
    // (count, ln count!, expected count, depth, cell, entries, contamination likelihood)
    let rows: Vec<(f64, f64, f64, f64, usize, f64, f64)> = grouped
        .iter()
        .map(|(&(k, mu_bin, depth_bin), &(n, h))| {
            let kf = f64::from(k);
            let (mu, depth) = ((f64::from(mu_bin) / 10.0).exp(), (f64::from(depth_bin) / 10.0).exp());
            (kf, ln_gamma(kf + 1.0), mu, depth, cells[&(mu_bin, depth_bin)], n, CONTAMINATION * h / n)
        })
        .collect();
    let row_weights: Vec<(f64, f64)> = rows.iter().map(|r| (r.5, r.6)).collect();
    let mut matrix = vec![0.0; rows.len() * columns];
    // Per cell and grid point: `ln Gamma(r)` and `r` of the count's negative binomial (`r` = 0:
    // Poisson), the constant and the slope in the count of its log pmf, and the normaliser.
    let mut cell_terms = vec![[0.0f64; 5]; cell_values.len() * columns];
    // The gamma variance of a grid point's count (0: Poisson), as in `ln_nb_pmf`.
    let point_phi = |phi: f64, mu: f64, mean: f64| {
        let p = phi * (mu / mean).powi(2);
        if p * mean < 1e-4 { 0.0 } else { p }
    };
    // The maximum-likelihood excess weights `w` at gamma variance `phi`, from `w`; returns the
    // log-likelihood.
    let mut fit = |phi: f64, w: &mut Vec<f64>| -> f64 {
        par_rows(&mut cell_terms, columns, workers, |first, block| {
            for (i, row) in block.chunks_exact_mut(columns).enumerate() {
                let (mu, depth, largest) = cell_values[first + i];
                for (terms, &f) in row.iter_mut().zip(&fs) {
                    let mean = mu + depth * f;
                    let p = point_phi(phi, mu, mean);
                    // A tail below e^-40 leaves exactly 1 in double precision.
                    let norm = if ln_count_tail_bound((largest + 1) as f64, mean, p) < -40.0 {
                        1.0
                    } else {
                        -ln_count_tail(largest + 1, mean, p).exp_m1()
                    };
                    *terms = if p == 0.0 {
                        [0.0, 0.0, -mean, mean.ln(), norm]
                    } else {
                        let r = 1.0 / p;
                        [ln_gamma(r), r, r * (r / (r + mean)).ln(), (mean / (r + mean)).ln(), norm]
                    };
                }
            }
        });
        // The log pmf as `ln_nb_pmf`, with the terms that do not depend on the count computed once
        // per cell.
        par_rows(&mut matrix, columns, workers, |first, block| {
            for (row, &(k, ln_kfact, _, _, cell, _, _)) in block.chunks_exact_mut(columns).zip(&rows[first..]) {
                let terms = &cell_terms[cell * columns..(cell + 1) * columns];
                for (value, &[ln_gamma_r, r, constant, slope, norm]) in row.iter_mut().zip(terms) {
                    let ln_p = if r == 0.0 {
                        k * slope + constant - ln_kfact
                    } else {
                        ln_gamma(k + r) - ln_gamma_r - ln_kfact + constant + k * slope
                    };
                    *value = if norm > 0.0 { ln_p.exp() / norm } else { 0.0 };
                }
            }
        });
        fit_excess_weights(&matrix, columns, &row_weights, w)
    };
    let (lo, hi, step) = MIXING_LOG_PHI;
    let mut w = vec![1.0 / columns as f64; columns];
    let mut best = (f64::NEG_INFINITY, lo, w.clone());
    let mut lp = lo;
    while lp <= hi + 1e-9 {
        let ll = fit(10f64.powf(lp), &mut w);
        if ll > best.0 {
            best = (ll, lp, w.clone());
        }
        lp += step;
    }
    // Golden section between the neighbours of the best grid point, warm-started from its weights.
    let (mut a, mut b) = ((best.1 - step).max(lo), (best.1 + step).min(hi));
    let g = 0.618_033_988_75;
    let start = best.2.clone();
    let mut eval = |lp: f64, best: &mut (f64, f64, Vec<f64>)| -> f64 {
        let mut w = start.clone();
        let ll = fit(10f64.powf(lp), &mut w);
        if ll > best.0 {
            *best = (ll, lp, w);
        }
        ll
    };
    let (mut x, mut y) = (b - g * (b - a), a + g * (b - a));
    let (mut fx, mut fy) = (eval(x, &mut best), eval(y, &mut best));
    for _ in 0..10 {
        if fx < fy {
            (a, x, fx) = (x, y, fy);
            y = a + g * (b - a);
            fy = eval(y, &mut best);
        } else {
            (b, y, fy) = (y, x, fx);
            x = b - g * (b - a);
            fx = eval(x, &mut best);
        }
    }
    let (phi, w) = (10f64.powf(best.1), best.2);
    let kept: f64 = w.iter().filter(|&&v| v > 1e-12).sum();
    SiteMixing {
        phi,
        excess: fs
            .iter()
            .zip(&w)
            .filter(|&(_, &v)| v > 1e-12)
            .map(|(&f, &v)| (f, v / kept))
            .collect(),
        set_aside: 0.0,
    }
}

/// An upper bound (Chernoff) on [`ln_count_tail`]`(k, mean, phi)` when `k` is above the mean; 0
/// otherwise.
fn ln_count_tail_bound(k: f64, mean: f64, phi: f64) -> f64 {
    if k <= mean {
        return 0.0;
    }
    if phi == 0.0 {
        return k - mean - k * (k / mean).ln();
    }
    let r = 1.0 / phi;
    (r + k) * ((k - mean) / (r + mean)).ln_1p() - k * (k / mean).ln()
}

/// Runs `job(first row, rows)` on blocks of whole rows (`width` values each) of `data`, on up to
/// `workers` threads; blocks are handed out in turn, so uneven rows do not leave threads idle.
fn par_rows<T: Send>(data: &mut [T], width: usize, workers: usize, job: impl Fn(usize, &mut [T]) + Sync) {
    const BLOCK: usize = 16;
    if workers <= 1 || data.len() <= BLOCK * width {
        job(0, data);
        return;
    }
    let blocks = std::sync::Mutex::new(data.chunks_mut(BLOCK * width.max(1)).enumerate());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| loop {
                let next = blocks.lock().expect("site mixing worker panicked").next();
                match next {
                    Some((b, block)) => job(b * BLOCK, block),
                    None => break,
                }
            });
        }
    });
}

/// Maximum-likelihood excess weights `w` (updated in place, from `w`) for the likelihoods `matrix`
/// (`columns` per row) of rows with `(entries, contamination likelihood)`; returns the
/// log-likelihood. Each Newton step maximises the quadratic model of the log-likelihood over the
/// weights on the simplex, on the grid points with weight, and a grid point joins them whenever its
/// weight would grow; so the weights reach the maximum whatever they start from.
fn fit_excess_weights(matrix: &[f64], columns: usize, rows: &[(f64, f64)], w: &mut [f64]) -> f64 {
    let q = 1.0 - CONTAMINATION;
    let sum: f64 = w.iter().sum();
    let mut x: Vec<f64> = w.iter().map(|&v| v / sum).collect();
    let mut support: Vec<usize> = (0..columns).filter(|&c| x[c] > 0.0).collect();
    // The log-likelihood at `x`, with each row's likelihood in `l`.
    let loglik_at = |x: &[f64], support: &[usize], l: &mut [f64]| -> f64 {
        let mut loglik = 0.0;
        for ((row, &(n, variant)), li) in matrix.chunks_exact(columns).zip(rows).zip(l.iter_mut()) {
            *li = q * support.iter().map(|&c| row[c] * x[c]).sum::<f64>() + variant;
            if *li > 0.0 {
                loglik += n * li.ln();
            }
        }
        loglik
    };
    let mut l = vec![0.0; rows.len()];
    let mut loglik = loglik_at(&x, &support, &mut l);
    let (mut trial, mut trial_l) = (x.clone(), l.clone());
    let mut g = vec![0.0; columns];
    for _ in 0..MIXING_NEWTON_STEPS {
        g.iter_mut().for_each(|v| *v = 0.0);
        for ((row, &(n, _)), &li) in matrix.chunks_exact(columns).zip(rows).zip(&l) {
            if li > 0.0 {
                let f = q * n / li;
                for (gc, &a) in g.iter_mut().zip(row) {
                    *gc += f * a;
                }
            }
        }
        // Grid points without weight whose weight would grow (gradient above the support's).
        let lambda: f64 = support.iter().map(|&c| x[c] * g[c]).sum();
        let before = support.len();
        support.extend((0..columns).filter(|&c| x[c] == 0.0 && g[c] > lambda * (1.0 + 1e-9)));
        support.sort_unstable();
        support.dedup();
        let added = support.len() > before;
        // Minus the Hessian on the support.
        let m = support.len();
        let mut h = vec![0.0; m * m];
        let mut u = vec![0.0; m];
        for ((row, &(n, _)), &li) in matrix.chunks_exact(columns).zip(rows).zip(&l) {
            if li > 0.0 {
                let f = n * (q / li).powi(2);
                for (uj, &c) in u.iter_mut().zip(&support) {
                    *uj = row[c];
                }
                for j in 0..m {
                    let fj = f * u[j];
                    if fj != 0.0 {
                        for k in j..m {
                            h[j * m + k] += fj * u[k];
                        }
                    }
                }
            }
        }
        for j in 0..m {
            for k in 0..j {
                h[j * m + k] = h[k * m + j];
            }
        }
        let xs: Vec<f64> = support.iter().map(|&c| x[c]).collect();
        let gs: Vec<f64> = support.iter().map(|&c| g[c]).collect();
        let y = simplex_qp(&h, &gs, &xs);
        let d: Vec<f64> = y.iter().zip(&xs).map(|(a, b)| a - b).collect();
        let slope: f64 = gs.iter().zip(&d).map(|(a, b)| a * b).sum();
        let curvature: f64 = (0..m)
            .map(|j| d[j] * (0..m).map(|k| h[j * m + k] * d[k]).sum::<f64>())
            .sum();
        if slope - 0.5 * curvature < MIXING_TOLERANCE && !added {
            break;
        }
        // Backtracking line search towards the model's maximum.
        let mut t = 1.0;
        let mut improved = false;
        while t > 1e-12 {
            trial.copy_from_slice(&x);
            for (j, &c) in support.iter().enumerate() {
                trial[c] = if t == 1.0 { y[j] } else { (xs[j] + t * d[j]).max(0.0) };
            }
            let ll = loglik_at(&trial, &support, &mut trial_l);
            if ll >= loglik + 1e-4 * t * slope {
                improved = ll > loglik;
                if improved {
                    std::mem::swap(&mut x, &mut trial);
                    std::mem::swap(&mut l, &mut trial_l);
                    loglik = ll;
                }
                break;
            }
            t *= 0.5;
        }
        support.retain(|&c| x[c] > 0.0);
        if !improved {
            break;
        }
    }
    w.copy_from_slice(&x);
    loglik
}

/// The `y >= 0` with `sum y = 1` that minimises `(y - x)' h (y - x) / 2 - g' (y - x)`, for `h`
/// positive semi-definite (`m` x `m`, row-major) and `x` on the simplex: a primal active-set
/// method from `y = x`.
fn simplex_qp(h: &[f64], g: &[f64], x: &[f64]) -> Vec<f64> {
    let m = x.len();
    let mut y = x.to_vec();
    let mut fixed: Vec<bool> = y.iter().map(|&v| v <= 0.0).collect();
    // A ridge keeps nearly collinear grid points solvable.
    let ridge = 1e-12 * (0..m).map(|j| h[j * m + j]).fold(0.0, f64::max) + 1e-300;
    for _ in 0..(10 * m + 10) {
        let grad: Vec<f64> = (0..m)
            .map(|j| (0..m).map(|k| h[j * m + k] * (y[k] - x[k])).sum::<f64>() - g[j])
            .collect();
        let free: Vec<usize> = (0..m).filter(|&j| !fixed[j]).collect();
        let f = free.len();
        // The step p on the free weights: minimise p' h p / 2 + grad' p subject to sum p = 0.
        let mut a = vec![0.0; f * f];
        for (r, &j) in free.iter().enumerate() {
            for (c, &k) in free.iter().enumerate() {
                a[r * f + c] = h[j * m + k];
            }
            a[r * f + r] += ridge;
        }
        let gf: Vec<f64> = free.iter().map(|&j| grad[j]).collect();
        let (hg, h1) = if cholesky(&mut a, f) {
            (cholesky_solve(&a, f, &gf), cholesky_solve(&a, f, &vec![1.0; f]))
        } else {
            (gf.clone(), vec![1.0; f])
        };
        let nu = -hg.iter().sum::<f64>() / h1.iter().sum::<f64>();
        let p: Vec<f64> = hg.iter().zip(&h1).map(|(a, b)| -(a + nu * b)).collect();
        if p.iter().all(|v| v.abs() <= 1e-14) {
            // Free the fixed weight whose multiplier is most negative, if any; else done.
            let release = (0..m)
                .filter(|&j| fixed[j])
                .map(|j| (j, grad[j] + nu))
                .filter(|&(_, mu)| mu < -1e-12 * nu.abs())
                .min_by(|a, b| a.1.total_cmp(&b.1));
            match release {
                Some((j, _)) => fixed[j] = false,
                None => break,
            }
            continue;
        }
        let mut step = 1.0;
        let mut blocking = None;
        for (r, &j) in free.iter().enumerate() {
            if p[r] < 0.0 && -y[j] / p[r] < step {
                step = -y[j] / p[r];
                blocking = Some(j);
            }
        }
        for (r, &j) in free.iter().enumerate() {
            y[j] = (y[j] + step * p[r]).max(0.0);
        }
        if let Some(j) = blocking {
            y[j] = 0.0;
            fixed[j] = true;
        }
    }
    let sum: f64 = y.iter().sum();
    y.iter_mut().for_each(|v| *v /= sum);
    y
}

/// In-place Cholesky factor (lower triangle) of the `n` x `n` row-major `a`; false if it is not
/// positive definite.
fn cholesky(a: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let mut d = a[j * n + j];
        for k in 0..j {
            d -= a[j * n + k] * a[j * n + k];
        }
        if d <= 0.0 {
            return false;
        }
        let d = d.sqrt();
        a[j * n + j] = d;
        for i in j + 1..n {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / d;
        }
    }
    true
}

/// Solves `L L' z = b` for `L` from [`cholesky`].
fn cholesky_solve(a: &[f64], n: usize, b: &[f64]) -> Vec<f64> {
    let mut z = b.to_vec();
    for i in 0..n {
        for k in 0..i {
            z[i] -= a[i * n + k] * z[k];
        }
        z[i] /= a[i * n + i];
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            z[i] -= a[k * n + i] * z[k];
        }
        z[i] /= a[i * n + i];
    }
    z
}

/// The argmax of `f` over `10^(lo + i step)`, `i < n`, refined by golden section between the
/// neighbours of the best grid point; zero when the best is the first grid point.
fn maximise_on_log_grid(f: &dyn Fn(f64) -> f64, lo: f64, step: f64, n: usize) -> f64 {
    let grid: Vec<f64> = (0..n).map(|i| 10f64.powf(lo + i as f64 * step)).collect();
    let values: Vec<f64> = grid.iter().map(|&x| f(x)).collect();
    let best = (0..grid.len())
        .max_by(|&a, &b| values[a].total_cmp(&values[b]))
        .unwrap_or(0);
    if best == 0 {
        return 0.0;
    }
    let (mut a_lo, mut a_hi) = (grid[best - 1].ln(), grid[(best + 1).min(grid.len() - 1)].ln());
    let g = 0.618_033_988_75;
    for _ in 0..24 {
        let a = a_hi - g * (a_hi - a_lo);
        let b = a_lo + g * (a_hi - a_lo);
        if f(a.exp()) < f(b.exp()) {
            a_lo = a;
        } else {
            a_hi = b;
        }
    }
    ((a_lo + a_hi) / 2.0).exp()
}

/// Groups `(count, expected count, multiplicity)` by (censored count, `ln mu` to 0.1), so a
/// likelihood over them is cheap: `(count, mu of the bin, multiplicity)`.
fn group_counts<F: Fn(f64) -> u32>(
    stats: impl Iterator<Item = (u32, f64, u64)>,
    censoring: &Censoring<F>,
) -> Vec<(u32, f64, f64)> {
    let mut grouped: BTreeMap<(u32, i32), u64> = BTreeMap::new();
    for (k, mu, n) in stats {
        if mu >= 1e-3 {
            let bin = (mu.ln() * 10.0).round() as i32;
            let cap = (censoring.cap)((bin as f64 / 10.0).exp());
            *grouped.entry((k.min(cap), bin)).or_insert(0) += n;
        }
    }
    grouped
        .into_iter()
        .map(|((k, bin), n)| (k, (bin as f64 / 10.0).exp(), n as f64))
        .collect()
}

/// Robustness policy of the dispersion fit: counts at or above `cap(mu)` are
/// treated as "at least this many", and each such entry has probability at
/// least `contamination` (unrecognised real variants).
pub(crate) struct Censoring<F: Fn(f64) -> u32> {
    pub cap: F,
    pub contamination: f64,
}

/// Maximum-likelihood gamma variance for `(count, expected count, multiplicity)` triples under
/// negative-binomial counts with mean `mu`, with an explicit [`Censoring`] policy (the indel model's
/// site variation). Zero when the counts are not over-dispersed.
pub(crate) fn estimate_dispersion_censored<F: Fn(f64) -> u32>(
    stats: impl Iterator<Item = (u32, f64, u64)>,
    censoring: &Censoring<F>,
) -> f64 {
    let groups = group_counts(stats, censoring);
    if !groups
        .iter()
        .any(|&(k, mu, _)| k >= 2 && f64::from(k) > mu)
    {
        return 0.0;
    }
    let loglik = |phi: f64| -> f64 {
        let r = 1.0 / phi;
        let lg_r = ln_gamma(r);
        groups
            .iter()
            .map(|&(k, mu, n)| {
                let lp = if k >= (censoring.cap)(mu) {
                    // Some of these are real variants the exclusion rule missed:
                    // an outlier costs at most ln(contamination).
                    (ln_count_tail(k as usize, mu, phi).exp() + censoring.contamination).ln()
                } else {
                    let kf = k as f64;
                    let mut v = r * (r / (r + mu)).ln();
                    if k > 0 {
                        v += ln_gamma(kf + r) - lg_r + kf * (mu / (r + mu)).ln();
                    }
                    v
                };
                n * lp
            })
            .sum()
    };
    maximise_on_log_grid(&loglik, -3.0, 0.175, 25)
}

// ----------------------------------------------------------------- training

/// (count, expected count, depth) per site/alternate of one chunk, with the chunk index.
type Chunked = (usize, Vec<(u32, f64, u32)>);

/// Run `job(0..n)` on up to `workers` threads and return the results in order.
fn parallel<T: Send>(n: usize, workers: usize, job: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let mut out: Vec<(usize, T)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers.clamp(1, n.max(1)))
            .map(|_| {
                scope.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        mine.push((i, job(i)));
                    }
                    mine
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("SNV context worker panicked"))
            .collect()
    });
    out.sort_by_key(|(i, _)| *i);
    out.into_iter().map(|(_, v)| v).collect()
}

fn subtract_tab(total: &CrossTab, part: &CrossTab) -> CrossTab {
    CrossTab {
        n: total.n.iter().zip(&part.n).map(|(a, b)| a - b).collect(),
        e: total.e.iter().zip(&part.e).map(|(a, b)| a - b).collect(),
    }
}

pub(crate) fn train(
    bam_path: &Path,
    chunks: &[Chunk<'_>],
    targets: Option<&Intervals>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
) -> Result<(ErrorModel, SnvCalibrationSummary, ContextSummary)> {
    let target_folds = TargetFolds::from_chunks(chunks, targets);
    let total_bp: u64 = target_folds
        .as_ref()
        .map_or_else(|| chunks.iter().map(|c| c.end - c.start).sum(), |tf| tf.total_bp);
    let block_bp = block_size(total_bp);
    let (folds, consensus) = count_chunks(
        bam_path,
        chunks,
        targets,
        target_folds.as_ref(),
        primers,
        cfg,
        depth_cap,
        block_bp,
    )?;
    let mut total = FoldCounts::new();
    for f in &folds {
        total.merge(f);
    }
    let (_, calibration) = estimate(&total.plain);
    let rows = build_rows(&total.tab);
    let train_tabs: Vec<CrossTab> = folds
        .iter()
        .map(|held| subtract_tab(&total.tab, &held.tab))
        .collect();
    let mismatches: u64 = total.tab.e.iter().sum();
    let mut only_baseline = [false; FACTORS];
    only_baseline[0] = true;

    // Which factors predict held-out blocks better than the baseline alone?
    let gains = parallel(FOLDS, cfg.threads, |k| {
        let base = heldout_loglik(
            &rows,
            &folds[k].tab,
            &fit(&rows, &train_tabs[k], only_baseline),
        );
        let mut gain = [0.0; FACTORS];
        for (f, g) in gain.iter_mut().enumerate().skip(1) {
            let mut active = only_baseline;
            active[f] = true;
            *g = heldout_loglik(&rows, &folds[k].tab, &fit(&rows, &train_tabs[k], active)) - base;
        }
        gain
    });
    let factor_gain: [f64; FACTORS] = std::array::from_fn(|f| gains.iter().map(|g| g[f]).sum());
    let mut active = [true; FACTORS];
    for f in 1..FACTORS {
        active[f] = factor_gain[f] > MIN_FACTOR_GAIN * mismatches as f64;
    }
    let (fitted, joint_gain): (Vec<(Multipliers, SnvErrorModel)>, Vec<f64>) =
        parallel(FOLDS, cfg.threads, |k| {
            let multipliers = fit(&rows, &train_tabs[k], active);
            let gain = heldout_loglik(&rows, &folds[k].tab, &multipliers)
                - heldout_loglik(
                    &rows,
                    &folds[k].tab,
                    &fit(&rows, &train_tabs[k], only_baseline),
                );
            let (calibrated, _) = estimate(&subtract_plain(&total.plain, &folds[k].plain));
            ((multipliers, calibrated), gain)
        })
        .into_iter()
        .unzip();
    let mut factors = Vec::new();
    for f in 1..FACTORS {
        let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
        if active[f] {
            for (m, _) in &fitted {
                for &v in &m.m[f] {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
        }
        factors.push(FactorSummary {
            name: FACTOR_NAMES[f],
            heldout_loglik_gain: factor_gain[f],
            used: active[f],
            multiplier_min: if active[f] { lo } else { 1.0 },
            multiplier_max: if active[f] { hi } else { 1.0 },
        });
    }
    let models: Vec<FoldModel> = fitted
        .into_iter()
        .map(|(m, calibrated)| FoldModel {
            calibrated,
            multiplier: std::array::from_fn(|f| m.m[f + 1].iter().map(|&v| v as f32).collect()),
        })
        .collect();
    let mut model = ContextModel {
        folds: models,
        site_mixing: SiteMixing::default(),
        contextual: active[1..].iter().any(|&a| a),
        block_bp,
        consensus,
        target_folds,
    };

    // Second pass: per-site counts against cross-fitted expectations give the
    // site-to-site variation of the error rate.
    let stats = site_statistics(bam_path, chunks, targets, primers, cfg, depth_cap, &model)?;
    let pairs = stats;
    model.site_mixing = estimate_site_mixing(&pairs, cfg.threads).set_aside_from(EXCESS_SPLIT);
    let summary = ContextSummary {
        folds: FOLDS as u32,
        block_bp: model.block_bp,
        training_sites: total.plain.sites,
        heldout_mismatches: mismatches,
        heldout_loglik_gain: joint_gain.iter().sum(),
        context_used: model.contextual,
        factors,
        site_mixing: model.site_mixing.clone(),
        dispersion_sites: pairs.len() as u64,
    };
    Ok((ErrorModel(model), calibration, summary))
}

/// (count, expected count, depth) for every alternate at every training site, using
/// the model of the fold each site belongs to.
fn site_statistics(
    bam_path: &Path,
    chunks: &[Chunk<'_>],
    targets: Option<&Intervals>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
    model: &ContextModel,
) -> Result<Vec<(u32, f64, u32)>> {
    let next = AtomicUsize::new(0);
    let workers = cfg.threads.min(chunks.len()).max(1);
    let thin_bp: u64 = model
        .target_folds
        .as_ref()
        .map_or_else(|| chunks.iter().map(|c| c.end - c.start).sum(), |tf| tf.total_bp);
    let thin = thin_bp >= 8 * BLOCK;
    let mut out = std::thread::scope(|scope| -> Result<Vec<Chunked>> {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                let next = &next;
                scope.spawn(move || -> Result<Vec<Chunked>> {
                    let mut reader = bam::IndexedReader::from_path(bam_path)
                        .context("opening BAM for the SNV context model")?;
                    bam_io::set_extra_threads(&mut reader, workers);
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(chunk) = chunks.get(i) else { break };
                        let mut stats = Vec::new();
                        scan_chunk(
                            &mut reader,
                            chunk,
                            targets,
                            primers,
                            cfg,
                            depth_cap,
                            &mut |pos, r, observed, variant_like| {
                                // On larger genomes alternate blocks suffice.
                                let block_idx = model
                                    .target_folds
                                    .as_ref()
                                    .and_then(|tf| tf.target_pos(chunk.tid, pos))
                                    .unwrap_or(pos)
                                    / model.block_bp;
                                if variant_like || (thin && block_idx % 2 == 1) {
                                    return;
                                }
                                let site = model.site(chunk.seq, chunk.tid, pos);
                                let mut k = [0u32; 4];
                                let mut mu = [0f64; 4];
                                for o in observed {
                                    k[o.base as usize] += 1;
                                    for a in (0..4).filter(|&a| a != r) {
                                        mu[a] += model.base_rate(&site, o, a);
                                    }
                                }
                                for a in (0..4).filter(|&a| a != r) {
                                    if k[a] > 0 || mu[a] >= 1e-3 {
                                        stats.push((k[a], mu[a], observed.len() as u32));
                                    }
                                }
                            },
                        )?;
                        mine.push((i, stats));
                    }
                    Ok(mine)
                })
            })
            .collect();
        let mut all = Vec::new();
        for handle in handles {
            all.extend(handle.join().expect("SNV context worker panicked")?);
        }
        Ok(all)
    })?;
    // Deterministic order regardless of thread scheduling.
    out.sort_by_key(|(i, _)| *i);
    Ok(out.into_iter().flat_map(|(_, s)| s).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn group_ids_are_in_range_and_strand_symmetric() {
        for cell in (0..CELLS).step_by(7) {
            let (qb, ctx, cb, rev, second) = decode(cell);
            assert_eq!(cell_index(qb, ctx, cb, rev, second), cell);
            let rr = (ctx >> 2) & 3;
            let r = if rev { 3 - rr } else { rr };
            for a in (0..4).filter(|&a| a != r) {
                let g = group_ids(qb, ctx, cb, rev, second, a);
                for f in 0..FACTORS {
                    assert!(g[f] < GROUPS[f], "factor {f} group {} cell {cell}", g[f]);
                }
            }
        }
    }

    #[test]
    fn reverse_reads_see_the_complemented_following_bases() {
        // Reference ...A C G T A... around the G at index 2.
        let seq = b"ACGTA";
        let site = SiteContext::new(seq, 0, 2, BLOCK);
        // Forward: p2 = A, p1 = C, r = G, n1 = T.
        assert_eq!(site.forward as usize, 16 + 2 * 4 + 3);
        // Reverse read shows revcomp: ...T A C G T... so before C(=comp G) come
        // comp(A)=T, comp(T)=A... p2 = comp(A at +2) = T, p1 = comp(T) = A,
        // r = comp(G) = C, n1 = comp(C at -1) = G.
        assert_eq!(site.reverse as usize, 3 * 64 + 4 + 2);
    }

    #[test]
    fn ln_gamma_matches_factorials() {
        for (n, f) in [(1.0, 1.0), (2.0, 1.0), (5.0, 24.0), (11.0, 3628800.0)] {
            assert!((ln_gamma(n) - f64::ln(f)).abs() < 1e-12, "{n}");
        }
        assert!((ln_gamma(0.5) - 0.5 * std::f64::consts::PI.ln()).abs() < 1e-12);
    }

    #[test]
    fn negative_binomial_tail_matches_direct_sums() {
        // Poisson, mean 3: P(X >= 5) = 1 - sum_{j<5} e^-3 3^j / j!
        let direct = 1.0
            - (0..5)
                .map(|j| (-3f64).exp() * 3f64.powi(j) / (1..=j).product::<i32>() as f64)
                .sum::<f64>();
        assert!((ln_count_tail(5, 3.0, 0.0).exp() - direct).abs() < 1e-12);
        // Negative binomial with phi = 1 is geometric on {0, 1, ...} with mean
        // 3: P(X >= k) = (3/4)^k.
        assert!((ln_count_tail(5, 3.0, 1.0).exp() - 0.75f64.powi(5)).abs() < 1e-12);
    }

    #[test]
    fn dispersion_widens_only_upper_tails_and_stays_finite_for_huge_counts() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            site_mixing: two_point(),
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        // A count at or below its expectation is untouched.
        assert_eq!(model.widen(0.4, 2, 5.0, 5.0, 1000), 0.4);
        let narrow = ln_count_tail(12, 3.0, 0.0).exp();
        let wide = model.widen(narrow, 12, 3.0, 3.0, 1000);
        assert!(wide > 5.0 * narrow && wide < 1.0, "{wide}");
        // The part that is not scaled by the site (mapping error) is not widened.
        assert!(model.widen(narrow, 12, 3.0, 0.3, 1000) < wide);
        // A 200-read allele stays a call: the tail is tiny, not one.
        let (huge, _) = model.widen_scored(P_FLOOR, ln_count_tail(200, 0.5, 0.0), 200, 0.5, 0.5, 1000);
        assert!(huge < 1e-20, "{huge}");
        let tail = ln_count_tail(14, 0.5, 0.0).exp();
        let moderate = model.widen(tail, 14, 0.5, 0.5, 1000);
        assert!(
            moderate > 1e3 * tail && moderate < 1e-3,
            "{moderate} vs {tail}"
        );
        // Without dispersion nothing changes.
        let plain = ErrorModel(ContextModel {
            folds: Vec::new(),
            site_mixing: SiteMixing::default(),
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        assert_eq!(plain.widen(narrow, 12, 3.0, 3.0, 1000), narrow);
    }

    #[test]
    fn scored_tail_matches_the_decision_tail_and_goes_below_the_floor() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            site_mixing: two_point(),
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        // Above the floor the log score is the log of the decision tail.
        let narrow = ln_count_tail(12, 3.0, 0.0).exp();
        let (p, ln_p) = model.widen_scored(narrow, narrow.ln(), 12, 3.0, 3.0, 1000);
        assert_eq!(p, model.widen(narrow, 12, 3.0, 3.0, 1000));
        assert!((ln_p - p.ln()).abs() < 1e-9, "{ln_p} vs {}", p.ln());
        // Below the floor the decision tail is clamped; the score is not, and
        // is never less significant than the clamped decision tail, and widening
        // only moves it up from the exact log tail.
        let ln_deep = -2000.0;
        let (p, ln_p) = model.widen_scored(P_FLOOR, ln_deep, 200, 0.5, 0.5, 1000);
        assert!(p >= P_FLOOR);
        assert!(
            ln_p >= ln_deep && ln_p <= p.ln() && ln_p.is_finite(),
            "{ln_p}"
        );
    }

    /// The indel model's gamma fit, with counts above 3 + 8x the expectation censored.
    fn estimate_dispersion(stats: &[(u32, f64)]) -> f64 {
        estimate_dispersion_censored(
            stats.iter().map(|&(k, mu)| (k, mu, 1)),
            &Censoring {
                cap: |mu| (3.0 + (8.0 * mu).ceil()) as u32,
                contamination: CONTAMINATION,
            },
        )
    }

    /// A site multiplier of mean 1 and variance 0.64, no excess.
    fn two_point() -> SiteMixing {
        SiteMixing {
            phi: 0.64,
            excess: vec![(0.0, 1.0)],
            set_aside: 0.0,
        }
    }

    #[test]
    fn site_mixing_tail_is_the_mixture_of_negative_binomial_tails() {
        // Gamma variance 0.5 of the scaled part (2 of the 3 expected), and an excess on 1% of the
        // molecules at 0.1% of sites, which adds depth * 0.01 to the expected count.
        let m = SiteMixing {
            phi: 0.5,
            excess: vec![(0.0, 0.999), (0.01, 0.001)],
            set_aside: 0.0,
        };
        let direct = 0.999 * ln_count_tail(15, 3.0, 0.5 * (2.0f64 / 3.0).powi(2)).exp()
            + 0.001 * ln_count_tail(15, 13.0, 0.5 * (2.0f64 / 13.0).powi(2)).exp();
        assert!((m.ln_tail(15, 1.0, 2.0, 1000.0) - direct.ln()).abs() < 1e-12);
        assert_eq!(m.ln_tail(0, 1.0, 2.0, 1000.0), 0.0);
        // Variance of the expected count: 4 * 0.5 from the rate, 1000^2 Var(F) from the excess.
        assert!((m.variance(2.0, 1000.0) - (2.0 + 1e6 * (1e-7 - 1e-10))).abs() < 1e-9);
        // Setting aside excesses on 0.5% or more leaves the gamma alone, and records the share.
        let null = m.set_aside_from(0.005);
        assert_eq!(null.excess, vec![(0.0, 1.0)]);
        assert_eq!(null.set_aside, 0.001);
    }

    #[test]
    fn site_mixing_is_recovered_from_gamma_poisson_counts() {
        // Expected counts of a gamma-Poisson (mu = 2, phi = 0.8) at depth 10,000.
        let (mu, phi, n) = (2.0f64, 0.8f64, 100_000.0);
        let truth = SiteMixing {
            phi,
            excess: vec![(0.0, 1.0)],
            set_aside: 0.0,
        };
        let mut stats = Vec::new();
        for k in 0..80u32 {
            let f = ln_nb_pmf(f64::from(k), ln_gamma(f64::from(k) + 1.0), mu, phi).exp();
            stats.extend(std::iter::repeat_n((k, mu, 10_000), (f * n).round() as usize));
        }
        let fitted = estimate_site_mixing(&stats, 2).set_aside_from(EXCESS_SPLIT);
        assert!((fitted.phi / phi - 1.0).abs() < 0.1, "{}", fitted.phi);
        for k in [3, 8, 15] {
            let (a, b) = (fitted.ln_tail(k, 0.0, mu, 10_000.0), truth.ln_tail(k, 0.0, mu, 10_000.0));
            assert!((a - b).abs() < 0.05 * b.abs().max(1.0), "tail at {k}: {a} vs {b}");
        }
        // A few 1- and 2-read counts at 40x with almost no expected error (real variants too rare
        // to look variant-like) are excesses on 2.5-5% of the molecules: set aside, so the error
        // tail stays near Poisson.
        let mut shallow: Vec<(u32, f64, u32)> = vec![(0, 0.002, 40); 100_000];
        shallow.extend([(1, 0.002, 40); 200]);
        shallow.extend([(2, 0.002, 40); 20]);
        let null = estimate_site_mixing(&shallow, 1).set_aside_from(EXCESS_SPLIT);
        let tail = null.ln_tail(2, 0.0, 0.002, 40.0);
        assert!(tail < ln_count_tail(2, 0.002, 0.0) + 2.0, "{tail}");
        // Counts that never exceed their expectation give no variation.
        assert!(estimate_site_mixing(&[(0, 0.2, 100); 500], 1).is_empty());
    }

    #[test]
    fn dispersion_is_recovered_from_negative_binomial_counts() {
        // Deterministic gamma-Poisson quantile sample: mu = 0.5, phi = 0.8.
        let (mu, phi): (f64, f64) = (0.5, 0.8);
        let r = 1.0 / phi;
        let q = mu / (r + mu);
        let mut stats = Vec::new();
        let mut pmf = (r * (r / (r + mu)).ln()).exp();
        let n = 200_000.0;
        for k in 0..60u32 {
            let count = (pmf * n).round() as usize;
            stats.extend(std::iter::repeat_n((k, mu), count));
            pmf *= (k as f64 + r) / (k as f64 + 1.0) * q;
        }
        let est = estimate_dispersion(&stats);
        assert!((est - phi).abs() < 0.05, "{est}");
        // Poisson counts give no dispersion.
        let mut pmf = (-mu).exp();
        let mut poisson = Vec::new();
        for k in 0..20u32 {
            poisson.extend(std::iter::repeat_n((k, mu), (pmf * n).round() as usize));
            pmf *= mu / (k as f64 + 1.0);
        }
        assert!(estimate_dispersion(&poisson) < 0.02);
        // A few unrecognised variants (30 of 200,000 entries) do not create it.
        poisson.extend(std::iter::repeat_n((40, mu), 30));
        assert!(estimate_dispersion(&poisson) < 0.05);
        // Zero-error or under-dispersed counts return 0 dispersion instead of blowing up phi.
        assert_eq!(estimate_dispersion(&[(0, 0.2); 500]), 0.0);
        assert_eq!(estimate_dispersion(&[(0, 2.0); 500]), 0.0);
        let overdispersed: Vec<(u32, f64)> = (0..500)
            .map(|i| if i % 20 == 0 { (5, 0.2) } else { (0, 0.2) })
            .collect();
        assert!(estimate_dispersion(&overdispersed) > 0.1);
    }

    #[test]
    fn fitting_recovers_strand_effects_at_the_same_reference_and_alternate() {
        // Reference C read as G. Reverse reads err five times as often as
        // forward reads, with the same quality bin and the same baseline cell.
        let (reference, alt) = (1usize, 2usize);
        let mut tab = CrossTab::new();
        let mut group = [[0usize; FACTORS]; 2];
        for (i, rev) in [false, true].into_iter().enumerate() {
            let oriented = if rev { 3 - reference } else { reference };
            let ctx = oriented * 4; // no neighbours
            let cell = cell_index(5, ctx, 3, rev, rev);
            tab.n[cell] = 2_000_000;
            tab.e[cell * 4 + alt] = if rev { 1_000 } else { 200 };
            group[i] = group_ids(5, ctx, 3, rev, rev, alt);
        }
        let rows = build_rows(&tab);
        let fitted = fit(&rows, &tab, [true; FACTORS]);
        let multiplier =
            |i: usize| -> f64 { (1..FACTORS).map(|f| fitted.m[f][group[i][f]]).product() };
        let ratio = multiplier(1) / multiplier(0);
        assert!((3.0..8.0).contains(&ratio), "{ratio}");
        // With no data the multipliers stay at one.
        let empty = fit(
            &build_rows(&CrossTab::new()),
            &CrossTab::new(),
            [true; FACTORS],
        );
        assert!(empty.m.iter().flatten().all(|&v| (v - 1.0).abs() < 1e-12));
    }

    #[test]
    fn parallel_results_keep_job_order() {
        let out = parallel(7, 3, |i| i * i);
        assert_eq!(out, vec![0, 1, 4, 9, 16, 25, 36]);
    }

    #[test]
    fn dispersion_is_recovered_at_high_mean() {
        // Deterministic gamma-Poisson quantile sample at ultra-deep mean: mu = 25.0, phi = 0.35.
        let (mu, phi): (f64, f64) = (25.0, 0.35);
        let r = 1.0 / phi;
        let q = mu / (r + mu);
        let mut stats = Vec::new();
        let mut pmf = (r * (r / (r + mu)).ln()).exp();
        let n = 200_000.0;
        for k in 0..200u32 {
            let count = (pmf * n).round() as usize;
            stats.extend(std::iter::repeat_n((k, mu), count));
            pmf *= (k as f64 + r) / (k as f64 + 1.0) * q;
        }
        let est = estimate_dispersion(&stats);
        assert!((est - phi).abs() < 0.05, "{est}");
    }

    #[test]
    fn widen_scored_tail_is_monotone_across_p_floor() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            site_mixing: two_point(),
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        let ln_ps: [f64; 8] = [-65.0, -68.0, -69.0, -69.07, -69.08, -70.0, -75.0, -90.0];
        let mut prev_p = 1.0;
        let mut prev_ln = 0.0;
        for ln_p in ln_ps {
            let p_in = ln_p.exp().clamp(P_FLOOR, 1.0);
            let (p_out, ln_out) = model.widen_scored(p_in, ln_p, 30, 1.0, 0.5, 1000);
            assert!(p_out <= prev_p, "p jumped up: {p_out} > {prev_p} at ln_p={ln_p}");
            assert!(
                ln_out <= prev_ln,
                "ln jumped up: {ln_out} > {prev_ln} at ln_p={ln_p}"
            );
            if p_out > P_FLOOR {
                assert!((ln_out - p_out.ln()).abs() < 1e-12);
            }
            prev_p = p_out;
            prev_ln = ln_out;
        }
    }

    #[test]
    fn block_size_scales_for_short_amplicons_and_keeps_1kb_for_genomes() {
        assert_eq!(block_size(0), 50);
        assert_eq!(block_size(100), 50);
        assert_eq!(block_size(1_000), 200);
        assert_eq!(block_size(5_000), 1_000);
        assert_eq!(block_size(30_000), 1_000);
        let b = block_size(1_000);
        let folds: std::collections::HashSet<usize> =
            (0..1_000).map(|pos| fold_of(0, pos, b)).collect();
        assert_eq!(folds.len(), FOLDS);
    }

    #[test]
    fn widen_scored_tail_preserves_dispersion_at_high_error_rates() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            site_mixing: two_point(),
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        let (count, total, scaled) = (2134usize, 1000.0, 1000.0);
        let ln_wide = two_point().ln_tail(count, 0.0, total, 1000.0);
        let ln_narrow = ln_count_tail(count, total, 0.0);
        assert!(ln_narrow < -200.0);
        // Sub-Poisson shot noise (Var(PB) < Var(Poisson)) gives ln_p < ln_narrow.
        let ln_p_sub = ln_narrow - 200.0;
        let (p_out, ln_out) = model.widen_scored(P_FLOOR, ln_p_sub, count, total, scaled, 1000);
        assert!(p_out > 0.01, "collapsed to p_out={p_out}");
        assert!(
            (ln_out - ln_wide).abs() < 1.0,
            "ln_out={ln_out} drifted from ln_wide={ln_wide}"
        );

        // At tiny phi, shot_share -> 1 so ln_out tracks ln_p closely.
        let (k_small, tot_small) = (15usize, 1.0);
        let ln_p_small = ln_count_tail(k_small, tot_small, 0.0) - 0.5;
        let p_in_small = ln_p_small.exp().clamp(P_FLOOR, 1.0);
        let (_, ln_tiny) = widen_scored_tail(p_in_small, ln_p_small, k_small, tot_small, tot_small, 1e-6);
        assert!((ln_tiny - ln_p_small).abs() < 1e-3, "ln_tiny={ln_tiny} vs {ln_p_small}");
        let (p_zero, ln_zero) = widen_scored_tail(p_in_small, ln_p_small, k_small, tot_small, tot_small, 1e-10);
        assert_eq!((p_zero, ln_zero), (p_in_small, ln_p_small));

        // Positive Chernoff conservatism (ln_p > ln_narrow) keeps ln_out >= ln_wide.
        let ln_p_cons = ln_narrow + 0.5;
        let p_in_cons = ln_p_cons.exp().clamp(P_FLOOR, 1.0);
        let (_, ln_cons) = model.widen_scored(p_in_cons, ln_p_cons, count, total, scaled, 1000);
        assert!(ln_cons >= ln_wide && ln_cons < 0.0, "ln_cons={ln_cons} vs ln_wide={ln_wide}");
    }
}
