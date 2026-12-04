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
//! * over-dispersion: site-to-site variation of the error rate is modelled as a
//!   gamma multiplier with variance `phi`, estimated from the sites themselves,
//!   and the allele test is widened by the matching negative-binomial tail.
//!
//! Calibrated base rates and context coefficients are cross-fitted over five
//! folds of contiguous reference blocks. Context factors are selected from
//! their combined held-out gains. Dispersion is one pooled fit to residuals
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
        let primer = primers.interval(chunk.id, pos);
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
            if primer.is_some_and(|p| bam_io::from_primer_span((rec.pos().max(0) as u64, aln.end_pos), p))
                || aln.junction_masked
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
    for cell in 0..CELLS {
        if total.n[cell] == 0 {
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
    /// Gamma variance of the site-level error multiplier.
    dispersion: f64,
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
    /// Variance of the site-level multiplier of the error rate (0 = none).
    pub dispersion: f64,
    pub dispersion_sites: u64,
    pub dispersion_censor_multiplier: f64,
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
    /// Gamma variance of the site-varying part of the error rate.
    pub(crate) fn dispersion(&self) -> f64 {
        self.0.dispersion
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
    pub(crate) fn widen(&self, p: f64, count: usize, total: f64, scaled: f64) -> f64 {
        self.widen_scored(p, p.ln(), count, total, scaled).0
    }

    /// [`ErrorModel::widen`] plus a floor-free log-scale companion for the
    /// reported score. `ln_p` is the natural log of the unfloored tail. The
    /// second value uses the exact tail times the wide-to-Poisson ratio
    /// throughout, so it is continuous across the floor; it is never less
    /// significant than `ln` of the (floored, more conservative) first value.
    pub(crate) fn widen_scored(
        &self,
        p: f64,
        ln_p: f64,
        count: usize,
        total: f64,
        scaled: f64,
    ) -> (f64, f64) {
        widen_scored_tail(p, ln_p, count, total, scaled, self.0.dispersion)
    }
}

/// [`ErrorModel::widen_scored`] for a given gamma variance `phi` of the
/// site-varying part of the error rate; shared with the indel model.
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
    if !ln_p.is_finite() {
        return if ln_p.is_sign_negative() {
            (P_FLOOR, ln_p)
        } else {
            (1.0, 0.0)
        };
    }
    // Scale negative Poisson-binomial vs Poisson shot-noise differences by the NB shot-noise
    // variance fraction 1 / (1 + phi_eff * total) so high-error-rate bases (where Var(PB) <<
    // Var(Poisson) makes ln_p << ln_narrow) do not erase Gamma site dispersion, while keeping
    // phi -> 0 exact and preserving positive Chernoff upper-bound margins.
    let shot_share = 1.0 / (1.0 + phi_eff * total);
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

/// Counts at or above this are treated as "at least this many" when fitting the
/// dispersion, so a few unrecognised true variants cannot dominate it.
const DISPERSION_CENSOR: u32 = 10;
/// Assumed share of site/alternate entries that are unrecognised real variants.
const CONTAMINATION: f64 = 1e-3;

/// Maximum-likelihood gamma variance for site/alternate counts `(k, mu)`
/// under negative-binomial counts with mean `mu`, censored at
/// [`DISPERSION_CENSOR`]. Zero when the counts are not over-dispersed.
fn estimate_dispersion(stats: &[(u32, f64)], multiplier: f64) -> f64 {
    estimate_dispersion_weighted(stats.iter().map(|&(k, mu)| (k, mu, 1)), multiplier)
}

/// Robustness policy of the dispersion fit: counts at or above `cap(mu)` are
/// treated as "at least this many", and each such entry has probability at
/// least `contamination` (unrecognised real variants).
pub(crate) struct Censoring<F: Fn(f64) -> u32> {
    pub cap: F,
    pub contamination: f64,
}

/// Upper censoring threshold for `(k, mu)`: at low depth `DISPERSION_CENSOR` (10) leaves the
/// error tail up to ~10x `mu` uncensored; the platform policy sets the high-depth multiplier.
/// A higher threshold can absorb genuine low-frequency alleles into the fitted error
/// dispersion and reduce sensitivity on deep mixtures.
fn dispersion_censor(mu: f64, multiplier: f64) -> u32 {
    DISPERSION_CENSOR.max((3.0 + (multiplier * mu).ceil()).min(1e9) as u32)
}

/// [`estimate_dispersion`] for `(count, expected count, multiplicity)` triples.
fn estimate_dispersion_weighted(
    stats: impl Iterator<Item = (u32, f64, u64)>,
    multiplier: f64,
) -> f64 {
    estimate_dispersion_censored(
        stats,
        &Censoring {
            cap: |mu| dispersion_censor(mu, multiplier),
            contamination: CONTAMINATION,
        },
    )
}

/// [`estimate_dispersion_weighted`] with an explicit [`Censoring`] policy.
pub(crate) fn estimate_dispersion_censored<F: Fn(f64) -> u32>(
    stats: impl Iterator<Item = (u32, f64, u64)>,
    censoring: &Censoring<F>,
) -> f64 {
    // Group by (censored count, ln mu to 0.1) so the likelihood is cheap.
    let mut grouped: BTreeMap<(u32, i32), u64> = BTreeMap::new();
    for (k, mu, n) in stats {
        if mu >= 1e-3 {
            let bin = (mu.ln() * 10.0).round() as i32;
            let cap = (censoring.cap)((bin as f64 / 10.0).exp());
            *grouped.entry((k.min(cap), bin)).or_insert(0) += n;
        }
    }
    let groups: Vec<(u32, f64, f64)> = grouped
        .into_iter()
        .map(|((k, bin), n)| (k, (bin as f64 / 10.0).exp(), n as f64))
        .collect();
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
    // Coarse grid on log phi, then golden-section refinement.
    let grid: Vec<f64> = (0..=24)
        .map(|i| 10f64.powf(-3.0 + i as f64 * 0.175))
        .collect();
    let lls: Vec<f64> = grid.iter().map(|&p| loglik(p)).collect();
    let best = (0..grid.len())
        .max_by(|&a, &b| lls[a].total_cmp(&lls[b]))
        .unwrap_or(0);
    if best == 0 {
        return 0.0;
    }
    let (mut lo, mut hi) = (
        grid[best - 1].ln(),
        grid[(best + 1).min(grid.len() - 1)].ln(),
    );
    let g = 0.618_033_988_75;
    for _ in 0..24 {
        let a = hi - g * (hi - lo);
        let b = lo + g * (hi - lo);
        if loglik(a.exp()) < loglik(b.exp()) {
            lo = a;
        } else {
            hi = b;
        }
    }
    ((lo + hi) / 2.0).exp()
}

// ----------------------------------------------------------------- training

/// (count, expected count) per site/alternate of one chunk, with the chunk index.
type Chunked = (usize, Vec<(u32, f64)>);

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
        dispersion: 0.0,
        contextual: active[1..].iter().any(|&a| a),
        block_bp,
        consensus,
        target_folds,
    };

    // Second pass: per-site counts against cross-fitted expectations give the
    // site-to-site variation of the error rate.
    let stats = site_statistics(bam_path, chunks, targets, primers, cfg, depth_cap, &model)?;
    let pairs = stats;
    model.dispersion = estimate_dispersion(
        &pairs,
        cfg.tuning.snv_dispersion_censor_multiplier,
    );
    let summary = ContextSummary {
        folds: FOLDS as u32,
        block_bp: model.block_bp,
        training_sites: total.plain.sites,
        heldout_mismatches: mismatches,
        heldout_loglik_gain: joint_gain.iter().sum(),
        context_used: model.contextual,
        factors,
        dispersion: model.dispersion,
        dispersion_sites: pairs.len() as u64,
        dispersion_censor_multiplier: cfg.tuning.snv_dispersion_censor_multiplier,
    };
    Ok((ErrorModel(model), calibration, summary))
}

/// (count, expected count) for every alternate at every training site, using
/// the model of the fold each site belongs to.
fn site_statistics(
    bam_path: &Path,
    chunks: &[Chunk<'_>],
    targets: Option<&Intervals>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
    model: &ContextModel,
) -> Result<Vec<(u32, f64)>> {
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
                                        stats.push((k[a], mu[a]));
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
            dispersion: 0.5,
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        // A count at or below its expectation is untouched.
        assert_eq!(model.widen(0.4, 2, 5.0, 5.0), 0.4);
        let narrow = ln_count_tail(12, 3.0, 0.0).exp();
        let wide = model.widen(narrow, 12, 3.0, 3.0);
        assert!(wide > 5.0 * narrow && wide < 1.0, "{wide}");
        // The part that is not scaled by the site (mapping error) is not widened.
        assert!(model.widen(narrow, 12, 3.0, 0.3) < wide);
        // A 200-read allele stays a call: the tail is tiny, not one.
        let (huge, _) = model.widen_scored(P_FLOOR, ln_count_tail(200, 0.5, 0.0), 200, 0.5, 0.5);
        assert!(huge < 1e-20, "{huge}");
        let tail = ln_count_tail(14, 0.5, 0.0).exp();
        let moderate = model.widen(tail, 14, 0.5, 0.5);
        assert!(
            moderate > 1e3 * tail && moderate < 1e-3,
            "{moderate} vs {tail}"
        );
        // Without dispersion nothing changes.
        let plain = ErrorModel(ContextModel {
            folds: Vec::new(),
            dispersion: 0.0,
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        assert_eq!(plain.widen(narrow, 12, 3.0, 3.0), narrow);
    }

    #[test]
    fn scored_tail_matches_the_decision_tail_and_goes_below_the_floor() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            dispersion: 0.5,
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        // Above the floor the log score is the log of the decision tail.
        let narrow = ln_count_tail(12, 3.0, 0.0).exp();
        let (p, ln_p) = model.widen_scored(narrow, narrow.ln(), 12, 3.0, 3.0);
        assert_eq!(p, model.widen(narrow, 12, 3.0, 3.0));
        assert!((ln_p - p.ln()).abs() < 1e-9, "{ln_p} vs {}", p.ln());
        // Below the floor the decision tail is clamped; the score is not, and
        // is never less significant than the clamped decision tail, and widening
        // only moves it up from the exact log tail.
        let ln_deep = -2000.0;
        let (p, ln_p) = model.widen_scored(P_FLOOR, ln_deep, 200, 0.5, 0.5);
        assert!(p >= P_FLOOR);
        assert!(
            ln_p >= ln_deep && ln_p <= p.ln() && ln_p.is_finite(),
            "{ln_p}"
        );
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
        let est = estimate_dispersion(&stats, 2.0);
        assert!((est - phi).abs() < 0.05, "{est}");
        // Poisson counts give no dispersion.
        let mut pmf = (-mu).exp();
        let mut poisson = Vec::new();
        for k in 0..20u32 {
            poisson.extend(std::iter::repeat_n((k, mu), (pmf * n).round() as usize));
            pmf *= mu / (k as f64 + 1.0);
        }
        assert!(estimate_dispersion(&poisson, 2.0) < 0.02);
        // A few unrecognised variants (30 of 200,000 entries) do not create it.
        poisson.extend(std::iter::repeat_n((40, mu), 30));
        assert!(estimate_dispersion(&poisson, 2.0) < 0.05);
        // Zero-error or under-dispersed counts return 0 dispersion instead of blowing up phi.
        assert_eq!(estimate_dispersion(&[(0, 0.2); 500], 2.0), 0.0);
        assert_eq!(estimate_dispersion(&[(0, 2.0); 500], 2.0), 0.0);
        let overdispersed: Vec<(u32, f64)> = (0..500)
            .map(|i| if i % 20 == 0 { (5, 0.2) } else { (0, 0.2) })
            .collect();
        assert!(estimate_dispersion(&overdispersed, 2.0) > 0.1);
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
        let est = estimate_dispersion(&stats, 2.0);
        assert!((est - phi).abs() < 0.05, "{est}");
    }

    #[test]
    fn widen_scored_tail_is_monotone_across_p_floor() {
        let model = ErrorModel(ContextModel {
            folds: Vec::new(),
            dispersion: 0.5,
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
            let (p_out, ln_out) = model.widen_scored(p_in, ln_p, 30, 1.0, 0.5);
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
            dispersion: 0.46,
            contextual: false,
            block_bp: BLOCK,
            consensus: Vec::new(),
            target_folds: None,
        });
        let (count, total, scaled) = (2134usize, 1000.0, 1000.0);
        let (ln_wide, ln_narrow, _) = dispersion_tails(count, total, scaled, 0.46).unwrap();
        assert!(ln_narrow < -200.0);
        // Sub-Poisson shot noise (Var(PB) < Var(Poisson)) gives ln_p < ln_narrow.
        let ln_p_sub = ln_narrow - 200.0;
        let (p_out, ln_out) = model.widen_scored(P_FLOOR, ln_p_sub, count, total, scaled);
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
        let (_, ln_cons) = model.widen_scored(p_in_cons, ln_p_cons, count, total, scaled);
        assert!(ln_cons >= ln_wide && ln_cons < 0.0, "ln_cons={ln_cons} vs ln_wide={ln_wide}");
    }
}
