//! Empirical, reference-context BI/BD calibration for coordinate-sorted BAMs.
//!
//! This estimates an *average aligned-read indel error rate*, not LoFreq's
//! Dindel model and not a per-read posterior probability. Sites with a likely
//! real alternate indel are excluded from training; residual rare variants
//! inflate the estimated error rate rather than creating spurious confidence.
//! Existing BI/BD values are preserved unless `CalibrationConfig::overwrite`
//! is set. This module does not infer ai/ad alignment-quality tags.

use crate::alignment_prep::{self, Annotator};
use crate::bam_io::{self, BamIo};
use anyhow::{anyhow, bail, Context, Result};
use rust_htslib::bam::pileup::Indel;
use rust_htslib::bam::record::{Aux, Cigar, Record};
use rust_htslib::{bam, bam::Read, faidx};
use serde::Serialize;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const BINS: usize = 9; // homopolymer run lengths 1..=8, with 9 meaning >=9
/// With `CalibrationConfig::context`, bins are also split by the base after the
/// anchor (the deleted base) and cross-fitted over reference blocks.
const BASES: usize = 4;
const CELLS: usize = BINS * BASES;
/// Site-to-site variation of the indel error rate is fitted separately for
/// these homopolymer-length classes (runs of 1, 2, 3-4 and 5 or more bases).
pub(crate) const DISPERSION_CLASSES: usize = 4;
/// Fewer fitted loci than this in a class borrow the class below it.
const MIN_DISPERSION_LOCI: u64 = 100;
const TILE: usize = 65_536;
const FLANK: usize = 16;
/// Reference positions per estimation task. Tasks are independent, so the
/// estimate does not depend on how many threads run them.
const TASK: usize = 2_048;

#[derive(Clone, Debug, Serialize)]
pub struct CalibrationConfig {
    pub min_mapq: u8,
    pub max_depth: u32,
    pub min_alt_count: u32,
    pub min_alt_fraction: f64,
    pub prior_error_rate: f64,
    pub prior_observations: f64,
    pub max_phred: u8,
    /// Split bins by base identity and cross-fit over genome blocks, so a
    /// locus never sets its own error rate; sparse cells shrink to their
    /// homopolymer-length bin.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub context: bool,
    /// Replace BI/BD tags already on a read instead of keeping them.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub overwrite: bool,
}

impl Default for CalibrationConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            max_depth: 10_000,
            min_alt_count: 3,
            min_alt_fraction: 0.05,
            prior_error_rate: 0.01,
            prior_observations: 200.0,
            max_phred: 60,
            context: false,
            overwrite: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct BinSummary {
    pub observations: u64,
    pub indels: u64,
    pub phred: u8,
}

#[derive(Clone, Debug, Serialize)]
pub struct CalibrationSummary {
    pub method: &'static str,
    pub config: CalibrationConfig,
    pub insertion_bins: [BinSummary; BINS],
    pub deletion_bins: [BinSummary; BINS],
    /// With `context`: (base after the anchor, homopolymer length) cells,
    /// indexed `base * 9 + (length - 1)` with A, C, G, T; otherwise empty.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub insertion_cells: Vec<BinSummary>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub deletion_cells: Vec<BinSummary>,
    /// With `context`: site-to-site variation of the error rate per
    /// homopolymer-length class (`runs 1, 2, 3-4, 5+`), see [`IndelDispersion`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dispersion: Option<IndelDispersion>,
    /// Loci (with an expected count of at least 1e-3) behind each class's fit,
    /// as `[insertion, deletion]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dispersion_loci: Option<[[u64; DISPERSION_CLASSES]; 2]>,
    pub excluded_high_alt_loci: u64,
    pub excluded_depth_loci: u64,
    pub training_loci: u64,
    pub records_written: u64,
    pub bi_added: u64,
    pub bd_added: u64,
    pub output_bam: PathBuf,
    pub output_index: PathBuf,
    /// True when the caller used an internal temporary BAM and removed it
    /// after the run. Paths then identify the removed working files.
    pub temporary_output_removed: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct Counts {
    observations: u64,
    indels: u64,
}

/// Counts per cross-fitting fold and (base, run length) cell.
type FoldedCounts = Vec<[Counts; CELLS]>;
/// Training loci grouped by (fold, cell, insertions, deletions, ln reads in
/// tenths): their counts are compared with the cross-fitted rate to measure
/// site-to-site variation. Insertion and deletion counts are capped.
type SiteGroups = HashMap<(u8, u8, u8, u8, i16), u64>;
type CalibrationEstimate = (FoldedCounts, FoldedCounts, u64, u64, u64, SiteGroups);

/// Counts at or above this are pooled when grouping loci for the dispersion fit.
const SITE_COUNT_CAP: u32 = 10;

/// Homopolymer-length class of a run-length bin (0-based, 8 meaning 9 or more).
pub(crate) fn dispersion_class(bin: usize) -> usize {
    match bin {
        0 => 0,
        1 => 1,
        2 | 3 => 2,
        _ => 3,
    }
}

/// Gamma variance of the site-varying indel error rate per homopolymer-length
/// class, fitted on the sample's own non-variant anchors with cross-fitted
/// expectations. Zero means no measurable over-dispersion.
#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct IndelDispersion {
    pub insertion: [f64; DISPERSION_CLASSES],
    pub deletion: [f64; DISPERSION_CLASSES],
}

impl IndelDispersion {
    /// Variance for an event at an anchor whose reference run-length bin is `bin`.
    pub(crate) fn phi(&self, insertion: bool, bin: usize) -> f64 {
        let table = if insertion {
            &self.insertion
        } else {
            &self.deletion
        };
        table[dispersion_class(bin)]
    }
}

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
enum Allele {
    Insertion(Vec<u8>),
    Deletion(u32),
}

fn validate_config(c: &CalibrationConfig) -> Result<()> {
    if c.max_depth < 2
        || c.min_alt_count < 2
        || !(0.0..=1.0).contains(&c.min_alt_fraction)
        || !c.prior_error_rate.is_finite()
        || !(0.0..1.0).contains(&c.prior_error_rate)
        || c.prior_error_rate == 0.0
        || !c.prior_observations.is_finite()
        || c.prior_observations <= 0.0
        || c.max_phred > 93
    {
        bail!("invalid indel calibration configuration");
    }
    Ok(())
}

fn acgt(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// Index of the base after `anchor` (the first base a deletion there removes).
fn context_base(reference: &[u8], offset: usize, anchor: usize) -> Option<usize> {
    let i = anchor.checked_add(1)?.checked_sub(offset)?;
    match reference.get(i)?.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Bin the homopolymer touching the interbase site immediately after `anchor`.
/// A change of base at the site uses the longer adjacent run.
pub(crate) fn context_bin(reference: &[u8], offset: usize, anchor: usize) -> Option<usize> {
    let site = anchor.checked_add(1)?;
    let left = site
        .checked_sub(offset + 1)
        .and_then(|i| reference.get(i))
        .copied();
    let right = site
        .checked_sub(offset)
        .and_then(|i| reference.get(i))
        .copied();
    if !left.is_some_and(acgt) || !right.is_some_and(acgt) {
        return None;
    }
    let run = |base: u8, mut p: isize, direction: isize| {
        let mut n = 0;
        while p >= 0 && (p as usize) < reference.len() && n < BINS {
            if !reference[p as usize].eq_ignore_ascii_case(&base) {
                break;
            }
            n += 1;
            p += direction;
        }
        n
    };
    let l = run(left?, (site - offset - 1) as isize, -1);
    let r = run(right?, (site - offset) as isize, 1);
    Some(if left? == right? {
        (l + r).min(BINS) - 1
    } else {
        l.max(r).min(BINS) - 1
    })
}

fn fetched_tile(
    fa: &faidx::Reader,
    name: &str,
    len: usize,
    start: usize,
    end: usize,
) -> Result<Vec<u8>> {
    let seq = fa
        .fetch_seq(name, start, end - 1)
        .with_context(|| format!("fetching reference {name}:{start}-{end}"))?;
    if seq.len() != end - start || end > len {
        bail!("FASTA and BAM header disagree for {name}:{start}-{end}");
    }
    Ok(seq.to_vec())
}

fn record_eligible(r: &Record, config: &CalibrationConfig) -> bool {
    !r.is_unmapped()
        && !r.is_secondary()
        && !r.is_supplementary()
        && !r.is_duplicate()
        && !r.is_quality_check_failed()
        && r.mapq() >= config.min_mapq
        && r.mapq() != 255
}

fn allele_at(r: &Record, qpos: usize, indel: Indel) -> Option<Allele> {
    match indel {
        Indel::None => None,
        Indel::Del(n) => Some(Allele::Deletion(n)),
        Indel::Ins(n) => {
            let seq = r.seq().as_bytes();
            let start = qpos.checked_add(1)?;
            let end = start.checked_add(n as usize)?;
            // Long insertions remain a single counted class; this bounds per-locus memory.
            let ins = seq.get(start..end)?;
            if n > 32 {
                Some(Allele::Insertion(vec![b'*']))
            } else {
                Some(Allele::Insertion(
                    ins.iter().map(u8::to_ascii_uppercase).collect(),
                ))
            }
        }
    }
}

/// Exclusive reference end of an alignment, from the raw CIGAR (no allocation).
fn reference_end(r: &Record) -> i64 {
    r.pos()
        + r.raw_cigar()
            .iter()
            .map(|&op| match op & 0xf {
                // M, D, N, =, X consume the reference.
                0 | 2 | 3 | 7 | 8 => (op >> 4) as i64,
                _ => 0,
            })
            .sum::<i64>()
}

/// Count indel opportunities over reference positions `[start, end)` of one
/// contig. A position's counts depend only on the reads covering it.
fn estimate_task(
    fa: &faidx::Reader,
    reader: &mut bam::IndexedReader,
    (tid, start, end): (usize, usize, usize),
    targets: &[(String, usize)],
    config: &CalibrationConfig,
    total: &mut CalibrationEstimate,
) -> Result<()> {
    let (name, len) = &targets[tid];
    let (ins, del, high_alt, high_depth, loci, groups) = total;
    let ref_start = start.saturating_sub(FLANK);
    let ref_end = (end + FLANK).min(*len);
    let sequence = fetched_tile(fa, name, *len, ref_start, ref_end)?;
    reader
        .fetch((tid as u32, start as i64, end as i64))
        .with_context(|| format!("fetching BAM {name}:{start}-{end}"))?;
    let mut pileups = reader.pileup();
    pileups.set_max_depth(config.max_depth);
    for p in pileups {
        let p = p?;
        let pos = p.pos() as usize;
        if pos < start || pos >= end || pos + 1 >= *len {
            continue;
        }
        if p.depth() >= config.max_depth {
            *high_depth += 1;
            continue;
        }
        let (Some(bin), Some(base)) = (
            context_bin(&sequence, ref_start, pos),
            context_base(&sequence, ref_start, pos),
        ) else {
            continue;
        };
        let cell = base * BINS + bin;
        let fold = crate::error_model::fold_of(tid as u32, pos as u64);
        let mut support: HashMap<Allele, u32> = HashMap::new();
        let (mut n, mut i_count, mut d_count) = (0u32, 0u32, 0u32);
        for a in p.alignments() {
            let r = a.record();
            if !record_eligible(&r, config) {
                continue;
            }
            let Some(qpos) = a.qpos() else {
                continue;
            };
            let end_pos = reference_end(&r);
            if qpos >= r.seq_len() || end_pos <= (pos + 1) as i64 {
                continue;
            }
            let event = a.indel();
            if let Indel::Del(length) = event {
                if end_pos <= (pos + 1 + length as usize) as i64 {
                    continue;
                }
            }
            n += 1;
            if let Some(allele) = allele_at(&r, qpos, event) {
                match allele {
                    Allele::Insertion(_) => i_count += 1,
                    Allele::Deletion(_) => d_count += 1,
                }
                *support.entry(allele).or_default() += 1;
            }
        }
        if n == 0 {
            continue;
        }
        if support.values().any(|&count| {
            count >= config.min_alt_count && (count as f64 / n as f64) >= config.min_alt_fraction
        }) {
            *high_alt += 1;
            continue;
        }
        if config.context {
            *groups
                .entry((
                    fold as u8,
                    cell as u8,
                    i_count.min(SITE_COUNT_CAP) as u8,
                    d_count.min(SITE_COUNT_CAP) as u8,
                    ((n as f64).ln() * 10.0).round() as i16,
                ))
                .or_insert(0) += 1;
        }
        ins[fold][cell].observations += n as u64;
        ins[fold][cell].indels += i_count as u64;
        del[fold][cell].observations += n as u64;
        del[fold][cell].indels += d_count as u64;
        *loci += 1;
    }
    Ok(())
}

fn empty_estimate() -> CalibrationEstimate {
    (
        vec![[Counts::default(); CELLS]; crate::error_model::FOLDS],
        vec![[Counts::default(); CELLS]; crate::error_model::FOLDS],
        0,
        0,
        0,
        SiteGroups::default(),
    )
}

/// Count indel opportunities over the whole BAM on `threads` workers. The
/// counts are integers summed over fixed-size position tasks, so the result
/// does not depend on the thread count.
fn estimate(
    reference_path: &Path,
    bam_path: &Path,
    targets: &[(String, usize)],
    config: &CalibrationConfig,
    threads: usize,
) -> Result<CalibrationEstimate> {
    let tasks: Vec<(usize, usize, usize)> = targets
        .iter()
        .enumerate()
        .flat_map(|(tid, (_, len))| {
            (0..*len)
                .step_by(TASK)
                .map(move |start| (tid, start, (start + TASK).min(*len)))
        })
        .collect();
    let next = AtomicUsize::new(0);
    let work = || -> Result<CalibrationEstimate> {
        let fa = faidx::Reader::from_path(reference_path).context("opening indexed FASTA")?;
        let mut reader = bam::IndexedReader::from_path(bam_path)
            .context("indel calibration requires an indexed BAM")?;
        let mut total = empty_estimate();
        loop {
            let Some(&task) = tasks.get(next.fetch_add(1, Ordering::Relaxed)) else {
                return Ok(total);
            };
            estimate_task(&fa, &mut reader, task, targets, config, &mut total)?;
        }
    };
    let workers = threads.clamp(1, tasks.len().max(1));
    let parts: Vec<CalibrationEstimate> = if workers == 1 {
        vec![work()?]
    } else {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..workers).map(|_| scope.spawn(work)).collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("calibration worker panicked"))
                .collect::<Result<_>>()
        })?
    };
    let mut total = empty_estimate();
    for (ins, del, high_alt, high_depth, loci, groups) in parts {
        for fold in 0..crate::error_model::FOLDS {
            for cell in 0..CELLS {
                total.0[fold][cell].observations += ins[fold][cell].observations;
                total.0[fold][cell].indels += ins[fold][cell].indels;
                total.1[fold][cell].observations += del[fold][cell].observations;
                total.1[fold][cell].indels += del[fold][cell].indels;
            }
        }
        total.2 += high_alt;
        total.3 += high_depth;
        total.4 += loci;
        for (key, n) in groups {
            *total.5.entry(key).or_insert(0) += n;
        }
    }
    Ok(total)
}

/// Posterior mean plus two standard deviations is an intentionally cautious
/// upper error estimate. Bin estimates shrink toward the empirical global rate.
fn phred_table(counts: &[Counts; BINS], config: &CalibrationConfig) -> [BinSummary; BINS] {
    let n: u64 = counts.iter().map(|c| c.observations).sum();
    let e: u64 = counts.iter().map(|c| c.indels).sum();
    let global = (e as f64 + config.prior_error_rate * config.prior_observations)
        / (n as f64 + config.prior_observations);
    std::array::from_fn(|bin| {
        let c = counts[bin];
        let strength = config.prior_observations;
        let alpha = c.indels as f64 + global * strength;
        let beta = (c.observations - c.indels) as f64 + (1.0 - global) * strength;
        let mean = alpha / (alpha + beta);
        let sd = ((alpha * beta) / ((alpha + beta).powi(2) * (alpha + beta + 1.0))).sqrt();
        let upper = (mean + 2.0 * sd).clamp(10f64.powf(-(config.max_phred as f64) / 10.0), 1.0);
        let phred = (-10.0 * upper.log10()).floor() as u8;
        BinSummary {
            observations: c.observations,
            indels: c.indels,
            phred,
        }
    })
}

/// Indel counts are sparse (a typical anchor expects far fewer than one event),
/// so a handful of real low-frequency indels would otherwise drive the fit:
/// counts above a few times the expectation count as "at least this many".
fn indel_censor(mu: f64) -> u32 {
    (3.0 + (2.0 * mu).ceil()).min(f64::from(SITE_COUNT_CAP)) as u32
}
/// Upper limit of the fitted gamma variance. Real indel errors are strongly
/// clustered (fitted values reach the search limit of about 16), but on
/// simulated reads with known truth an unbounded fit costs a fifth of the true
/// 1-2% indels; 1 keeps almost all of them and removes most false positives.
const INDEL_DISPERSION_MAX: f64 = 1.0;
/// Assumed share of anchors carrying a real indel the exclusion rule missed.
const INDEL_CONTAMINATION: f64 = 3e-3;

/// Posterior mean error rate per cell, shrunk to the cell's run-length bin as
/// in [`phred_cells`] but without the upper-bound margin.
fn mean_cells(cells: &[Counts; CELLS], config: &CalibrationConfig) -> [f64; CELLS] {
    let runs = by_run(cells);
    let n: u64 = runs.iter().map(|c| c.observations).sum();
    let e: u64 = runs.iter().map(|c| c.indels).sum();
    let strength = config.prior_observations;
    let global = (e as f64 + config.prior_error_rate * strength) / (n as f64 + strength);
    let parent: Vec<f64> = runs
        .iter()
        .map(|c| (c.indels as f64 + global * strength) / (c.observations as f64 + strength))
        .collect();
    std::array::from_fn(|i| {
        let c = cells[i];
        (c.indels as f64 + parent[i % BINS] * strength) / (c.observations as f64 + strength)
    })
}

/// Site-to-site variation of the insertion and deletion error rates. Each
/// training locus's count is compared with the rate cross-fitted without its
/// own fold, so a locus never sets its own expectation; a negative-binomial
/// likelihood then gives the gamma variance per homopolymer-length class.
fn fit_dispersion(
    groups: &SiteGroups,
    ins: &FoldedCounts,
    del: &FoldedCounts,
    config: &CalibrationConfig,
) -> (IndelDispersion, [[u64; DISPERSION_CLASSES]; 2]) {
    let rates = |folded: &FoldedCounts| -> Vec<[f64; CELLS]> {
        (0..folded.len())
            .map(|f| mean_cells(&pooled(folded, Some(f)), config))
            .collect()
    };
    let (ins_rate, del_rate) = (rates(ins), rates(del));
    // Sorted keys keep the floating-point sums independent of hash order.
    let mut keys: Vec<_> = groups.iter().collect();
    keys.sort_by_key(|(k, _)| **k);
    let mut stats: [[Vec<(u32, f64, u64)>; DISPERSION_CLASSES]; 2] = Default::default();
    let mut loci = [[0u64; DISPERSION_CLASSES]; 2];
    for (&(fold, cell, ki, kd, ln_n), &count) in keys {
        let n = (f64::from(ln_n) / 10.0).exp();
        let class = dispersion_class(cell as usize % BINS);
        for (t, k, rate) in [
            (0, ki, ins_rate[fold as usize][cell as usize]),
            (1, kd, del_rate[fold as usize][cell as usize]),
        ] {
            let mu = n * rate;
            stats[t][class].push((u32::from(k), mu, count));
            if mu >= 1e-3 {
                loci[t][class] += count;
            }
        }
    }
    let mut out = IndelDispersion::default();
    for t in 0..2 {
        let mut previous = 0.0;
        for class in 0..DISPERSION_CLASSES {
            let phi = if loci[t][class] >= MIN_DISPERSION_LOCI {
                crate::error_model::estimate_dispersion_censored(
                    stats[t][class].iter().copied(),
                    &crate::error_model::Censoring {
                        cap: indel_censor,
                        contamination: INDEL_CONTAMINATION,
                    },
                )
            } else {
                previous
            };
            let phi = phi.min(INDEL_DISPERSION_MAX);
            previous = phi;
            let table = if t == 0 {
                &mut out.insertion
            } else {
                &mut out.deletion
            };
            table[class] = phi;
        }
    }
    (out, loci)
}

const NO_BIN: u8 = u8::MAX;

/// Context bin of every anchor in the current reference tile, computed once
/// per tile rather than once per aligned base.
/// Sum over folds, optionally leaving one out.
fn pooled(folded: &FoldedCounts, leave_out: Option<usize>) -> [Counts; CELLS] {
    let mut total = [Counts::default(); CELLS];
    for (f, counts) in folded.iter().enumerate() {
        if Some(f) == leave_out {
            continue;
        }
        for (t, c) in total.iter_mut().zip(counts) {
            t.observations += c.observations;
            t.indels += c.indels;
        }
    }
    total
}

/// Counts of the homopolymer-length bins, ignoring the base.
fn by_run(cells: &[Counts; CELLS]) -> [Counts; BINS] {
    let mut runs = [Counts::default(); BINS];
    for (i, c) in cells.iter().enumerate() {
        runs[i % BINS].observations += c.observations;
        runs[i % BINS].indels += c.indels;
    }
    runs
}

/// Per (base, run length) cell: the same cautious upper bound as
/// [`phred_table`], with sparse cells shrunk to their run-length bin's rate
/// rather than the global one.
fn phred_cells(cells: &[Counts; CELLS], config: &CalibrationConfig) -> [BinSummary; CELLS] {
    let runs = by_run(cells);
    let n: u64 = runs.iter().map(|c| c.observations).sum();
    let e: u64 = runs.iter().map(|c| c.indels).sum();
    let global = (e as f64 + config.prior_error_rate * config.prior_observations)
        / (n as f64 + config.prior_observations);
    let strength = config.prior_observations;
    let parent: Vec<f64> = runs
        .iter()
        .map(|c| (c.indels as f64 + global * strength) / (c.observations as f64 + strength))
        .collect();
    std::array::from_fn(|i| {
        let c = cells[i];
        let alpha = c.indels as f64 + parent[i % BINS] * strength;
        let beta = (c.observations - c.indels) as f64 + (1.0 - parent[i % BINS]) * strength;
        let mean = alpha / (alpha + beta);
        let sd = ((alpha * beta) / ((alpha + beta).powi(2) * (alpha + beta + 1.0))).sqrt();
        let upper = (mean + 2.0 * sd).clamp(10f64.powf(-(config.max_phred as f64) / 10.0), 1.0);
        BinSummary {
            observations: c.observations,
            indels: c.indels,
            phred: (-10.0 * upper.log10()).floor() as u8,
        }
    })
}

/// BI or BD Phred per fold and cell.
struct PhredTables {
    folds: Vec<[u8; CELLS]>,
    fallback: u8,
}

impl PhredTables {
    fn new(
        folded: &FoldedCounts,
        config: &CalibrationConfig,
    ) -> (Self, [BinSummary; BINS], Vec<BinSummary>) {
        let all = pooled(folded, None);
        let runs = phred_table(&by_run(&all), config);
        let cells = phred_cells(&all, config);
        let folds: Vec<[u8; CELLS]> = if config.context {
            (0..folded.len())
                .map(|f| {
                    let table = phred_cells(&pooled(folded, Some(f)), config);
                    std::array::from_fn(|i| table[i].phred)
                })
                .collect()
        } else {
            let row: [u8; CELLS] = std::array::from_fn(|i| runs[i % BINS].phred);
            vec![row; folded.len()]
        };
        let fallback = if config.context {
            folds.iter().flatten().copied().min().unwrap_or(0)
        } else {
            runs.iter().map(|b| b.phred).min().unwrap_or(0)
        };
        (
            Self { folds, fallback },
            runs,
            if config.context {
                cells.to_vec()
            } else {
                Vec::new()
            },
        )
    }
}

struct ReferenceTile<'a> {
    fa: faidx::Reader,
    targets: &'a [(String, usize)],
    tid: i32,
    start: usize,
    end: usize,
    bins: Vec<u8>,
}

impl<'a> ReferenceTile<'a> {
    fn new(reference: &Path, targets: &'a [(String, usize)]) -> Result<Self> {
        Ok(Self {
            fa: faidx::Reader::from_path(reference).context("opening indexed FASTA")?,
            targets,
            tid: -1,
            start: 0,
            end: 0,
            bins: Vec::new(),
        })
    }

    /// (fold, cell) of the interbase site after `anchor`.
    fn bin(&mut self, tid: i32, anchor: usize) -> Result<Option<(usize, usize)>> {
        let (name, len) = self
            .targets
            .get(tid as usize)
            .ok_or_else(|| anyhow!("invalid reference id {tid}"))?;
        if anchor + 1 >= *len {
            return Ok(None);
        }
        if self.tid != tid || anchor < self.start || anchor >= self.end {
            let tile_start = anchor / TILE * TILE;
            let seq_start = tile_start.saturating_sub(FLANK);
            let seq_end = (tile_start + TILE + FLANK).min(*len);
            let seq = fetched_tile(&self.fa, name, *len, seq_start, seq_end)?;
            self.start = tile_start;
            self.end = (tile_start + TILE).min(*len);
            self.bins.clear();
            self.bins.extend((self.start..self.end).map(|a| {
                match (
                    context_bin(&seq, seq_start, a),
                    context_base(&seq, seq_start, a),
                ) {
                    (Some(bin), Some(base)) if a + 1 < *len => (base * BINS + bin) as u8,
                    _ => NO_BIN,
                }
            }));
            self.tid = tid;
        }
        Ok(match self.bins[anchor - self.start] {
            NO_BIN => None,
            cell => Some((
                crate::error_model::fold_of(tid as u32, anchor as u64),
                cell as usize,
            )),
        })
    }
}

fn tag_valid(r: &Record, tag: &[u8]) -> Result<bool> {
    match r.aux(tag) {
        Ok(Aux::String(s)) => {
            if s.len() == r.seq_len() && s.as_bytes().iter().all(|b| (33..=126).contains(b)) {
                Ok(true)
            } else {
                bail!(
                    "malformed {} tag on read {}",
                    String::from_utf8_lossy(tag),
                    String::from_utf8_lossy(r.qname())
                )
            }
        }
        Ok(_) => bail!(
            "non-string {} tag on read {}",
            String::from_utf8_lossy(tag),
            String::from_utf8_lossy(r.qname())
        ),
        Err(rust_htslib::errors::Error::BamAuxTagNotFound) => Ok(false),
        Err(e) => Err(e.into()),
    }
}

/// Per-thread state of the rewriting pass.
struct TagWorker<'a, 'r> {
    tile: ReferenceTile<'a>,
    annotator: Option<Annotator<'r>>,
    /// Records, BI tags written, BD tags written.
    counts: [u64; 3],
}

fn add_tags(
    r: &mut Record,
    reference: &mut ReferenceTile<'_>,
    iq: &PhredTables,
    dq: &PhredTables,
    overwrite: bool,
) -> Result<(bool, bool)> {
    let add_i = overwrite || !tag_valid(r, b"BI")?;
    let add_d = overwrite || !tag_valid(r, b"BD")?;
    if !add_i && !add_d {
        return Ok((false, false));
    }
    let (fallback_i, fallback_d) = (iq.fallback, dq.fallback);
    let mut bi = vec![fallback_i + 33; r.seq_len()];
    let mut bd = vec![fallback_d + 33; r.seq_len()];
    if !r.is_unmapped() && r.tid() >= 0 && r.pos() >= 0 {
        let mut ref_pos = r.pos() as usize;
        let mut query_pos = 0usize;
        for op in &r.cigar() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    for _ in 0..n {
                        if query_pos >= r.seq_len() {
                            bail!("CIGAR exceeds sequence length");
                        }
                        if let Some((fold, cell)) = reference.bin(r.tid(), ref_pos)? {
                            bi[query_pos] = iq.folds[fold][cell] + 33;
                            bd[query_pos] = dq.folds[fold][cell] + 33;
                        }
                        query_pos += 1;
                        ref_pos += 1;
                    }
                }
                Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => (),
            }
        }
        if query_pos != r.seq_len() {
            bail!("CIGAR and sequence length differ");
        }
    }
    if add_i {
        if overwrite {
            let _ = r.remove_aux(b"BI");
        }
        r.push_aux(b"BI", Aux::String(std::str::from_utf8(&bi)?))?;
    }
    if add_d {
        if overwrite {
            let _ = r.remove_aux(b"BD");
        }
        r.push_aux(b"BD", Aux::String(std::str::from_utf8(&bd)?))?;
    }
    Ok((add_i, add_d))
}

fn method(config: &CalibrationConfig) -> &'static str {
    if config.context {
        "context_homopolymer_base_crossfit_dispersion_v3"
    } else {
        "context_homopolymer_empirical_v1"
    }
}

/// Add empirically calibrated BI/BD tags and a BAM index. The input BAM must
/// have an index and an `@HD SO:coordinate` header; the FASTA needs a `.fai`.
/// The caller retains ownership of the returned summary and may write it as JSON.
pub fn calibrate_bam(
    reference: &Path,
    bam_path: &Path,
    output: &Path,
    config: &CalibrationConfig,
) -> Result<CalibrationSummary> {
    calibrate_bam_with(reference, bam_path, output, config, &BamIo::default(), None)
}

/// Alignment-quality annotation applied to every record in the same pass that
/// adds BI/BD, so that preparing a BAM in several steps writes only one
/// working copy.
pub struct FusedPass<'a, 'r> {
    /// Called once the BI/BD tables are estimated and rewriting begins.
    pub on_rewrite: &'a (dyn Fn() + Sync),
    /// Adds the alignment tags and receives their summary.
    pub annotator: &'a mut Annotator<'r>,
}

/// [`calibrate_bam`] with BGZF threads, estimation on `io.threads` workers,
/// and optionally a further per-record step in the same rewriting pass.
pub fn calibrate_bam_with(
    reference: &Path,
    bam_path: &Path,
    output: &Path,
    config: &CalibrationConfig,
    io: &BamIo,
    mut fused: Option<FusedPass<'_, '_>>,
) -> Result<CalibrationSummary> {
    validate_config(config)?;
    if bam_path == output {
        bail!("input and output BAM paths must differ");
    }
    let fai = PathBuf::from(format!("{}.fai", reference.display()));
    if !fai.is_file() {
        bail!("indel calibration requires FASTA index {}", fai.display());
    }
    let reader = bam::IndexedReader::from_path(bam_path)
        .context("indel calibration requires an indexed BAM")?;
    let header = reader.header().clone();
    let hd = header
        .as_bytes()
        .split(|&b| b == b'\n')
        .find(|line| line.starts_with(b"@HD"));
    if !hd.is_some_and(|line| {
        line.split(|&b| b == b'\t')
            .any(|field| field == b"SO:coordinate")
    }) {
        bail!("indel calibration requires @HD SO:coordinate");
    }
    let targets: Vec<_> = header
        .target_names()
        .iter()
        .enumerate()
        .map(|(tid, bytes)| {
            Ok((
                String::from_utf8(bytes.to_vec())?,
                header.target_len(tid as u32).unwrap_or(0) as usize,
            ))
        })
        .collect::<Result<_>>()?;
    if targets.iter().any(|(_, len)| *len == 0) {
        bail!("BAM has a reference with zero or unknown length");
    }
    let (ins, del, excluded_high_alt_loci, excluded_depth_loci, training_loci, groups) =
        estimate(reference, bam_path, &targets, config, io.threads)?;
    if training_loci == 0 {
        bail!("no usable reference observations for indel calibration");
    }
    let dispersion = config
        .context
        .then(|| fit_dispersion(&groups, &ins, &del, config));
    let (insertion_tables, insertion_bins, insertion_cells) = PhredTables::new(&ins, config);
    let (deletion_tables, deletion_bins, deletion_cells) = PhredTables::new(&del, config);
    let mut out_header = bam::Header::from_template(&header);
    out_header.push_comment(
        format!(
            "minorcall_indel_calibration={}; BI/BD only; not LoFreq Dindel or ai/ad",
            method(config)
        )
        .as_bytes(),
    );
    out_header.push_comment(format!(
        "minorcall_indel_calibration_parameters=min_mapq:{},max_depth:{},min_alt_count:{},min_alt_fraction:{},prior_error_rate:{},prior_observations:{},max_phred:{},context:{}",
        config.min_mapq, config.max_depth, config.min_alt_count, config.min_alt_fraction,
        config.prior_error_rate, config.prior_observations, config.max_phred, config.context
    ).as_bytes());
    if let Some(fused) = &fused {
        out_header.push_comment(alignment_prep::HEADER_COMMENT);
        (fused.on_rewrite)();
    }
    let mut writer = io.writer(output, &out_header)?;
    // IndexedReader is positioned for random access, so use a fresh sequential
    // reader to guarantee that unmapped and trailing records are retained.
    let mut sequential = io.reader(bam_path)?;
    let template = fused.as_ref().map(|f| &*f.annotator);
    let parts = bam_io::rewrite(
        &mut sequential,
        &mut writer,
        io.threads,
        || {
            Ok(TagWorker {
                tile: ReferenceTile::new(reference, &targets)?,
                annotator: template.map(Annotator::fork),
                counts: [0; 3],
            })
        },
        |worker, record| {
            let (i, d) = add_tags(
                record,
                &mut worker.tile,
                &insertion_tables,
                &deletion_tables,
                config.overwrite,
            )?;
            worker.counts[0] += 1;
            worker.counts[1] += u64::from(i);
            worker.counts[2] += u64::from(d);
            if let Some(annotator) = &mut worker.annotator {
                annotator.annotate(record)?;
            }
            Ok(())
        },
        |worker| (worker.counts, worker.annotator),
    )?;
    drop(writer);
    let (mut records_written, mut bi_added, mut bd_added) = (0, 0, 0);
    for (counts, annotator) in parts {
        records_written += counts[0];
        bi_added += counts[1];
        bd_added += counts[2];
        if let (Some(fused), Some(part)) = (&mut fused, annotator) {
            fused.annotator.absorb(part);
        }
    }
    let index_type = if targets.iter().any(|(_, len)| *len >= 1 << 29) {
        bam::index::Type::Csi(14)
    } else {
        bam::index::Type::Bai
    };
    io.index(output, index_type)?;
    let output_index = PathBuf::from(format!(
        "{}{}",
        output.display(),
        if targets.iter().any(|(_, len)| *len >= 1 << 29) {
            ".csi"
        } else {
            ".bai"
        }
    ));
    if !output_index.exists() {
        bail!("BAM index was not created: {}", output_index.display());
    }
    Ok(CalibrationSummary {
        method: method(config),
        config: config.clone(),
        insertion_bins,
        deletion_bins,
        insertion_cells,
        deletion_cells,
        dispersion: dispersion.map(|d| d.0),
        dispersion_loci: dispersion.map(|d| d.1),
        excluded_high_alt_loci,
        excluded_depth_loci,
        training_loci,
        records_written,
        bi_added,
        bd_added,
        output_bam: fs::canonicalize(output).unwrap_or_else(|_| output.to_path_buf()),
        output_index: fs::canonicalize(&output_index).unwrap_or(output_index),
        temporary_output_removed: false,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Cigar, CigarString};
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn homopolymer_bins_span_site() {
        assert_eq!(context_bin(b"ACAAAAATG", 0, 3), Some(4));
        assert_eq!(context_bin(b"ACAAAAATG", 0, 1), Some(4));
        assert_eq!(context_bin(b"ACNG", 0, 1), None);
    }

    #[test]
    fn base_identity_splits_cells_and_leaves_one_fold_out() {
        assert_eq!(context_base(b"ACGT", 0, 1), Some(2));
        assert_eq!(context_base(b"ACNT", 0, 1), None);
        let config = CalibrationConfig {
            context: true,
            ..CalibrationConfig::default()
        };
        // Deleting a G (base 2) at run length 1 is 20x as likely as other bases.
        let mut folded = vec![[Counts::default(); CELLS]; crate::error_model::FOLDS];
        for f in &mut folded {
            for base in 0..BASES {
                f[base * BINS] = Counts {
                    observations: 200_000,
                    indels: if base == 2 { 400 } else { 20 },
                };
            }
        }
        let (tables, runs, cells) = PhredTables::new(&folded, &config);
        assert!(cells[2 * BINS].phred + 8 < cells[0].phred, "{cells:?}");
        assert!(runs[0].phred > cells[2 * BINS].phred);
        // Each fold's table is built without its own counts: giving one fold a
        // hotspot leaves that fold's table unaffected by it.
        folded[3][0].indels += 5_000;
        let (hot, _, _) = PhredTables::new(&folded, &config);
        assert_eq!(hot.folds[3][0], tables.folds[3][0]);
        assert!(hot.folds[0][0] < tables.folds[0][0]);
        // Sparse cells fall back to their run-length bin, not to zero data.
        let empty = vec![[Counts::default(); CELLS]; crate::error_model::FOLDS];
        assert!(PhredTables::new(&empty, &config).0.folds[0]
            .iter()
            .all(|&q| q <= 20));
    }

    #[test]
    fn dispersion_is_fitted_only_where_site_counts_vary_more_than_poisson() {
        let config = CalibrationConfig {
            context: true,
            ..Default::default()
        };
        // One cell (A, run of 5): 20 000 observations at 1e-3 in each of 5 folds.
        let cell = 4;
        let mut ins: FoldedCounts = vec![[Counts::default(); CELLS]; crate::error_model::FOLDS];
        for fold in &mut ins {
            fold[cell] = Counts {
                observations: 20_000,
                indels: 20,
            };
        }
        let del = ins.clone();
        // 200 loci of 100 reads: deletions 0 or 1 for a flat rate, but a tenth
        // of the loci hold 5 (hot) and the rest none when clustered.
        let key = |fold: usize, k: u8| (fold as u8, cell as u8, 0u8, k, 46i16);
        let mut flat = SiteGroups::new();
        let mut clustered = SiteGroups::new();
        for fold in 0..crate::error_model::FOLDS {
            flat.insert(key(fold, 0), 3_600);
            flat.insert(key(fold, 1), 360);
            flat.insert(key(fold, 2), 18);
            clustered.insert(key(fold, 0), 3_700);
            clustered.insert(key(fold, 3), 30);
            clustered.insert(key(fold, 6), 10);
        }
        let (flat_fit, _) = fit_dispersion(&flat, &ins, &del, &config);
        let (clustered_fit, loci) = fit_dispersion(&clustered, &ins, &del, &config);
        let class = dispersion_class(cell);
        assert!(flat_fit.deletion[class] < 0.2, "{flat_fit:?}");
        assert!(clustered_fit.deletion[class] > 0.5, "{clustered_fit:?}");
        assert!(loci[1][class] > 0);
        let del_cell = |d: &IndelDispersion| d.phi(false, cell);
        assert_eq!(del_cell(&clustered_fit), clustered_fit.deletion[class]);
    }

    #[test]
    fn sparse_data_stays_conservative() {
        let config = CalibrationConfig::default();
        let empty = phred_table(&[Counts::default(); BINS], &config);
        assert!(empty.iter().all(|b| b.phred <= 20));
        let mut counts = [Counts::default(); BINS];
        counts[0] = Counts {
            observations: 1_000_000,
            indels: 50,
        };
        let estimated = phred_table(&counts, &config);
        assert!(estimated[0].phred <= config.max_phred);
        assert!(estimated[0].phred > empty[0].phred);
        assert!(estimated[1].phred < estimated[0].phred);
    }

    /// Four reads on an 80 bp reference: one clean, three with a 1 bp insertion.
    fn fixture() -> Result<(PathBuf, PathBuf, PathBuf)> {
        let suffix = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "minorcall-calibration-{}-{suffix}",
            std::process::id()
        ));
        fs::create_dir_all(&dir)?;
        let reference = dir.join("ref.fa");
        let bam_path = dir.join("reads.bam");
        let seq = b"ACGT".repeat(20);
        fs::write(&reference, [b">chr1\n".as_slice(), &seq, b"\n"].concat())?;
        fs::write(
            format!("{}.fai", reference.display()),
            "chr1\t80\t6\t80\t81\n",
        )?;
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"HD")
                .push_tag(b"VN", "1.6")
                .push_tag(b"SO", "coordinate"),
        );
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 80),
        );
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam)?;
        for i in 0..4 {
            let mut r = Record::new();
            let qname = format!("read{i}");
            if i == 0 {
                r.set(
                    qname.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    &seq[0..20],
                    &[30; 20],
                );
            } else {
                let read_seq = [&seq[0..5], b"T", &seq[5..20]].concat();
                r.set(
                    qname.as_bytes(),
                    Some(&CigarString(vec![
                        Cigar::Match(5),
                        Cigar::Ins(1),
                        Cigar::Match(15),
                    ])),
                    &read_seq,
                    &[30; 21],
                );
            }
            r.set_tid(0);
            r.set_pos(0);
            r.set_mapq(60);
            r.push_aux(b"NM", Aux::I32(0))?;
            if i == 0 {
                r.push_aux(b"BI", Aux::String("????????????????????"))?;
            }
            writer.write(&r)?;
        }
        drop(writer);
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1)?;
        Ok((dir, reference, bam_path))
    }

    #[test]
    fn bam_round_trip_preserves_tags_and_writes_index() -> Result<()> {
        let (dir, reference, bam_path) = fixture()?;
        let output = dir.join("calibrated.bam");
        let summary = calibrate_bam(
            &reference,
            &bam_path,
            &output,
            &CalibrationConfig::default(),
        )?;
        assert_eq!(summary.records_written, 4);
        assert_eq!(summary.bi_added, 3);
        assert_eq!(summary.bd_added, 4);
        assert!(summary.training_loci > 0);
        assert_eq!(summary.excluded_high_alt_loci, 1);
        assert!(summary.output_index.exists());
        let mut observed = bam::Reader::from_path(&output)?;
        let records: Vec<_> = observed
            .records()
            .collect::<rust_htslib::errors::Result<_>>()?;
        assert_eq!(records.len(), 4);
        for (i, r) in records.iter().enumerate() {
            assert!(matches!(r.aux(b"NM")?, Aux::I32(0)));
            assert!(matches!(r.aux(b"BD")?, Aux::String(s) if s.len() == r.seq_len()));
            assert!(matches!(r.aux(b"BI")?, Aux::String(s) if s.len() == r.seq_len()));
            if i == 0 {
                assert!(matches!(r.aux(b"BI")?, Aux::String("????????????????????")));
            }
        }
        fs::remove_dir_all(dir)?;
        Ok(())
    }

    /// Reads tiled along a 9 kb contig (several estimation tasks), a few of
    /// them with a deletion, so that tasks and threads actually matter.
    fn tiled_fixture() -> Result<(PathBuf, PathBuf, PathBuf)> {
        let suffix = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "minorcall-calibration-tiled-{}-{suffix}",
            std::process::id()
        ));
        fs::create_dir_all(&dir)?;
        let reference = dir.join("ref.fa");
        let bam_path = dir.join("reads.bam");
        let seq: Vec<u8> = (0..9_000usize)
            .map(|i| b"ACGTTGCAAC"[(i * 7 + i / 13) % 10])
            .collect();
        fs::write(&reference, [b">chr1\n".as_slice(), &seq, b"\n"].concat())?;
        fs::write(
            format!("{}.fai", reference.display()),
            "chr1\t9000\t6\t9000\t9001\n",
        )?;
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"HD")
                .push_tag(b"VN", "1.6")
                .push_tag(b"SO", "coordinate"),
        );
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 9000),
        );
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam)?;
        for i in 0..350usize {
            let start = i * 25;
            let mut r = Record::new();
            let name = format!("read{i}");
            if i % 7 == 3 {
                let read_seq = [&seq[start..start + 20], &seq[start + 22..start + 52]].concat();
                r.set(
                    name.as_bytes(),
                    Some(&CigarString(vec![
                        Cigar::Match(20),
                        Cigar::Del(2),
                        Cigar::Match(30),
                    ])),
                    &read_seq,
                    &[30; 50],
                );
            } else {
                r.set(
                    name.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(50)])),
                    &seq[start..start + 50],
                    &[30; 50],
                );
            }
            r.set_tid(0);
            r.set_pos(start as i64);
            r.set_mapq(60);
            writer.write(&r)?;
        }
        drop(writer);
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1)?;
        Ok((dir, reference, bam_path))
    }

    fn tags(path: &Path) -> Result<Vec<Vec<Option<String>>>> {
        let mut reader = bam::Reader::from_path(path)?;
        reader
            .records()
            .map(|r| {
                let r = r?;
                Ok([&b"BI"[..], b"BD", b"lb", b"ai", b"ad"]
                    .iter()
                    .map(|tag| match r.aux(tag) {
                        Ok(Aux::String(s)) => Some(s.to_owned()),
                        _ => None,
                    })
                    .collect())
            })
            .collect()
    }

    #[test]
    fn estimate_does_not_depend_on_thread_count() -> Result<()> {
        let (dir, reference, bam_path) = tiled_fixture()?;
        let targets = vec![("chr1".to_owned(), 9_000usize)];
        let config = CalibrationConfig::default();
        let single = estimate(&reference, &bam_path, &targets, &config, 1)?;
        let parallel = estimate(&reference, &bam_path, &targets, &config, 4)?;
        assert!(single.4 > 1_000, "loci {}", single.4);
        assert_eq!(single.2, parallel.2);
        assert_eq!(single.3, parallel.3);
        assert_eq!(single.4, parallel.4);
        for fold in 0..crate::error_model::FOLDS {
            for cell in 0..CELLS {
                for (a, b) in [(&single.0, &parallel.0), (&single.1, &parallel.1)] {
                    assert_eq!(a[fold][cell].observations, b[fold][cell].observations);
                    assert_eq!(a[fold][cell].indels, b[fold][cell].indels);
                }
            }
        }
        fs::remove_dir_all(dir)?;
        Ok(())
    }

    #[test]
    fn fused_pass_matches_calibrating_then_annotating() -> Result<()> {
        use crate::alignment_prep::{annotate_bam, AlignmentPrepConfig, Annotator};
        let (dir, reference, bam_path) = tiled_fixture()?;
        let config = CalibrationConfig::default();
        let prep = AlignmentPrepConfig {
            redo: false,
            include_lb: true,
            max_event: 16,
        };
        let calibrated = dir.join("calibrated.bam");
        let two_step = dir.join("two_step.bam");
        let first = calibrate_bam(&reference, &bam_path, &calibrated, &config)?;
        let second = annotate_bam(&reference, &calibrated, &two_step, &prep)?;
        let (_, sequences) = crate::read_fasta(&reference)?;
        for threads in [1, 3] {
            let fused_bam = dir.join(format!("fused{threads}.bam"));
            let header = bam::Reader::from_path(&bam_path)?.header().clone();
            let mut annotator = Annotator::new(&sequences, header, &prep)?;
            let fused_first = calibrate_bam_with(
                &reference,
                &bam_path,
                &fused_bam,
                &config,
                &BamIo {
                    threads,
                    fast_compression: true,
                },
                Some(FusedPass {
                    on_rewrite: &|| (),
                    annotator: &mut annotator,
                }),
            )?;
            let fused_second = annotator.finish(&fused_bam);
            assert_eq!(first.bi_added, fused_first.bi_added);
            assert_eq!(first.bd_added, fused_first.bd_added);
            assert_eq!(first.records_written, fused_first.records_written);
            assert_eq!(first.training_loci, fused_first.training_loci);
            assert_eq!(second.ai_added, fused_second.ai_added);
            assert_eq!(second.ad_added, fused_second.ad_added);
            assert_eq!(second.lb_added, fused_second.lb_added);
            assert_eq!(second.records_written, fused_second.records_written);
            assert_eq!(
                second.unsupported_indel_records,
                fused_second.unsupported_indel_records
            );
            assert!(second.ad_added > 0 && second.lb_added > 0);
            assert_eq!(tags(&two_step)?, tags(&fused_bam)?);
            assert!(fused_first.output_index.exists());
        }
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
