//! Local haplotype reconstruction: which haplotypes, at what frequencies, explain the alleles that
//! molecules show together.
//!
//! `minorcall haplotype` counts the patterns molecules show over a block they all span. This command
//! infers the haplotypes behind them. Within a window of at most `max_span` bp, alleles are joined
//! into components by molecules that inform both (so two alleles that no single molecule spans are
//! still linked through a third that overlaps both), and each component is fitted with a mixture of
//! haplotypes: a molecule drawn from haplotype `h` shows each allele it informs as `h` has it, except
//! with probability `error_rate` (0.01 by default; for short reads each site's rate is learned with
//! the haplotypes and is never lower than that). Molecules that cover only part of a
//! component count for the alleles they cover. Haplotypes are added one at a time, starting from the
//! pattern the current model explains worst, and kept only while the likelihood gain pays for them and
//! each is supported by enough molecules (`min_haplotype_molecules`, `min_haplotype_fraction`).
//!
//! The molecule is the unit (a read pair for Illumina; a single read for long reads), so the same model
//! applies to any read length; the reach of a component is set by the molecules, not assumed.
//!
//! Limits: components never cross a window, so phase beyond `max_span` is not inferred; for long reads
//! `error_rate` is one value for sequencing and library error, so an error that recurs on one
//! background can look like a rare haplotype (short reads learn it per site, which absorbs an error
//! that recurs at one site but not one that recurs with other alleles); frequency intervals are a bootstrap over molecules and ignore uncertainty in the
//! haplotypes themselves.

use crate::haplotype::{self, HaplotypeConfig, ReadCache, Site};
use crate::report::{thousands, Style};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const MISSING: u8 = 2;
const BOOTSTRAP: usize = 100;
/// Long reads: an allele within `MASK_WINDOW` bp of a position where at least `MASK_DELETED` of the reads covering it delete the base is
/// left out. Aligners place the gap of a deletion that most reads of one haplotype carry in more than one way, which writes
/// mismatches (a split of that haplotype into near-copies) on the bases around it.
const MASK_WINDOW: i64 = 10;
/// Tighter mask window around bases deleted by a called PASS deletion (matching `NEAR_INDEL`).
const MASK_CALLED_WINDOW: i64 = 2;
const MASK_DELETED: f64 = 0.25;
/// Shortest PASS deletion kept despite the mask, when no other indel allele is within the window.
const MASK_KEEP_DEL: usize = 3;
/// A long-read haplotype set apart from another by fewer than this many independent events (differing sites within `EVENT_GAP` bp
/// of each other count as one, up to `EVENT_SPAN` bp: a misalignment or read end writes several mismatches at once) must reach `near_copy_floor` of the molecules; below
/// the systematic error of the platform it cannot be told from an error recurring at those sites
/// (`PlatformTuning::near_copy_events`, `near_copy_floor`).
const EVENT_GAP: i64 = 10;
/// An event that has grown past this span from its first differing site ends; the next site starts another. A
/// misalignment smears mismatches over tens of bases, not over hundreds.
const EVENT_SPAN: i64 = 50;

/// Counts independent events over differing sites given in increasing position: single-linkage runs (gaps of at most
/// `EVENT_GAP` bp), each at most `EVENT_SPAN` bp long.
#[derive(Default)]
struct EventCounter {
    n: usize,
    start: i64,
    last: Option<i64>,
}

impl EventCounter {
    fn add(&mut self, p: i64) {
        if self.last.is_none_or(|l| p - l > EVENT_GAP || p - self.start > EVENT_SPAN) {
            self.n += 1;
            self.start = p;
        }
        self.last = Some(p);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FastaMode {
    Sites,
    #[default]
    Consensus,
}

/// What `reconstruct` does with haplotypes that are joins of more frequent ones (chimeras, as PCR
/// template switching makes them).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum ChimeraMode {
    /// Report them, marked in the `mosaic` column.
    #[default]
    Flag,
    /// Return their molecules to the haplotypes they join, by the length of genome each gives them.
    Split,
}

pub struct ReconstructConfig {
    pub reads: HaplotypeConfig,
    /// At most this many haplotypes per linked allele group; `usize::MAX` for no limit.
    pub max_haplotypes: usize,
    /// Chance that a molecule shows the wrong base at an allele it informs (sequencing and library error).
    pub error_rate: f64,
    /// Also write the haplotypes left out of a join (seen in one window, or too like another to carry).
    pub keep_local: bool,
    /// Optional path to write per-read haplotype assignments.
    pub read_assignments: Option<PathBuf>,
    /// Optional path to write reconstructed haplotype sequences in FASTA format.
    pub fasta: Option<PathBuf>,
    /// How the FASTA builds haplotype sequences (`sites` vs `consensus`).
    pub fasta_mode: FastaMode,
    /// What the table at `output` and `fasta` hold: the haplotypes as reconstructed, or with their
    /// mosaics split.
    pub chimeras: ChimeraMode,
    /// Also write the table (and FASTA) with the mosaics split here (`--chimeras both`).
    pub also_split: Option<(PathBuf, Option<PathBuf>)>,
    /// Worker threads (0 or 1 runs single-threaded; deterministic output order).
    pub threads: usize,
}

#[derive(Debug, Default)]
pub struct ReconstructSummary {
    pub sites: usize,
    pub unsupported: usize,
    pub conflicting: usize,
    pub components: usize,
    pub unlinked_sites: usize,
    pub widest: i64,
    pub windows: usize,
    /// Rare haplotypes below 5% seen in one window only, and whether `--keep-local` wrote them.
    pub local: usize,
    pub kept_local: bool,
    /// Alleles left out because reads delete or misplace the bases around them (long reads).
    pub masked: usize,
    /// One- and two-base indels not used for phasing (long reads).
    pub small_indels: usize,
    pub assigned_reads: usize,
    pub unassigned_reads: usize,
    /// Windows whose search for haplotypes stopped at `--max-haplotypes-per-block`, and that limit.
    pub capped: usize,
    pub max_haplotypes: usize,
    /// Each table written: the haplotypes as reconstructed, or with their mosaics split.
    pub tables: Vec<TableSummary>,
}

/// One table `reconstruct` wrote, and its FASTA.
#[derive(Debug, Default)]
pub struct TableSummary {
    /// Whether its mosaics were returned to the haplotypes they copy (`--chimeras split`).
    pub split: bool,
    pub table: PathBuf,
    pub fasta: Option<PathBuf>,
    pub haplotypes: usize,
    /// Fewest and most haplotypes written for one phase block.
    pub per_block: (usize, usize),
    /// Mosaics of more frequent haplotypes (split, or marked in `mosaic`), and their molecules.
    pub mosaics: usize,
    pub mosaic_molecules: f64,
}

/// Distinct molecule patterns over a component's alleles (0 reference, 1 alternate, 2 not informed),
/// also held as bit masks (informed, alternate) so a pattern is compared with a haplotype in a few words.
struct Patterns {
    width: usize,
    words: usize,
    rows: Vec<Vec<u8>>,
    obs: Vec<u64>,
    alt: Vec<u64>,
    seen: Vec<u32>,
    counts: Vec<f64>,
    total: f64,
    /// Median fraction of `total` molecules that inform a site in this component.
    median_site_obs: f64,
    /// Reference position of each site (empty when unknown).
    pos: Vec<i64>,
    /// Groups of site indices sharing one reference position (multi-allelic SNVs); at most one
    /// column in a group may be alternate (`1`) on a haploid haplotype.
    sibling_groups: Vec<Vec<usize>>,
    /// Long reads: sites at which a difference alone does not make a new haplotype: short and
    /// homopolymer indels (`is_noisy_indel`), whose per-read noise splits a haplotype into copies
    /// that differ only there, and the chain alleles a window looks back to. Empty when not marked.
    no_new: Vec<bool>,
}

impl Patterns {
    fn new(width: usize, rows: Vec<Vec<u8>>, counts: Vec<f64>) -> Self {
        let words = width.div_ceil(64).max(1);
        let mut obs = vec![0u64; rows.len() * words];
        let mut alt = vec![0u64; rows.len() * words];
        let mut seen = Vec::with_capacity(rows.len());
        for (i, row) in rows.iter().enumerate() {
            let mut n = 0;
            for (s, &v) in row.iter().enumerate() {
                if v != MISSING {
                    obs[i * words + s / 64] |= 1 << (s % 64);
                    n += 1;
                    if v == 1 {
                        alt[i * words + s / 64] |= 1 << (s % 64);
                    }
                }
            }
            seen.push(n);
        }
        let total: f64 = counts.iter().sum();
        let median_site_obs = if width == 0 || total <= 0.0 {
            1.0
        } else {
            let mut site_cov = vec![0.0f64; width];
            for (row, &c) in rows.iter().zip(&counts) {
                for (s, &v) in row.iter().enumerate() {
                    if v != MISSING {
                        site_cov[s] += c;
                    }
                }
            }
            site_cov.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
            (site_cov[width / 2] / total).max(1e-6)
        };
        Self {
            width,
            words,
            rows,
            obs,
            alt,
            seen,
            counts,
            total,
            median_site_obs,
            pos: Vec::new(),
            sibling_groups: Vec::new(),
            no_new: Vec::new(),
        }
    }
}

#[derive(Clone)]
struct Model {
    /// Long-read fitting: carried haplotypes kept apart, merged by their heavier member (not by OR), and
    /// frequencies weighted by the sites each molecule informs.
    robust: bool,
    haps: Vec<Vec<u8>>,
    pi: Vec<f64>,
    /// The prior mean, and floor, of every site's error rate (`--error-rate`).
    eps: f64,
    /// The error rate at each site, learned with the haplotypes; empty before the first fit, when
    /// every site has `eps`.
    eps_site: Vec<f64>,
    /// Whether fitting learns `eps_site` (only when pruning, never while haplotypes are searched for).
    learn_sites: bool,
    /// For each haplotype, which seeded (carried-over) haplotype it descends from, if any.
    ids: Vec<Option<usize>>,
    /// The seeds' known alleles (2 where unknown); a haplotype that descends from a seed keeps them.
    seed_bits: Vec<Vec<u8>>,
    /// Whether a search for haplotypes stopped at `--max-haplotypes-per-block`.
    at_limit: bool,
}

fn mismatches(row: &[u8], hap: &[u8]) -> (usize, usize) {
    let (mut seen, mut bad) = (0, 0);
    for (&r, &h) in row.iter().zip(hap) {
        if r != MISSING {
            seen += 1;
            bad += usize::from(r != h);
        }
    }
    (seen, bad)
}

/// A haplotype as a bit mask of its alternate alleles.
fn hap_mask(hap: &[u8], words: usize) -> Vec<u64> {
    let mut m = vec![0u64; words];
    for (s, &b) in hap.iter().enumerate() {
        if b == 1 {
            m[s / 64] |= 1 << (s % 64);
        }
    }
    m
}

/// How a molecule's mismatches with a haplotype are priced.
enum Errors {
    /// One error rate everywhere: a molecule costs `seen - bad` matches and `bad` mismatches.
    Uniform { ln_match: f64, ln_miss: f64 },
    /// An error rate per site: `base` is each pattern's log-likelihood were it to match its
    /// haplotype everywhere it is informed, and `delta` what a mismatch at a site adds to that.
    PerSite { base: Vec<f64>, delta: Vec<f64> },
}

/// A model prepared for scoring many patterns: haplotypes as bit masks and the log weights.
struct Scorer {
    masks: Vec<Vec<u64>>,
    ln_pi: Vec<f64>,
    errors: Errors,
}

impl Scorer {
    fn new(model: &Model, data: &Patterns) -> Self {
        let words = data.words;
        let masks = model
            .haps
            .iter()
            .map(|h| {
                let mut m = vec![0u64; words];
                for (s, &b) in h.iter().enumerate() {
                    if b == 1 {
                        m[s / 64] |= 1 << (s % 64);
                    }
                }
                m
            })
            .collect();
        let errors = if model.eps_site.len() == data.width && data.width > 0 {
            let ln_ok: Vec<f64> = model.eps_site.iter().map(|e| (1.0 - e).ln()).collect();
            let delta = model
                .eps_site
                .iter()
                .zip(&ln_ok)
                .map(|(e, ok)| e.ln() - ok)
                .collect();
            let base = (0..data.rows.len())
                .map(|i| {
                    let mut ll = 0.0;
                    for w in 0..words {
                        let mut seen = data.obs[i * words + w];
                        while seen != 0 {
                            ll += ln_ok[w * 64 + seen.trailing_zeros() as usize];
                            seen &= seen - 1;
                        }
                    }
                    ll
                })
                .collect();
            Errors::PerSite { base, delta }
        } else {
            Errors::Uniform {
                ln_match: (1.0 - model.eps).ln(),
                ln_miss: model.eps.ln(),
            }
        };
        Self {
            masks,
            ln_pi: model.pi.iter().map(|p| p.max(1e-300).ln()).collect(),
            errors,
        }
    }

    /// `ln P(pattern i | haplotype)` for a haplotype given as a bit mask.
    fn ln_pattern(&self, data: &Patterns, i: usize, mask: &[u64]) -> f64 {
        let (from, to) = (i * data.words, (i + 1) * data.words);
        let (obs, alt) = (&data.obs[from..to], &data.alt[from..to]);
        match &self.errors {
            Errors::Uniform { ln_match, ln_miss } => {
                let bad: u32 = (0..data.words)
                    .map(|w| ((alt[w] ^ mask[w]) & obs[w]).count_ones())
                    .sum();
                f64::from(data.seen[i] - bad) * ln_match + f64::from(bad) * ln_miss
            }
            Errors::PerSite { base, delta } => {
                let mut ll = base[i];
                for w in 0..data.words {
                    let mut bad = (alt[w] ^ mask[w]) & obs[w];
                    while bad != 0 {
                        ll += delta[w * 64 + bad.trailing_zeros() as usize];
                        bad &= bad - 1;
                    }
                }
                ll
            }
        }
    }

    /// `ln pi_h + ln P(pattern i | h)` for every haplotype.
    fn terms(&self, data: &Patterns, i: usize, out: &mut [f64]) {
        for (h, mask) in self.masks.iter().enumerate() {
            out[h] = self.ln_pi[h] + self.ln_pattern(data, i, mask);
        }
    }
}

fn log_sum_exp(terms: &[f64]) -> f64 {
    let top = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    top + terms.iter().map(|t| (t - top).exp()).sum::<f64>().ln()
}

fn total_loglik(model: &Model, data: &Patterns) -> f64 {
    total_loglik_with_counts(model, data, &data.counts)
}

fn total_loglik_with_counts(model: &Model, data: &Patterns, counts: &[f64]) -> f64 {
    let scorer = Scorer::new(model, data);
    let mut terms = vec![0.0; model.haps.len()];
    counts
        .iter()
        .enumerate()
        .take(data.rows.len())
        .map(|(i, &count)| {
            scorer.terms(data, i, &mut terms);
            count * log_sum_exp(&terms)
        })
        .sum()
}

/// Ensures at most one alternate column is active (`1`) per multi-allelic SNV position (`group`).
fn resolve_siblings(
    hap: &mut [u8],
    groups: &[Vec<usize>],
    votes: Option<&[[f64; 2]]>,
    locked: Option<&[u8]>,
) {
    if groups.is_empty() {
        return;
    }
    for group in groups {
        let ones: Vec<usize> = group.iter().copied().filter(|&s| hap[s] == 1).collect();
        if ones.len() <= 1 {
            continue;
        }
        let best_s = ones
            .iter()
            .copied()
            .find(|&s| locked.is_some_and(|l| l[s] == 1))
            .unwrap_or_else(|| {
                if let Some(v) = votes {
                    *ones
                        .iter()
                        .max_by(|&&a, &&b| {
                            let da = v[a][1] - v[a][0];
                            let db = v[b][1] - v[b][0];
                            da.partial_cmp(&db).unwrap_or(std::cmp::Ordering::Equal)
                        })
                        .expect("non-empty")
                } else {
                    ones[0]
                }
            });
        for &s in group {
            if s != best_s && locked.is_none_or(|l| l[s] != 1) {
                hap[s] = 0;
            }
        }
    }
}

/// One E-step of `fit_with_counts` on `threads` threads: each pattern's responsibilities in
/// parallel over patterns, keeping those the step counts (at least 1e-6) in pattern order; then
/// each haplotype's weight, and its allele votes in parallel over sites. Every weight, vote and
/// the log-likelihood is summed in pattern order as the sequential loop sums it, so the fit is the
/// same at any thread count.
#[allow(clippy::too_many_arguments)]
fn em_step_parallel(
    ln_pi: &[f64],
    ln_pat: &[f64],
    cuts: &[f64],
    data: &Patterns,
    counts: &[f64],
    threads: usize,
    lse_rows: &mut [f64],
    (weight, votes): (&mut [f64], &mut [[f64; 2]]),
    loglik: &mut f64,
) {
    let (k, rows, width) = (weight.len(), lse_rows.len(), data.width);
    let chunk = rows.div_ceil(threads);
    // (pattern, haplotype, responsibility) of every responsibility counted, in pattern order.
    let kept: Vec<Vec<(u32, u32, f64)>> = std::thread::scope(|s| {
        let handles: Vec<_> = lse_rows
            .chunks_mut(chunk)
            .enumerate()
            .map(|(c, lse_c)| {
                s.spawn(move || {
                    let mut terms = vec![0.0; k];
                    let mut out = Vec::new();
                    for (j, lse) in lse_c.iter_mut().enumerate() {
                        let i = c * chunk + j;
                        for h in 0..k {
                            terms[h] = ln_pi[h] + ln_pat[i * k + h];
                        }
                        *lse = log_sum_exp(&terms);
                        for (h, &term) in terms.iter().enumerate() {
                            let d = term - *lse;
                            if d < cuts[i] {
                                continue;
                            }
                            let r = counts[i] * d.exp();
                            if r >= 1e-6 {
                                out.push((i as u32, h as u32, r));
                            }
                        }
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("E-step worker"))
            .collect()
    });
    for (i, lse) in lse_rows.iter().enumerate() {
        *loglik += counts[i] * lse;
    }
    for &(_, h, r) in kept.iter().flatten() {
        weight[h as usize] += r;
    }
    if votes.is_empty() {
        return;
    }
    let kept = &kept;
    let per = width.div_ceil(threads);
    let parts: Vec<(usize, Vec<[f64; 2]>)> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..width)
            .step_by(per)
            .map(|first| {
                s.spawn(move || {
                    let end = (first + per).min(width);
                    let n = end - first;
                    let mut local = vec![[0.0f64; 2]; k * n];
                    let words: Vec<(usize, u64)> = (first / 64..=(end - 1) / 64)
                        .map(|wd| {
                            let lo = first.max(wd * 64) - wd * 64;
                            let hi = end.min(wd * 64 + 64) - wd * 64;
                            let span = if hi - lo == 64 { u64::MAX } else { ((1u64 << (hi - lo)) - 1) << lo };
                            (wd, span)
                        })
                        .collect();
                    for &(i, h, r) in kept.iter().flatten() {
                        let (i, h) = (i as usize, h as usize);
                        let own = &mut local[h * n..(h + 1) * n];
                        for &(wd, span) in &words {
                            let (mut seen, alt) =
                                (data.obs[i * data.words + wd] & span, data.alt[i * data.words + wd]);
                            while seen != 0 {
                                let bit = seen.trailing_zeros() as usize;
                                seen &= seen - 1;
                                own[wd * 64 + bit - first][usize::from((alt >> bit) & 1 == 1)] += r;
                            }
                        }
                    }
                    (first, local)
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("vote worker"))
            .collect()
    });
    for (first, local) in parts {
        let n = local.len() / k;
        for h in 0..k {
            votes[h * width + first..h * width + first + n].copy_from_slice(&local[h * n..(h + 1) * n]);
        }
    }
}

/// Expectation-maximisation from the model's current values; returns the log-likelihood.
/// With `fixed` the haplotypes stay as they are and only the weights are refitted; `eps` is never fitted.
/// Each step is split over `threads` threads when there are enough patterns; the result is the same.
fn fit(model: &mut Model, data: &Patterns, fixed: bool, max_iter: usize, threads: usize) -> f64 {
    fit_with_counts(model, data, &data.counts, data.total, fixed, max_iter, threads)
}

/// Fewest patterns for which an EM step is split across threads.
const PARALLEL_FIT_MIN_ROWS: usize = 4096;

fn fit_with_counts(
    model: &mut Model,
    data: &Patterns,
    counts: &[f64],
    total: f64,
    fixed: bool,
    max_iter: usize,
    threads: usize,
) -> f64 {
    let (k, width) = (model.haps.len(), data.width);
    let rows = data.rows.len().min(counts.len());
    let parallel = threads > 1 && k > 1 && rows >= PARALLEL_FIT_MIN_ROWS;
    let mut previous = f64::NEG_INFINITY;
    let mut terms = vec![0.0; k];
    let mut lse_rows = if parallel { vec![0.0; rows] } else { Vec::new() };
    // `ln P(pattern | haplotype)` for every pattern and haplotype (row-major), kept from step to
    // step for each haplotype that has not changed while the error rates have not either; the
    // values are those the scorer gives, so the fit is the same.
    let mut ln_pat = vec![0.0f64; rows * k];
    let mut scored: Vec<Option<Vec<u8>>> = vec![None; k];
    // A responsibility `count * exp(d)` below 1e-6 is ignored; below each pattern's cut-off for
    // `d` (with a margin far above rounding) it is certainly below, and is not computed.
    let cuts: Vec<f64> = counts[..rows].iter().map(|&c| (1e-6 / c).ln() - 1e-6).collect();
    for _ in 0..max_iter {
        let scorer = Scorer::new(model, data);
        refresh_ln_patterns(&scorer, model, data, rows, &mut scored, &mut ln_pat, threads);
        let mut weight = vec![0.0; k];
        let mut votes = vec![[0.0f64; 2]; if fixed { 0 } else { k * width }];
        let mut loglik = 0.0;
        if parallel {
            em_step_parallel(
                &scorer.ln_pi,
                &ln_pat,
                &cuts,
                data,
                counts,
                threads,
                &mut lse_rows,
                (&mut weight, &mut votes),
                &mut loglik,
            );
        } else {
            for (i, &count) in counts.iter().enumerate().take(rows) {
                for h in 0..k {
                    terms[h] = scorer.ln_pi[h] + ln_pat[i * k + h];
                }
                let lse = log_sum_exp(&terms);
                loglik += count * lse;
                for h in 0..k {
                    let d = terms[h] - lse;
                    if d < cuts[i] {
                        continue;
                    }
                    let r = count * d.exp();
                    if r < 1e-6 {
                        continue;
                    }
                    weight[h] += r;
                    if !fixed {
                        for w in 0..data.words {
                            let (mut seen, alt) =
                                (data.obs[i * data.words + w], data.alt[i * data.words + w]);
                            while seen != 0 {
                                let bit = seen.trailing_zeros() as usize;
                                seen &= seen - 1;
                                votes[h * width + w * 64 + bit]
                                    [usize::from((alt >> bit) & 1 == 1)] += r;
                            }
                        }
                    }
                }
            }
        }
        for h in 0..k {
            model.pi[h] = (weight[h] / total).max(1e-12);
            if !fixed {
                let locked = model.ids[h].map(|j| model.seed_bits[j].as_slice());
                for (s, (bit, &[w0, w1])) in model.haps[h]
                    .iter_mut()
                    .zip(&votes[h * width..(h + 1) * width])
                    .enumerate()
                {
                    match locked.map(|l| l[s]) {
                        Some(known) if known != MISSING => *bit = known,
                        _ if w1 > w0 => *bit = 1,
                        _ if w0 > w1 => *bit = 0,
                        _ => {}
                    }
                }
                resolve_siblings(
                    &mut model.haps[h],
                    &data.sibling_groups,
                    Some(&votes[h * width..(h + 1) * width]),
                    locked,
                );
            }
        }
        if !fixed && model.learn_sites {
            // Each site's error rate: the molecules that show a base other than their haplotype's
            // there, with a prior of one error in `1 / eps` molecules, never below `eps` (the
            // rate allowed everywhere). A site whose minor allele does not travel with other
            // alleles is then explained by error, not by a haplotype of its own.
            let eps0 = model.eps;
            let ceiling = eps0.max(0.5);
            model.eps_site = (0..width)
                .map(|s| {
                    let (mut bad, mut seen) = (0.0, 0.0);
                    for h in 0..k {
                        let [w0, w1] = votes[h * width + s];
                        seen += w0 + w1;
                        bad += match model.haps[h][s] {
                            1 => w0,
                            0 => w1,
                            _ => 0.0,
                        };
                    }
                    ((bad + 1.0) / (seen + 1.0 / eps0)).max(eps0).min(ceiling)
                })
                .collect();
            // New error rates: every haplotype's scores are out of date.
            scored.iter_mut().for_each(|h| *h = None);
        }
        let norm: f64 = model.pi.iter().sum();
        model.pi.iter_mut().for_each(|p| *p /= norm);
        if (loglik - previous).abs() < 1e-3 {
            break;
        }
        previous = loglik;
    }
    // Each pass scores the model before its own update; the one returned is the fitted one
    // (as `total_loglik_with_counts` scores it, from the kept scores).
    let scorer = Scorer::new(model, data);
    refresh_ln_patterns(&scorer, model, data, rows, &mut scored, &mut ln_pat, threads);
    counts
        .iter()
        .enumerate()
        .take(rows)
        .map(|(i, &count)| {
            for h in 0..k {
                terms[h] = scorer.ln_pi[h] + ln_pat[i * k + h];
            }
            count * log_sum_exp(&terms)
        })
        .sum()
}

/// Recomputes the columns of `ln_pat` (`rows` x haplotypes, row-major) of the haplotypes that
/// differ from the one each column was scored for (`scored`), on `threads` threads when there are
/// enough patterns; each value is `scorer.ln_pattern`, whichever thread computes it.
fn refresh_ln_patterns(
    scorer: &Scorer,
    model: &Model,
    data: &Patterns,
    rows: usize,
    scored: &mut [Option<Vec<u8>>],
    ln_pat: &mut [f64],
    threads: usize,
) {
    let k = model.haps.len();
    let stale: Vec<usize> = (0..k)
        .filter(|&h| scored[h].as_deref() != Some(model.haps[h].as_slice()))
        .collect();
    if stale.is_empty() {
        return;
    }
    let fill = |first: usize, block: &mut [f64]| {
        for (j, row) in block.chunks_mut(k).enumerate() {
            for &h in &stale {
                row[h] = scorer.ln_pattern(data, first + j, &scorer.masks[h]);
            }
        }
    };
    if threads > 1 && rows >= PARALLEL_FIT_MIN_ROWS {
        let chunk = rows.div_ceil(threads);
        std::thread::scope(|s| {
            for (c, block) in ln_pat[..rows * k].chunks_mut(chunk * k).enumerate() {
                let fill = &fill;
                s.spawn(move || fill(c * chunk, block));
            }
        });
    } else {
        fill(0, &mut ln_pat[..rows * k]);
    }
    for &h in &stale {
        scored[h] = Some(model.haps[h].clone());
    }
}

fn majority_haplotype(data: &Patterns) -> Vec<u8> {
    let mut votes: Vec<[f64; 2]> = Vec::with_capacity(data.width);
    let mut hap: Vec<u8> = (0..data.width)
        .map(|s| {
            let (mut w0, mut w1) = (0.0, 0.0);
            for (row, &c) in data.rows.iter().zip(&data.counts) {
                match row[s] {
                    0 => w0 += c,
                    1 => w1 += c,
                    _ => {}
                }
            }
            votes.push([w0, w1]);
            u8::from(w1 > w0)
        })
        .collect();
    resolve_siblings(&mut hap, &data.sibling_groups, Some(&votes), None);
    hap
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// Smallest pairwise difference among the haplotypes (0 if two are identical).
/// Independent events by which two haplotypes differ, as counted by [`EventCounter`].
fn events(a: &[u8], b: &[u8], pos: &[i64]) -> usize {
    let differing = || {
        a.iter()
            .zip(b)
            .enumerate()
            .filter(|(_, (x, y))| x != y)
            .map(|(s, _)| s)
    };
    if pos.len() != a.len() {
        return differing().count();
    }
    let mut event = EventCounter::default();
    for s in differing() {
        event.add(pos[s]);
    }
    event.n
}

/// Independent events by which `a` and `b` differ on sites not marked `no_new`.
fn events_clean(a: &[u8], b: &[u8], pos: &[i64], no_new: &[bool]) -> usize {
    if no_new.len() != a.len() {
        return events(a, b, pos);
    }
    let mut event = EventCounter::default();
    for (s, (&x, &y)) in a.iter().zip(b).enumerate() {
        if x == y || no_new[s] {
            continue;
        }
        event.add(pos.get(s).copied().unwrap_or(s as i64 * (EVENT_GAP + 1)));
    }
    event.n
}

/// Whether `a` and `b` differ, and every event by which they do (differing sites within
/// `EVENT_GAP` bp of each other at positions `pos`) includes a site marked in `marked`: an indel can
/// also be written as a substitution beside it. False when nothing is marked.
fn differs_only_at(a: &[u8], b: &[u8], marked: &[bool], pos: &[i64]) -> bool {
    if marked.len() != a.len() || pos.len() != a.len() || a == b {
        return false;
    }
    let differing: Vec<usize> = (0..a.len()).filter(|&s| a[s] != b[s]).collect();
    let mut event_marked = false;
    for (k, &s) in differing.iter().enumerate() {
        if k > 0 && pos[s] - pos[differing[k - 1]] > EVENT_GAP {
            if !event_marked {
                return false;
            }
            event_marked = false;
        }
        event_marked |= marked[s];
    }
    event_marked
}

/// Long reads: a 2-bp indel is clean enough to phase when the VCF carries minorcall's
/// sample-measured error metrics showing low class error (`IEQ >= 25.0`), low other-allele noise
/// (`OD/DP <= 0.15`), and no homopolymer run of 3+ bases (`HRUN <= 2`). One-base indels remain
/// excluded from phasing and are resolved in the consensus FASTA.
const CLEAN_PHASE_MIN_IEQ: f64 = 25.0;
const CLEAN_PHASE_MAX_OD_FRAC: f64 = 0.15;
const CLEAN_PHASE_MAX_HRUN: usize = 2;

fn is_clean_small_indel(site: &Site) -> bool {
    site.kind != haplotype::Kind::Snv
        && site.event.1.len() == 2
        && site.ieq.is_some_and(|q| q >= CLEAN_PHASE_MIN_IEQ)
        && site.od_frac.is_some_and(|f| f <= CLEAN_PHASE_MAX_OD_FRAC)
        && site.hrun.is_some_and(|h| h <= CLEAN_PHASE_MAX_HRUN)
}

/// An insertion or deletion of one or two bases (unless clean on sample metrics), of one
/// base repeated (a homopolymer's length), or with high other-allele noise (`OD/DP > 0.20`,
/// characteristic of hypervariable multi-alignment indel bubbles).
fn is_noisy_indel(site: &Site) -> bool {
    if site.kind == haplotype::Kind::Snv || is_clean_small_indel(site) {
        return false;
    }
    if site.od_frac.is_some_and(|f| f > 0.20) {
        return true;
    }
    let (long, short) = if site.reference.len() > site.alt.len() {
        (&site.reference, &site.alt)
    } else {
        (&site.alt, &site.reference)
    };
    let change = &long[short.len().min(long.len())..];
    !change.is_empty() && (change.len() <= 2 || change.iter().all(|&b| b == change[0]))
}

fn closest_pair(haps: &[Vec<u8>]) -> usize {
    let mut best = usize::MAX;
    for a in 0..haps.len() {
        for b in a + 1..haps.len() {
            best = best.min(hamming(&haps[a], &haps[b]));
        }
    }
    best
}

/// Fills the alleles a pattern does not inform with what the molecules that agree with it show there,
/// round by round as the known stretch grows; `fallback` supplies any that no molecule reaches.
/// When `others` is non-empty, only molecules that cover at least one already-known site
/// distinguishing `known` from each conflicting vector in `others` may vote, preventing abundant
/// haplotypes from hijacking extension across shared stretches.
fn complete(row: &[u8], data: &Patterns, others: &[Vec<u8>], fallback: &[u8]) -> Vec<u8> {
    let mut known: Vec<u8> = row.to_vec();
    resolve_siblings(&mut known, &data.sibling_groups, None, None);
    loop {
        let informed = known.iter().filter(|&&s| s != MISSING).count();
        let need = informed.min(3);
        let other_diffs: Vec<Vec<usize>> = others
            .iter()
            .filter_map(|o| {
                let cols: Vec<usize> = (0..data.width)
                    .filter(|&s| known[s] != MISSING && o[s] != MISSING && known[s] != o[s])
                    .collect();
                (!cols.is_empty()).then_some(cols)
            })
            .collect();
        let mut votes = vec![[0.0f64; 2]; data.width];
        for (r, &count) in data.rows.iter().zip(&data.counts) {
            let (mut shared, mut agree) = (0usize, true);
            for (&x, &k) in r.iter().zip(&known) {
                if x != MISSING && k != MISSING {
                    shared += 1;
                    if x != k {
                        agree = false;
                        break;
                    }
                }
            }
            if agree && shared >= need {
                if !other_diffs
                    .iter()
                    .all(|cols| cols.iter().any(|&s| r[s] != MISSING))
                {
                    continue;
                }
                for (s, &x) in r.iter().enumerate() {
                    if x != MISSING && known[s] == MISSING {
                        votes[s][usize::from(x)] += count;
                    }
                }
            }
        }
        let locked_before = (!data.sibling_groups.is_empty()).then(|| known.clone());
        let mut grew = false;
        for (s, v) in votes.iter().enumerate() {
            if known[s] == MISSING && v[0] + v[1] > 0.0 {
                known[s] = u8::from(v[1] > v[0]);
                grew = true;
            }
        }
        if let Some(ref locked) = locked_before {
            resolve_siblings(&mut known, &data.sibling_groups, Some(&votes), Some(locked));
        }
        if !grew {
            break;
        }
    }
    let locked_before = (!data.sibling_groups.is_empty()).then(|| known.clone());
    let mut completed: Vec<u8> = known
        .iter()
        .zip(fallback)
        .map(|(&k, &f)| if k == MISSING { f } else { k })
        .collect();
    if let Some(ref locked) = locked_before {
        resolve_siblings(&mut completed, &data.sibling_groups, None, Some(locked));
    }
    completed
}

/// Merges two haplotypes into one (alternate wherever either has it, or from the higher-weight
/// haplotype on long reads) while the loss in likelihood is less than what keeping them apart is
/// worth: a split of one real haplotype, which happens when few molecules span both halves, fits
/// worse than the whole.
#[cfg_attr(not(test), allow(dead_code))]
fn merge_pairs(model: &mut Model, loglik: &mut f64, data: &Patterns) {
    merge_pairs_with_threads(model, loglik, data, 1);
}

fn merge_pairs_with_threads(
    model: &mut Model,
    loglik: &mut f64,
    data: &Patterns,
    threads: usize,
) {
    let ln_n = data.total.max(2.0).ln();
    loop {
        // Rank the pairs by the likelihood of the merged model before refitting it, and refit only
        // the most promising few. A merge changes a pattern's likelihood only through the two
        // haplotypes it joins, so every pair is ranked from each pattern's current posteriors (one
        // scoring of the model, not one per pair); the pairs that rounding could place among the
        // best three are then scored in full, so the three are those a full scoring of every pair
        // would pick.
        let k = model.haps.len();
        let rows = data.rows.len();
        let scorer = Scorer::new(model, data);
        let mut row_ll = vec![0.0f64; rows];
        let mut post = vec![0.0f64; rows * k];
        let mut terms = vec![0.0f64; k];
        let (mut current, mut magnitude) = (0.0f64, 0.0f64);
        for i in 0..rows {
            scorer.terms(data, i, &mut terms);
            let l = log_sum_exp(&terms);
            row_ll[i] = l;
            for (p, t) in post[i * k..(i + 1) * k].iter_mut().zip(&terms) {
                *p = (t - l).exp();
            }
            current += data.counts[i] * l;
            magnitude += (data.counts[i] * l).abs() + data.counts[i];
        }
        let mut cand_terms = vec![0.0f64; k];
        // (lower bound, upper bound, a, b, merged haplotype) of each pair's ranking score.
        let mut ranked: Vec<(f64, f64, usize, usize, Vec<u8>)> = Vec::new();
        for a in 0..k {
            for b in a + 1..k {
                // Two haplotypes carried from earlier windows were told apart there; a window that cannot tell them apart
                // does not make them one.
                if model.robust && model.ids[a].is_some() && model.ids[b].is_some() {
                    continue;
                }
                let apart = hamming(&model.haps[a], &model.haps[b]);
                let merged: Vec<u8> = if model.robust {
                    if model.pi[a] >= model.pi[b] {
                        model.haps[a].clone()
                    } else {
                        model.haps[b].clone()
                    }
                } else {
                    let mut v: Vec<u8> = model.haps[a]
                        .iter()
                        .zip(&model.haps[b])
                        .map(|(x, y)| x | y)
                        .collect();
                    if !data.sibling_groups.is_empty() {
                        let dom = if model.pi[a] >= model.pi[b] {
                            &model.haps[a]
                        } else {
                            &model.haps[b]
                        };
                        resolve_siblings(&mut v, &data.sibling_groups, None, Some(dom));
                    }
                    v
                };
                let ln_merged_pi = (model.pi[a] + model.pi[b]).max(1e-300).ln();
                let mask = hap_mask(&merged, data.words);
                let dom = if model.pi[a] >= model.pi[b] { a } else { b };
                // The merged haplotype is often the more frequent one, whose posteriors are known.
                let dom_scale = (merged == model.haps[dom]).then(|| (ln_merged_pi - scorer.ln_pi[dom]).exp());
                let (mut gain, mut spread) = (0.0f64, 0.0f64);
                for i in 0..rows {
                    let row = &post[i * k..(i + 1) * k];
                    let (wa, wb) = (row[a], row[b]);
                    let wm = match dom_scale {
                        Some(scale) => row[dom] * scale,
                        None => (ln_merged_pi + scorer.ln_pattern(data, i, &mask) - row_ll[i]).exp(),
                    };
                    let delta = if wa + wb <= 0.5 {
                        let x = wm - wa - wb;
                        if x.abs() < 1e-12 { x } else { x.ln_1p() }
                    } else {
                        // The pair holds most of this pattern: sum the others' posteriors directly.
                        let rest: f64 = row
                            .iter()
                            .enumerate()
                            .filter(|&(h, _)| h != a && h != b)
                            .map(|(_, &w)| w)
                            .sum();
                        if rest + wm > 1e-250 {
                            (rest + wm).ln()
                        } else {
                            scorer.terms(data, i, &mut terms);
                            let mut n = 0;
                            for h in (0..k).filter(|&h| h != b) {
                                cand_terms[n] = if h == a {
                                    ln_merged_pi + scorer.ln_pattern(data, i, &mask)
                                } else {
                                    terms[h]
                                };
                                n += 1;
                            }
                            log_sum_exp(&cand_terms[..n]) - row_ll[i]
                        }
                    };
                    gain += data.counts[i] * delta;
                    spread += (data.counts[i] * delta).abs();
                }
                let rough = current + gain + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
                // Rounding of this sum and of the full scoring's, with room to spare.
                let err = 8.0 * (rows + k) as f64 * f64::EPSILON * (magnitude + spread) + 1e-9;
                ranked.push((rough - err, rough + err, a, b, merged));
            }
        }
        let mut lows: Vec<f64> = ranked.iter().map(|r| r.0).collect();
        lows.sort_by(|x, y| y.partial_cmp(x).expect("finite"));
        let bar = lows.get(2).copied().unwrap_or(f64::NEG_INFINITY);
        let mut pairs: Vec<(f64, usize, usize, Model)> = ranked
            .into_iter()
            .filter(|r| r.1 >= bar)
            .map(|(_, _, a, b, merged)| {
                let apart = hamming(&model.haps[a], &model.haps[b]);
                let mut candidate = model.clone();
                candidate.haps[a] = merged;
                candidate.pi[a] = model.pi[a] + model.pi[b];
                candidate.ids[a] = model.ids[a].or(model.ids[b]);
                candidate.haps.remove(b);
                candidate.pi.remove(b);
                candidate.ids.remove(b);
                let rough =
                    total_loglik(&candidate, data) + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
                (rough, a, b, candidate)
            })
            .collect();
        pairs.sort_by(|x, y| y.0.partial_cmp(&x.0).expect("finite"));
        let mut top: Vec<(usize, usize, Model)> = pairs
            .into_iter()
            .take(3)
            .map(|(_, a, b, candidate)| (a, b, candidate))
            .collect();
        let cur_ll = *loglik;
        let model_haps = &model.haps;
        let eval_cand = |a: usize,
                         b: usize,
                         mut candidate: Model,
                         fit_threads: usize|
         -> Option<(f64, Model)> {
            let apart = hamming(&model_haps[a], &model_haps[b]);
            let ll = fit(&mut candidate, data, false, 200, fit_threads);
            let margin = ll + 0.5 * (1 + apart) as f64 * ln_n - cur_ll;
            (closest_pair(&candidate.haps) > 0 && margin > 0.0).then_some((margin, candidate))
        };
        let mut best: Option<(f64, Model)> = None;
        if threads > 1 && top.len() >= 2 && data.rows.len() >= 64 {
            let n_workers = threads.min(top.len());
            let chunk_size = top.len().div_ceil(n_workers);
            let mut chunks: Vec<Vec<(usize, usize, Model)>> = Vec::with_capacity(n_workers);
            while !top.is_empty() {
                let take = top.len().min(chunk_size);
                let rest = top.split_off(take);
                chunks.push(top);
                top = rest;
            }
            let eval_ref = &eval_cand;
            let chunk_bests: Vec<Option<(f64, Model)>> = std::thread::scope(|s| {
                let handles: Vec<_> = chunks
                    .into_iter()
                    .map(|chunk| {
                        s.spawn(move || {
                            let mut local_best: Option<(f64, Model)> = None;
                            for (a, b, candidate) in chunk {
                                if let Some((margin, candidate)) = eval_ref(a, b, candidate, 1) {
                                    if local_best.as_ref().is_none_or(|(m, _)| margin > *m) {
                                        local_best = Some((margin, candidate));
                                    }
                                }
                            }
                            local_best
                        })
                    })
                    .collect();
                handles
                    .into_iter()
                    .map(|h| h.join().expect("merge_pairs worker"))
                    .collect()
            });
            for (margin, candidate) in chunk_bests.into_iter().flatten() {
                if best.as_ref().is_none_or(|(m, _)| margin > *m) {
                    best = Some((margin, candidate));
                }
            }
        } else {
            for (a, b, candidate) in top {
                if let Some((margin, candidate)) = eval_cand(a, b, candidate, threads) {
                    if best.as_ref().is_none_or(|(m, _)| margin > *m) {
                        best = Some((margin, candidate));
                    }
                }
            }
        }
        match best {
            Some((_, candidate)) => {
                *model = candidate;
                *loglik = total_loglik(model, data);
            }
            None => break,
        }
    }
}

/// Short reads: drops each haplotype whose molecules the others explain, with an error rate learned
/// for every site, at a cost under the haplotype's price (the one that admitted it). Searching for
/// haplotypes with a rate per site lost real rare ones (it takes their alleles for errors before any
/// haplotype carries them); judging the finished set with it removes the ones that only stand for an
/// error that recurs at one site, whatever its frequency. Seeded haplotypes stay: a chain owns them.
fn prune_site_errors(model: &mut Model, loglik: &mut f64, data: &Patterns, ln_n: f64, threads: usize) {
    let mut full = model.clone();
    full.learn_sites = true;
    let mut ll_full = fit(&mut full, data, false, 200, threads);
    while full.haps.len() > 1 {
        let k = full.haps.len();
        let mut best: Option<(f64, Model, f64)> = None;
        for h in 0..k {
            if full.ids[h].is_some() {
                continue;
            }
            let nearest = (0..k)
                .filter(|&o| o != h)
                .map(|o| hamming(&full.haps[h], &full.haps[o]))
                .min()
                .unwrap_or(usize::MAX);
            let price = 0.5 * (1 + nearest) as f64 * ln_n;
            let mut without = full.clone();
            without.haps.remove(h);
            without.pi.remove(h);
            without.ids.remove(h);
            let norm: f64 = without.pi.iter().sum();
            without.pi.iter_mut().for_each(|p| *p /= norm);
            let ll = fit(&mut without, data, false, 200, threads);
            let margin = ll_full - ll - price;
            if margin <= 0.0 && best.as_ref().is_none_or(|b| margin < b.0) {
                best = Some((margin, without, ll));
            }
        }
        let Some((_, m, ll)) = best else {
            break;
        };
        full = m;
        ll_full = ll;
    }
    *model = full;
    *loglik = ll_full;
}

/// Minimum breakpoints to assemble `cand` from alternating segments of `a` and `b`, or `None` if
/// `cand` has a private allele (matching neither `a` nor `b` where `a == b`) or requires 0 switches.
fn recombination_switches(cand: &[u8], a: &[u8], b: &[u8]) -> Option<usize> {
    const INF: usize = usize::MAX / 4;
    let (mut da, mut db) = (0usize, 0usize);
    let mut started = false;
    for ((&c, &x), &y) in cand.iter().zip(a).zip(b) {
        if x == y {
            if c != x {
                return None;
            }
            continue;
        }
        if !started {
            da = if c == x { 0 } else { INF };
            db = if c == y { 0 } else { INF };
            started = true;
        } else {
            let nda = if c == x { da.min(db + 1) } else { INF };
            let ndb = if c == y { db.min(da + 1) } else { INF };
            da = nda;
            db = ndb;
        }
    }
    let m = da.min(db);
    (started && m > 0 && m < INF).then_some(m)
}

/// Short reads: prunes PCR-recombination chimeras when a window exhibits a chimera shower.
/// Parent pairs `(p, q)` are visited in descending Hamming distance (so extremal true parents
/// precede any narrower chimeras inside their recombination hull). A pair separated by at least
/// `MIN_SHOWER_HAMMING` sites that generates `>= 2` distinct 1-breakpoint recombinants (multiple
/// breakpoints or reciprocal `p|q` and `q|p`, each lighter than `max(pi[p], pi[q])`) confirms PCR
/// recombination and drops all 1- and 2-breakpoint recombinants inside its hull; once confirmed,
/// residual 1-breakpoint recombinants of two heavier undropped parents are also removed, and
/// parent frequencies are refitted with fixed haplotypes. A clean biological sample with at most
/// one true recombinant triggers zero pruning.
fn prune_pcr_chimeras(model: &mut Model, loglik: &mut f64, data: &Patterns, threads: usize) {
    const MIN_SHOWER_HAMMING: usize = 4;
    const MIN_PAIR_HAMMING: usize = 3;
    let mut shower_seen = false;
    loop {
        let k = model.haps.len();
        if k < 4 {
            break;
        }
        let mut pairs: Vec<(usize, f64, usize, usize)> = Vec::new();
        for p in 0..k {
            for q in (p + 1)..k {
                let d = hamming(&model.haps[p], &model.haps[q]);
                if d >= MIN_SHOWER_HAMMING {
                    pairs.push((d, model.pi[p] + model.pi[q], p, q));
                }
            }
        }
        pairs.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.partial_cmp(&a.1).expect("finite"))
        });
        let mut drop = vec![false; k];
        for &(_, _, p, q) in &pairs {
            if drop[p] || drop[q] {
                continue;
            }
            let max_parent = model.pi[p].max(model.pi[q]);
            let mut r1 = Vec::new();
            let mut r2 = Vec::new();
            for (c, &dropped) in drop.iter().enumerate() {
                if c == p
                    || c == q
                    || dropped
                    || model.ids[c].is_some()
                    || model.pi[c] >= max_parent
                {
                    continue;
                }
                match recombination_switches(&model.haps[c], &model.haps[p], &model.haps[q]) {
                    Some(1) => r1.push(c),
                    Some(2) => r2.push(c),
                    _ => {}
                }
            }
            if r1.len() >= 2 {
                shower_seen = true;
                for c in r1.into_iter().chain(r2) {
                    drop[c] = true;
                }
            }
        }
        if shower_seen {
            for c in 0..k {
                if drop[c] || model.ids[c].is_some() {
                    continue;
                }
                'parents: for p in 0..k {
                    if p == c || drop[p] || model.pi[p] <= model.pi[c] {
                        continue;
                    }
                    for q in (p + 1)..k {
                        if q == c
                            || drop[q]
                            || model.pi[q] <= model.pi[c]
                            || hamming(&model.haps[p], &model.haps[q]) < MIN_PAIR_HAMMING
                        {
                            continue;
                        }
                        if recombination_switches(&model.haps[c], &model.haps[p], &model.haps[q])
                            == Some(1)
                        {
                            drop[c] = true;
                            break 'parents;
                        }
                    }
                }
            }
        }
        if !drop.iter().any(|&d| d) || drop.iter().filter(|&&d| !d).count() < 2 {
            break;
        }
        let mut idx = 0;
        model.haps.retain(|_| {
            let keep = !drop[idx];
            idx += 1;
            keep
        });
        idx = 0;
        model.pi.retain(|_| {
            let keep = !drop[idx];
            idx += 1;
            keep
        });
        idx = 0;
        model.ids.retain(|_| {
            let keep = !drop[idx];
            idx += 1;
            keep
        });
        let norm: f64 = model.pi.iter().sum();
        if norm > 0.0 {
            model.pi.iter_mut().for_each(|p| *p /= norm);
        }
        *loglik = fit(model, data, true, 200, threads);
    }
}

/// Long reads: a haplotype separated from every other by at least this many independent distant
/// events and carrying at least `ULTRA_RARE_MIN_PRIVATE` independent private alleles (absent from
/// all other haplotypes) can use the lower-frequency route below `min_haplotype_fraction`, down
/// to `ULTRA_RARE_FLOOR`, with at least `ULTRA_RARE_MIN_MOLECULES` molecules and full BIC.
/// The ordinary support route remains available at the configured frequency floor.
const ULTRA_RARE_MIN_EVENTS: usize = 4;
const ULTRA_RARE_MIN_PRIVATE: usize = 3;
const ULTRA_RARE_MIN_MOLECULES: usize = 10;
const ULTRA_RARE_FLOOR: f64 = 0.0002;

fn count_private_events(hap: &[u8], others: &[&[u8]], data: &Patterns) -> usize {
    let mut event = EventCounter::default();
    for (s, &bit) in hap.iter().enumerate() {
        if data.no_new.get(s).copied().unwrap_or(false) {
            continue;
        }
        if others.iter().all(|h| h[s] != bit) {
            event.add(data.pos.get(s).copied().unwrap_or(s as i64 * (EVENT_GAP + 1)));
        }
    }
    event.n
}

fn is_distinct_multi_private(hap: &[u8], others: &[&[u8]], data: &Patterns) -> bool {
    if others.is_empty() {
        return false;
    }
    let min_events = others
        .iter()
        .map(|h| events(hap, h, &data.pos))
        .min()
        .unwrap_or(0);
    min_events >= ULTRA_RARE_MIN_EVENTS
        && count_private_events(hap, others, data) >= ULTRA_RARE_MIN_PRIVATE
}

enum AdmitOutcome {
    Accepted(Model, f64),
    /// Rejected as a duplicate: a lower-ranked distinct candidate may still be admissible.
    Skip,
    /// Rejected for failing support, near-copy guard, or likelihood price: stop searching.
    Stop,
}

/// The model with `hap` added at weight `share` (refitted), when it is admitted: distinct from the
/// others, not a long-read near-copy, every haplotype still supported, and a log-likelihood gain
/// that pays the price of the alleles that set it apart from its nearest relative.
fn admit(
    model: &Model,
    loglik: f64,
    hap: &[u8],
    share: f64,
    data: &Patterns,
    cfg: &ReconstructConfig,
    threads: usize,
) -> AdmitOutcome {
    let ln_n = data.total.max(2.0).ln();
    let mut candidate = model.clone();
    candidate.pi.iter_mut().for_each(|p| *p *= 1.0 - share);
    candidate.haps.push(hap.to_vec());
    candidate.pi.push(share);
    candidate.ids.push(None);
    let candidate_loglik = fit(&mut candidate, data, false, 200, threads);
    let last_idx = candidate.haps.len() - 1;
    let new = &candidate.haps[last_idx];
    let others = &candidate.haps[..last_idx];
    // Alleles that set it apart from its nearest relative.
    let nearest = others.iter().map(|h| hamming(new, h)).min().unwrap_or(usize::MAX);
    if closest_pair(&candidate.haps) == 0 || nearest == 0 {
        return AdmitOutcome::Skip;
    }
    let ultra_eligible: Vec<bool> = (0..candidate.haps.len())
        .map(|idx| {
            if !cfg.reads.long_reads {
                return false;
            }
            let others: Vec<&[u8]> = candidate
                .haps
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != idx)
                .map(|(_, h)| h.as_slice())
                .collect();
            is_distinct_multi_private(&candidate.haps[idx], &others, data)
        })
        .collect();
    // The lower-frequency exception supplements the ordinary route. More private evidence
    // must not raise its molecule requirement for an otherwise ordinary low-AF haplotype.
    let meets_support = |idx: usize, p: f64| {
        let ordinary = p * data.total >= cfg.reads.min_haplotype_molecules as f64
            && p >= cfg.reads.min_haplotype_fraction;
        ordinary
            || (ultra_eligible[idx]
                && p * data.total
                    >= cfg
                        .reads
                        .min_haplotype_molecules
                        .max(ULTRA_RARE_MIN_MOLECULES) as f64
                && p >= cfg.reads.min_haplotype_fraction.min(ULTRA_RARE_FLOOR))
    };
    let supported = candidate
        .pi
        .iter()
        .enumerate()
        .all(|(idx, &p)| meets_support(idx, p));
    // Long reads: measure support over molecules that actually cover at least one site
    // distinguishing `new` from each close relative, so a tiny low-coverage tail overhang cannot
    // extrapolate a small local difference into a high global weight.
    let new_pi = candidate.pi[last_idx];

    let obs_frac_diff = |other: &[u8]| -> f64 {
        let mut diff_mask = vec![0u64; data.words];
        for (s, (&a, &b)) in new.iter().zip(other).enumerate() {
            if a != b {
                diff_mask[s / 64] |= 1 << (s % 64);
            }
        }
        let mut covered = 0.0f64;
        for (i, &count) in data.counts.iter().enumerate().take(data.rows.len()) {
            let base = i * data.words;
            if (0..data.words).any(|w| (data.obs[base + w] & diff_mask[w]) != 0) {
                covered += count;
            }
        }
        if data.total > 0.0 {
            covered / data.total
        } else {
            0.0
        }
    };
    let only_no_new = cfg.reads.long_reads
        && others
            .iter()
            .any(|h| differs_only_at(new, h, &data.no_new, &data.pos));
    let eff_supported = !cfg.reads.long_reads
        || others.iter().all(|h| {
            let rel_cov = (obs_frac_diff(h) / data.median_site_obs).min(1.0);
            let eff_pi = new_pi * rel_cov;
            meets_support(last_idx, eff_pi)
        });
    let has_private = cfg.reads.long_reads
        && (0..new.len()).any(|s| {
            !data.no_new.get(s).copied().unwrap_or(false)
                && new[s] == 1
                && others.iter().all(|h| h[s] == 0)
        });
    let close_copy = cfg.reads.long_reads
        && others.iter().any(|h| {
            let rel_cov = (obs_frac_diff(h) / data.median_site_obs).min(1.0);
            let eff_pi = new_pi * rel_cov;
            // A 2-event haplotype carrying a private allele absent from every existing haplotype
            // cannot be a chimera/recombinant of existing haplotypes.
            let req_events = if has_private {
                cfg.reads.tuning.near_copy_events.min(2)
            } else {
                cfg.reads.tuning.near_copy_events
            };
            events_clean(new, h, &data.pos, &data.no_new) < req_events
                && eff_pi < cfg.reads.tuning.near_copy_floor
        });
    // A haplotype costs its weight and those alleles.
    let price = 0.5 * (1 + nearest) as f64 * ln_n;
    if !supported || !eff_supported || candidate_loglik - loglik <= price || only_no_new || close_copy {
        return AdmitOutcome::Stop;
    }
    AdmitOutcome::Accepted(candidate, candidate_loglik)
}

/// Alleles the haplotypes do not account for. A molecule assigned to a haplotype carrying the
/// opposite allele at a site should disagree only at `model.eps`; an excess of unexplained
/// carriers (of either ALT or REF, handling references divergent from the major strain) marks a
/// missed haplotype. For each top unexplained `(site, allele)` pair, both a single-allele flip on
/// the best-fitting existing haplotype and the unexplained-carrier consensus are tried.
fn rescue_alleles(
    model: &mut Model,
    loglik: &mut f64,
    data: &Patterns,
    cfg: &ReconstructConfig,
    threads: usize,
) {
    const TRIED: usize = 8;
    while model.haps.len() < cfg.max_haplotypes {
        let k = model.haps.len();
        let scorer = Scorer::new(model, data);
        let hap_has_1: Vec<Vec<usize>> = (0..data.width)
            .map(|s| (0..k).filter(|&h| model.haps[h][s] == 1).collect())
            .collect();
        let mut resp_all = vec![0.0f64; data.rows.len() * k];
        let mut terms = vec![0.0f64; k];
        let mut assigned_0 = vec![0.0f64; data.width];
        let mut assigned_1 = vec![0.0f64; data.width];
        let mut unexplained_1 = vec![0.0f64; data.width];
        let mut unexplained_0 = vec![0.0f64; data.width];
        for (i, &count) in data.counts.iter().enumerate().take(data.rows.len()) {
            scorer.terms(data, i, &mut terms);
            let lse = log_sum_exp(&terms);
            let resp = &mut resp_all[i * k..(i + 1) * k];
            for h in 0..k {
                resp[h] = (terms[h] - lse).exp();
            }
            for w in 0..data.words {
                let (mut obs, alt) = (data.obs[i * data.words + w], data.alt[i * data.words + w]);
                while obs != 0 {
                    let bit = obs.trailing_zeros() as usize;
                    obs &= obs - 1;
                    let s = w * 64 + bit;
                    let r1: f64 = hap_has_1[s].iter().map(|&h| resp[h]).sum();
                    let r0 = (1.0 - r1).max(0.0);
                    assigned_0[s] += count * r0;
                    assigned_1[s] += count * r1;
                    if (alt >> bit) & 1 == 1 {
                        unexplained_1[s] += count * r0;
                    } else {
                        unexplained_0[s] += count * r1;
                    }
                }
            }
        }
        // Unexplained molecules carrying each (site, bit) above 2 * eps of opposite-allele reads.
        // Also collect unrepresented PASS sites (all existing haps = 0) with >= ULTRA_RARE_MIN_MOLECULES
        // carriers for long reads, so deep ultra-rare multi-private-event clones (< 2*eps) are tried.
        let mut excess: Vec<(usize, u8, f64, bool)> = Vec::new();
        for s in 0..data.width {
            if data.no_new.get(s).copied().unwrap_or(false) {
                continue;
            }
            if assigned_0[s] > 0.0 {
                let e1 = unexplained_1[s] - 2.0 * model.eps * assigned_0[s];
                if e1 >= cfg.reads.min_haplotype_molecules as f64 {
                    excess.push((s, 1, e1, false));
                } else if cfg.reads.long_reads
                    && hap_has_1[s].is_empty()
                    && unexplained_1[s] >= cfg.reads.min_haplotype_molecules.max(ULTRA_RARE_MIN_MOLECULES) as f64
                {
                    excess.push((s, 1, unexplained_1[s], true));
                }
            }
            if assigned_1[s] > 0.0 {
                let e0 = unexplained_0[s] - 2.0 * model.eps * assigned_1[s];
                if e0 >= cfg.reads.min_haplotype_molecules as f64 {
                    excess.push((s, 0, e0, false));
                }
            }
        }
        excess.sort_by(|a, b| a.3.cmp(&b.3).then_with(|| b.2.partial_cmp(&a.2).expect("finite")));
        let mut tried_norm = 0usize;
        let mut tried_ultra = 0usize;
        let mut best: Option<(Model, f64, f64)> = None;
        for &(s, target_bit, e, ultra_private) in &excess {
            if ultra_private {
                if tried_ultra >= TRIED {
                    continue;
                }
                tried_ultra += 1;
            } else {
                if tried_norm >= TRIED {
                    continue;
                }
                tried_norm += 1;
            }
            let word = s / 64;
            let bit_idx = s % 64;
            let mut carrier_weights: Vec<(usize, f64)> = Vec::new();
            let mut votes = if ultra_private {
                vec![[0.0f64; 2]; data.width]
            } else {
                Vec::new()
            };
            for (i, &count) in data.counts.iter().enumerate().take(data.rows.len()) {
                let base = i * data.words;
                if (data.obs[base + word] >> bit_idx) & 1 == 0 {
                    continue;
                }
                let shown = ((data.alt[base + word] >> bit_idx) & 1) as u8;
                if shown != target_bit {
                    continue;
                }
                let resp = &resp_all[i * k..(i + 1) * k];
                let r1: f64 = hap_has_1[s].iter().map(|&h| resp[h]).sum();
                let r_same = if target_bit == 1 { r1 } else { 1.0 - r1 };
                let u = count * (1.0 - r_same).max(0.0);
                if u <= 0.0 {
                    continue;
                }
                carrier_weights.push((i, u));
                if ultra_private {
                    for w in 0..data.words {
                        let (mut obs, alt) = (data.obs[base + w], data.alt[base + w]);
                        while obs != 0 {
                            let b = obs.trailing_zeros() as usize;
                            obs &= obs - 1;
                            votes[w * 64 + b][((alt >> b) & 1) as usize] += u;
                        }
                    }
                }
            }
            if carrier_weights.is_empty() {
                continue;
            }
            // Best-fitting existing haplotype carrying the opposite allele, with `s` flipped.
            let mut chosen: Option<(f64, Vec<u8>)> = None;
            for h in &model.haps {
                if h[s] == target_bit {
                    continue;
                }
                let mut hap = h.clone();
                hap[s] = target_bit;
                if target_bit == 1 {
                    for group in data.sibling_groups.iter().filter(|g| g.contains(&s)) {
                        for &o in group.iter().filter(|&&o| o != s) {
                            hap[o] = 0;
                        }
                    }
                }
                let mask = hap_mask(&hap, data.words);
                let fit_to_carriers: f64 = carrier_weights
                    .iter()
                    .map(|&(i, u)| u * scorer.ln_pattern(data, i, &mask))
                    .sum();
                if chosen.as_ref().is_none_or(|c| fit_to_carriers > c.0) {
                    chosen = Some((fit_to_carriers, hap));
                }
            }
            let Some((_, single_flip)) = chosen else {
                continue;
            };
            let cand = if ultra_private {
                let mut consensus: Vec<u8> = (0..data.width)
                    .map(|col| {
                        let v = votes[col];
                        if v[0] + v[1] > 0.0 {
                            u8::from(v[1] > v[0])
                        } else {
                            single_flip[col]
                        }
                    })
                    .collect();
                consensus[s] = target_bit;
                if !data.sibling_groups.is_empty() {
                    let mut locked = vec![MISSING; data.width];
                    locked[s] = target_bit;
                    resolve_siblings(&mut consensus, &data.sibling_groups, Some(&votes), Some(&locked));
                }
                let existing: Vec<&[u8]> = model.haps.iter().map(Vec::as_slice).collect();
                if !is_distinct_multi_private(&consensus, &existing, data) {
                    continue;
                }
                consensus
            } else {
                single_flip
            };
            let share = (e / data.total).clamp(0.0005, 0.5);
            if let AdmitOutcome::Accepted(m, ll) =
                admit(model, *loglik, &cand, share, data, cfg, threads)
            {
                let margin = ll - *loglik;
                if best.as_ref().is_none_or(|b| margin > b.2) {
                    best = Some((m, ll, margin));
                }
            }
        }
        let Some((m, ll, _)) = best else { break };
        *model = m;
        *loglik = ll;
    }
    model.at_limit |= model.haps.len() >= cfg.max_haplotypes;
}

/// Grows the mixture from one haplotype while a new one pays for itself.
///
/// With `seeds` (haplotypes carried over from the neighbouring window, partly known) the fit starts
/// from them, so each keeps its identity; a seed that the data does not support is dropped.
#[cfg_attr(not(test), allow(dead_code))]
fn reconstruct(data: &Patterns, cfg: &ReconstructConfig, seeds: &[(Vec<u8>, f64)]) -> Model {
    reconstruct_with_threads(data, cfg, seeds, cfg.threads.max(1))
}

fn reconstruct_with_threads(
    data: &Patterns,
    cfg: &ReconstructConfig,
    seeds: &[(Vec<u8>, f64)],
    threads: usize,
) -> Model {
    let mut model = if seeds.is_empty() {
        Model {
            robust: cfg.reads.long_reads,
            haps: vec![majority_haplotype(data)],
            pi: vec![1.0],
            eps: cfg.error_rate,
            eps_site: Vec::new(),
            learn_sites: false,
            ids: vec![None],
            seed_bits: Vec::new(),
            at_limit: false,
        }
    } else {
        let fallback = majority_haplotype(data);
        let unseeded = reconstruct_with_threads(data, cfg, &[], threads);
        let total: f64 = seeds.iter().map(|s| s.1).sum();
        let mut order: Vec<usize> = (0..seeds.len()).collect();
        order.sort_by(|&a, &b| seeds[b].1.partial_cmp(&seeds[a].1).expect("finite"));
        let mut used_unseeded = vec![false; unseeded.haps.len()];
        let mut initial_haps = vec![Vec::new(); seeds.len()];
        for idx in order {
            let bits = &seeds[idx].0;
            let mut best_u: Option<usize> = None;
            let mut best_d = usize::MAX;
            let mut second_d = usize::MAX;
            for (ui, uhap) in unseeded.haps.iter().enumerate() {
                let d = bits
                    .iter()
                    .zip(uhap)
                    .filter(|(&b, &u)| b != MISSING && b != u)
                    .count();
                if d < best_d {
                    second_d = best_d;
                    best_d = d;
                    best_u = Some(ui);
                } else if d < second_d {
                    second_d = d;
                }
            }
            let matched_u = best_u.filter(|&ui| {
                !used_unseeded[ui] && best_d <= 1 && second_d.saturating_sub(best_d) >= 2
            });
            if let Some(ui) = matched_u {
                used_unseeded[ui] = true;
            }
            let seed_fallback: &[u8] = matched_u.map_or(&fallback, |ui| &unseeded.haps[ui]);
            let others: Vec<Vec<u8>> = (0..seeds.len())
                .filter(|&k| k != idx)
                .map(|k| {
                    if initial_haps[k].is_empty() {
                        seeds[k].0.clone()
                    } else {
                        initial_haps[k].clone()
                    }
                })
                .collect();
            initial_haps[idx] = complete(bits, data, &others, seed_fallback);
        }
        Model {
            robust: cfg.reads.long_reads,
            haps: initial_haps,
            pi: seeds.iter().map(|s| s.1 / total).collect(),
            eps: cfg.error_rate,
            eps_site: Vec::new(),
            learn_sites: false,
            ids: (0..seeds.len()).map(Some).collect(),
            seed_bits: seeds.iter().map(|s| s.0.clone()).collect(),
            at_limit: unseeded.at_limit,
        }
    };
    let mut loglik = fit(&mut model, data, false, 200, threads);
    // Drop seeds the window does not support, weakest first.
    while model.haps.len() > 1 {
        let weakest = (0..model.haps.len())
            .min_by(|&a, &b| model.pi[a].partial_cmp(&model.pi[b]).expect("finite"))
            .expect("non-empty");
        let weak = model.pi[weakest] * data.total < cfg.reads.min_haplotype_molecules as f64
            || model.pi[weakest] < cfg.reads.min_haplotype_fraction;
        if !weak {
            break;
        }
        model.haps.remove(weakest);
        model.pi.remove(weakest);
        model.ids.remove(weakest);
        let norm: f64 = model.pi.iter().sum();
        model.pi.iter_mut().for_each(|p| *p /= norm);
        loglik = fit(&mut model, data, false, 200, threads);
    }
    let ln_n = data.total.max(2.0).ln();
    while model.haps.len() < cfg.max_haplotypes {
        // Candidates: the patterns the model explains worst. A chimeric or mismapped molecule is explained worst of all but is
        // alone, so each candidate is ranked by the log-likelihood it would gain over the model across all molecules.
        let scorer = Scorer::new(&model, data);
        let mut terms = vec![0.0; model.haps.len()];
        let mut lse = vec![0.0; data.rows.len()];
        let mut deficits: Vec<(usize, f64)> = Vec::new();
        for (idx, lse_value) in lse.iter_mut().enumerate() {
            scorer.terms(data, idx, &mut terms);
            *lse_value = log_sum_exp(&terms);
            if *lse_value < 0.0 {
                deficits.push((idx, -data.counts[idx] * *lse_value));
            }
        }
        deficits.sort_by(|a, b| b.1.partial_cmp(&a.1).expect("finite"));
        // Each candidate: haplotype, molecules it explains better than the model, log-likelihood gain.
        let n_cand = cfg.reads.tuning.candidates;
        let cand_indices: Vec<usize> = deficits.iter().take(n_cand).map(|&(idx, _)| idx).collect();
        let score_cand = |idx: usize| -> (Vec<u8>, f64, f64) {
            let row = &data.rows[idx];
            let nearest = model
                .haps
                .iter()
                .min_by_key(|h| mismatches(row, h).1)
                .expect("one haplotype at least");
            let hap = complete(row, data, &model.haps, nearest);
            let mask = hap_mask(&hap, data.words);
            let ln_share = (data.counts[idx] / data.total).clamp(0.01, 0.5).ln();
            let (mut better, mut gain) = (0.0, 0.0);
            for (i, &old_lse) in lse.iter().enumerate() {
                let own = ln_share + scorer.ln_pattern(data, i, &mask);
                if own > old_lse {
                    better += data.counts[i];
                    gain += data.counts[i] * (own - old_lse);
                }
            }
            (hap, better, gain)
        };
        // Scored in candidate order whatever the thread count, so the ranking below is deterministic.
        let ranked: Vec<(Vec<u8>, f64, f64)> =
            if threads > 1 && cand_indices.len() >= 4 && data.rows.len() >= 64 {
                let n_workers = threads.min(cand_indices.len());
                let chunk_size = cand_indices.len().div_ceil(n_workers);
                let score_ref = &score_cand;
                std::thread::scope(|s| {
                    let handles: Vec<_> = cand_indices
                        .chunks(chunk_size)
                        .map(|chunk| {
                            s.spawn(move || {
                                chunk.iter().map(|&idx| score_ref(idx)).collect::<Vec<_>>()
                            })
                        })
                        .collect();
                    handles
                        .into_iter()
                        .flat_map(|h| h.join().expect("candidate scoring worker"))
                        .collect()
                })
            } else {
                cand_indices.iter().map(|&idx| score_cand(idx)).collect()
            };
        // Try distinct candidates in descending gain order. Skip duplicates; other admission
        // failures stop this search (the subsequent allele rescue can try further proposals).
        let mut ranked = ranked;
        ranked.sort_by(|a, b| b.2.partial_cmp(&a.2).expect("finite"));
        const MAX_SKIPS: usize = 8;
        let mut tried_haps: HashSet<&[u8]> = HashSet::new();
        let mut skipped = 0usize;
        let mut accepted: Option<(Model, f64)> = None;
        for (hap, better, _) in &ranked {
            if model.haps.iter().any(|h| h == hap) || !tried_haps.insert(hap.as_slice()) {
                continue;
            }
            let share = (better / data.total).clamp(0.01, 0.5);
            match admit(&model, loglik, hap, share, data, cfg, threads) {
                AdmitOutcome::Accepted(candidate, candidate_loglik) => {
                    accepted = Some((candidate, candidate_loglik));
                    break;
                }
                AdmitOutcome::Skip => {
                    skipped += 1;
                    if skipped >= MAX_SKIPS {
                        break;
                    }
                }
                AdmitOutcome::Stop => break,
            }
        }
        let Some((candidate, candidate_loglik)) = accepted else {
            break;
        };
        model = candidate;
        loglik = candidate_loglik;
    }
    model.at_limit |= model.haps.len() >= cfg.max_haplotypes;
    rescue_alleles(&mut model, &mut loglik, data, cfg, threads);
    merge_pairs_with_threads(&mut model, &mut loglik, data, threads);
    if !model.robust {
        prune_site_errors(&mut model, &mut loglik, data, ln_n, threads);
        prune_pcr_chimeras(&mut model, &mut loglik, data, threads);
    }
    model
}

struct XorShift(u64);

impl XorShift {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Poisson(mean), normal approximation for large means.
    fn poisson(&mut self, mean: f64) -> f64 {
        if mean >= 30.0 {
            let (u, v) = (self.next().max(1e-12), self.next());
            let z = (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos();
            return (mean + mean.sqrt() * z).round().max(0.0);
        }
        let limit = (-mean).exp();
        let (mut k, mut p) = (0.0, 1.0);
        loop {
            p *= self.next();
            if p <= limit {
                return k;
            }
            k += 1.0;
        }
    }
}

/// Long reads: posterior share weighted by informed sites (`data.seen`) approximates base/depth
/// share rather than unweighted molecule counts; short reads keep molecule counts unchanged.
fn site_weighted_pi(model: &Model, data: &Patterns) -> Vec<f64> {
    site_weighted_pi_with_counts(model, data, &data.counts, data.total)
}

fn site_weighted_pi_with_counts(
    model: &Model,
    data: &Patterns,
    counts: &[f64],
    total: f64,
) -> Vec<f64> {
    if !model.robust || model.haps.len() <= 1 || total <= 0.0 {
        return model.pi.clone();
    }
    let k = model.haps.len();
    let scorer = Scorer::new(model, data);
    let mut terms = vec![0.0; k];
    let mut weight = vec![0.0; k];
    for (i, &count) in counts.iter().enumerate().take(data.rows.len()) {
        if count <= 0.0 {
            continue;
        }
        scorer.terms(data, i, &mut terms);
        let lse = log_sum_exp(&terms);
        let w = count * f64::from(data.seen[i].max(1));
        for h in 0..k {
            let r = (terms[h] - lse).exp();
            if r >= 1e-6 {
                weight[h] += w * r;
            }
        }
    }
    let norm: f64 = weight.iter().sum();
    if norm > 0.0 {
        weight.iter_mut().for_each(|p| *p /= norm);
        weight
    } else {
        model.pi.clone()
    }
}

/// 95% percentile interval of each haplotype's frequency, bootstrapping the molecules.
fn frequency_intervals(
    model: &Model,
    data: &Patterns,
    seed: u64,
    threads: usize,
) -> Vec<(f64, f64)> {
    let mut rng = XorShift(seed | 1);
    let mut samples: Vec<(Vec<f64>, f64)> = Vec::with_capacity(BOOTSTRAP);
    for _ in 0..BOOTSTRAP {
        let counts: Vec<f64> = data.counts.iter().map(|&c| rng.poisson(c)).collect();
        let total: f64 = counts.iter().sum();
        if total >= 1.0 {
            samples.push((counts, total));
        }
    }
    let eval_sample = |counts: &[f64], total: f64| -> Vec<f64> {
        let mut replicate = model.clone();
        fit_with_counts(&mut replicate, data, counts, total, true, 60, 1);
        site_weighted_pi_with_counts(&replicate, data, counts, total)
    };
    let mut draws: Vec<Vec<f64>> = vec![Vec::with_capacity(samples.len()); model.haps.len()];
    if threads > 1 && samples.len() >= 4 && data.rows.len() >= 32 {
        let n_workers = threads.min(samples.len());
        let chunk_size = samples.len().div_ceil(n_workers);
        let eval_ref = &eval_sample;
        let chunk_pis: Vec<Vec<Vec<f64>>> = std::thread::scope(|s| {
            let handles: Vec<_> = samples
                .chunks(chunk_size)
                .map(|chunk| {
                    s.spawn(move || {
                        chunk
                            .iter()
                            .map(|(counts, total)| eval_ref(counts, *total))
                            .collect::<Vec<Vec<f64>>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("bootstrap worker"))
                .collect()
        });
        for pis in chunk_pis {
            for pi in pis {
                for (h, p) in pi.iter().enumerate() {
                    draws[h].push(*p);
                }
            }
        }
    } else {
        for (counts, total) in &samples {
            let pi = eval_sample(counts, *total);
            for (h, p) in pi.iter().enumerate() {
                draws[h].push(*p);
            }
        }
    }
    draws
        .into_iter()
        .map(|mut d| {
            d.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
            if d.is_empty() {
                return (0.0, 1.0);
            }
            let at = |q: f64| d[((d.len() - 1) as f64 * q).round() as usize];
            (at(0.025), at(0.975))
        })
        .collect()
}

struct Component {
    /// Indices into the window.
    members: Vec<usize>,
}

/// Alleles joined by at least `min_molecules` molecules that inform both, transitively.
fn components(
    molecules: &[(Vec<u8>, usize)],
    width: usize,
    min_molecules: usize,
) -> Vec<Component> {
    let mut informed = vec![0usize; width];
    let mut pairs: HashMap<(usize, usize), usize> = HashMap::new();
    for (m, count) in molecules {
        let seen: Vec<usize> = (0..width).filter(|&s| m[s] != MISSING).collect();
        for &a in &seen {
            informed[a] += count;
        }
        for (x, &a) in seen.iter().enumerate() {
            for &b in &seen[x + 1..] {
                *pairs.entry((a, b)).or_insert(0) += count;
            }
        }
    }
    let mut parent: Vec<usize> = (0..width).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for (&(a, b), &n) in &pairs {
        if n >= min_molecules && informed[a] >= min_molecules && informed[b] >= min_molecules {
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            parent[ra.max(rb)] = ra.min(rb);
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for (s, &seen) in informed.iter().enumerate() {
        if seen >= min_molecules {
            let r = root(&mut parent, s);
            groups.entry(r).or_default().push(s);
        }
    }
    let mut out: Vec<Component> = groups
        .into_values()
        .map(|members| Component { members })
        .collect();
    out.sort_by_key(|c| c.members[0]);
    out
}

/// One fitted component of one window; `sites` are indices into the allele list.
struct Fitted {
    contig: String,
    sites: Vec<usize>,
    haps: Vec<Vec<u8>>,
    freq: Vec<f64>,
    ci: Vec<(f64, f64)>,
    total: f64,
}

/// One haplotype followed along a chain: its alleles at `chain.sites[from..from + bits.len()]`.
struct ChainHap {
    from: usize,
    bits: Vec<u8>,
    freq: f64,
    lo: f64,
    hi: f64,
    /// Molecules of the windows it was fitted in, summed, and how many windows.
    weight: f64,
    windows: usize,
    /// The window component and haplotype that contributed it last.
    origin: (usize, usize),
    /// Ended where it could not be told from another: a haplotype new to a later window is never
    /// taken for it.
    sealed: bool,
}

impl ChainHap {
    fn new(f: &Fitted, index: usize, h: usize, from: usize, bits: Vec<u8>) -> Self {
        Self {
            from,
            bits,
            freq: f.freq[h],
            lo: f.ci[h].0,
            hi: f.ci[h].1,
            weight: f.total,
            windows: 1,
            origin: (index, h),
            sealed: false,
        }
    }

    /// The allele at chain site `ci`, `MISSING` outside the stretch it was followed over.
    fn bit(&self, ci: usize) -> u8 {
        ci.checked_sub(self.from)
            .and_then(|k| self.bits.get(k))
            .copied()
            .unwrap_or(MISSING)
    }

    /// One past the last chain site it covers.
    fn end(&self) -> usize {
        self.from + self.bits.len()
    }

    /// Averages in the window haplotype `h` of `f`, weighting by molecules.
    fn update(&mut self, f: &Fitted, index: usize, h: usize) {
        let w = self.weight + f.total;
        self.freq = (self.freq * self.weight + f.freq[h] * f.total) / w;
        self.lo = (self.lo * self.weight + f.ci[h].0 * f.total) / w;
        self.hi = (self.hi * self.weight + f.ci[h].1 * f.total) / w;
        self.weight = w;
        self.windows += 1;
        self.origin = (index, h);
    }
}

/// Haplotypes joined across overlapping windows. On long reads a haplotype the chain can no longer
/// follow ends there (`ended`) with what it was followed over, and one new to a window starts there,
/// so the others go on.
struct Chain {
    contig: String,
    sites: Vec<usize>,
    haps: Vec<ChainHap>,
    ended: Vec<ChainHap>,
    /// A later window could not tell its haplotypes apart (long reads).
    stopped: bool,
    weight: f64,
    windows: usize,
}

/// Whether chain haplotype `a` differs from `k` over the chain sites `overlap` enough to be told
/// from it: at `major` sites, or for a rare one (below 5%) at up to five, since near-copies of a
/// major haplotype are usually its errors or recombinants, and carrying them swaps identities.
fn overlap_diffs(haps: &[ChainHap], overlap: &[usize], a: usize, k: usize) -> usize {
    overlap
        .iter()
        .filter(|&&ci| {
            let (x, y) = (haps[a].bit(ci), haps[k].bit(ci));
            x != MISSING && y != MISSING && x != y
        })
        .count()
}

fn sites_apart(haps: &[ChainHap], overlap: &[usize], a: usize, k: usize, major: usize) -> bool {
    let apart = if haps[a].freq >= 0.05 {
        major
    } else {
        (overlap.len() / 2).clamp(2, 5)
    };
    overlap_diffs(haps, overlap, a, k) >= apart
}

/// Whether molecules join two carried haplotypes across a window, fitted as `haps[a]` and
/// `haps[b]` (a seed's known alleles kept): of the molecules nearest to one of the two, at least
/// `need` read like each of them both where they differ on the chain side (`left`) and where they
/// differ beyond it, and few read one side like one and the other side like the other. Two that
/// are alike beyond the chain need nothing.
fn joined(
    data: &Patterns,
    haps: &[Vec<u8>],
    a: usize,
    b: usize,
    left: &[bool],
    need: usize,
) -> bool {
    let (hap_a, hap_b) = (&haps[a], &haps[b]);
    let differ = |on_left: bool| -> Vec<usize> {
        (0..hap_a.len())
            .filter(|&k| left[k] == on_left && hap_a[k] != hap_b[k])
            .collect()
    };
    let (l, r) = (differ(true), differ(false));
    if r.is_empty() {
        return true;
    }
    let side = |row: &[u8], cols: &[usize]| {
        let like_a = cols
            .iter()
            .filter(|&&k| row[k] != MISSING && row[k] == hap_a[k])
            .count();
        let like_b = cols
            .iter()
            .filter(|&&k| row[k] != MISSING && row[k] == hap_b[k])
            .count();
        like_a.cmp(&like_b)
    };
    let (mut with_a, mut with_b, mut across) = (0.0, 0.0, 0.0);
    for (row, &count) in data.rows.iter().zip(&data.counts) {
        use std::cmp::Ordering::{Greater, Less};
        let bad: Vec<usize> = haps.iter().map(|h| mismatches(row, h).1).collect();
        let best = *bad.iter().min().expect("one haplotype at least");
        if bad[a].min(bad[b]) != best
            || bad
                .iter()
                .enumerate()
                .any(|(h, &x)| x == best && h != a && h != b)
        {
            continue;
        }
        match (side(row, &l), side(row, &r)) {
            (Greater, Greater) => with_a += count,
            (Less, Less) => with_b += count,
            (Greater, Less) | (Less, Greater) => across += count,
            _ => {}
        }
    }
    with_a >= need as f64 && with_b >= need as f64 && 4.0 * across <= with_a + with_b
}

/// One past the last chain site where `hap` differs from every more frequent haplotype of `all`
/// that reaches as far: beyond it, `hap` is a copy of one of them. One that agrees with `hap`
/// wherever both were followed but starts later leaves `hap` its own before that start.
fn told_until(hap: &ChainHap, all: &[ChainHap]) -> usize {
    all.iter()
        .filter(|o| o.freq > hap.freq && o.from < hap.end() && o.end() >= hap.end())
        .map(|o| {
            (hap.from.max(o.from)..hap.end())
                .rev()
                .find(|&ci| hap.bit(ci) != o.bit(ci))
                .map_or(o.from.max(hap.from + 1), |ci| ci + 1)
        })
        .fold(hap.end(), usize::min)
}

/// The first chain site from which `hap` differs from every more frequent haplotype of `all` that
/// starts as early: before it, `hap` is a copy of one of them. One that agrees with `hap` wherever
/// both were followed but ends sooner leaves `hap` its own past that end.
fn told_from(hap: &ChainHap, all: &[ChainHap]) -> usize {
    all.iter()
        .filter(|o| o.freq > hap.freq && o.from <= hap.from && hap.from < o.end())
        .map(|o| {
            (hap.from..hap.end().min(o.end()))
                .find(|&ci| hap.bit(ci) != o.bit(ci))
                .unwrap_or(o.end().min(hap.end() - 1))
        })
        .fold(hap.from, usize::max)
}

/// Independent events (as `events`) by which two chain haplotypes differ where both were followed;
/// `pos` holds the reference position of each chain site.
fn track_events(a: &ChainHap, b: &ChainHap, pos: &[i64]) -> usize {
    let mut event = EventCounter::default();
    let (from, end) = (a.from.max(b.from), a.end().min(b.end()));
    for (ci, &p) in pos.iter().enumerate().take(end).skip(from) {
        if a.bit(ci) != b.bit(ci) {
            event.add(p);
        }
    }
    event.n
}

/// Which of the chain's haplotypes a window can carry forward: each must be `distinct` from every
/// more frequent one carried. On short reads two major (5% or more) haplotypes the window cannot
/// tell apart end the join for all; on long reads they alone end, except that a near-copy of the
/// more frequent one (fewer than `near_events` events apart over all it was followed over, `pos`
/// the reference positions of the chain sites) is left behind and the other goes on. Also returns
/// whether no haplotype at `min_fraction` or more was left out.
fn carry(
    haps: &[ChainHap],
    pos: &[i64],
    min_fraction: f64,
    long_reads: bool,
    near_events: usize,
    distinct: &dyn Fn(usize, usize) -> bool,
) -> (Vec<usize>, bool) {
    let mut order: Vec<usize> = (0..haps.len()).collect();
    order.sort_by(|&a, &b| haps[b].freq.partial_cmp(&haps[a].freq).expect("finite"));
    let mut kept: Vec<usize> = Vec::new();
    let mut ambiguous: Vec<usize> = Vec::new();
    let mut clean = true;
    for a in order {
        let confused: Vec<usize> = kept.iter().copied().filter(|&k| !distinct(a, k)).collect();
        if !confused.is_empty() && haps[a].freq >= min_fraction {
            clean = false;
        }
        if haps[a].freq >= 0.05 && !confused.is_empty() {
            // Two major haplotypes the window cannot tell apart: neither is joined.
            if !long_reads {
                return (Vec::new(), false);
            }
            if confused
                .iter()
                .all(|&k| track_events(&haps[a], &haps[k], pos) < near_events)
            {
                continue;
            }
            ambiguous.push(a);
            ambiguous.extend(confused);
            continue;
        }
        if haps[a].freq >= min_fraction && confused.is_empty() {
            kept.push(a);
        }
    }
    kept.retain(|k| !ambiguous.contains(k));
    kept.sort_unstable();
    (kept, clean)
}

/// The chain, if any, that a window component continues: it must share at least `min_shared`
/// alleles, hold every one of the component's alleles up to the chain's end, and reach beyond it.
fn continues(chains: &[Chain], sites: &[usize], contig: &str, min_shared: usize) -> Option<usize> {
    let mut best: Option<(usize, usize)> = None;
    for (c, chain) in chains.iter().enumerate().rev() {
        if chain.contig != contig {
            break;
        }
        let last = *chain.sites.last().expect("a chain has sites");
        if last < sites[0] {
            continue;
        }
        let shared = sites
            .iter()
            .filter(|s| chain.sites.binary_search(s).is_ok())
            .count();
        let inside_only = sites
            .iter()
            .all(|&s| s > last || chain.sites.binary_search(&s).is_ok());
        if shared >= min_shared && inside_only && best.is_none_or(|(_, n)| shared > n) {
            best = Some((c, shared));
        }
    }
    best.map(|b| b.0)
}

/// Adds the alleles a fitted window component reaches beyond a chain to the haplotypes that descend
/// from the chain's. Chain haplotypes the window dropped or merged, and haplotypes new to the window,
/// go to `residual` as the window component's own; on long reads the former end in the chain and
/// the latter start in it from the component's allele `start`, or pick up an ended one they agree
/// with over the overlap (as `chain_rare` joins residuals) unless it ended `sealed`.
#[allow(clippy::too_many_arguments)]
fn absorb(
    chain: &mut Chain,
    index: usize,
    f: &Fitted,
    ids: &[Option<usize>],
    residual: &mut Vec<(usize, usize)>,
    long_reads: bool,
    start: usize,
    sealed: &[usize],
) {
    let last = *chain.sites.last().expect("a chain has sites");
    let fresh: Vec<usize> = (0..f.sites.len())
        .filter(|&fi| f.sites[fi] > last)
        .collect();
    let mut kept: Vec<ChainHap> = Vec::new();
    for (a, mut hap) in std::mem::take(&mut chain.haps).into_iter().enumerate() {
        match ids.iter().position(|&id| id == Some(a)) {
            Some(h) => {
                hap.bits.extend(fresh.iter().map(|&fi| f.haps[h][fi]));
                hap.update(f, index, h);
                kept.push(hap);
            }
            None if long_reads || hap.windows >= 2 => {
                hap.sealed = sealed.contains(&a);
                chain.ended.push(hap);
            }
            None => residual.push(hap.origin),
        }
    }
    chain.sites.extend(fresh.iter().map(|&fi| f.sites[fi]));
    // Where each chain site sits in the component.
    let at: HashMap<usize, usize> = f.sites.iter().enumerate().map(|(fi, &s)| (s, fi)).collect();
    let n = chain.sites.len();
    for (h, id) in ids.iter().enumerate() {
        if id.is_some() {
            continue;
        }
        if !long_reads {
            residual.push((index, h));
            continue;
        }
        let bits_from = |from: usize| -> Option<Vec<u8>> {
            (from..n)
                .map(|ci| at.get(&chain.sites[ci]).map(|&fi| f.haps[h][fi]))
                .collect()
        };
        // An ended haplotype it continues: they have like frequencies and share three alleles at
        // least and disagree at one at most, or share fewer, agree at all of them, and there
        // differ from every haplotype the window carried.
        let mut best: Option<(usize, usize)> = None;
        for (e, old) in chain.ended.iter().enumerate() {
            let shared: Vec<usize> = (old.from..old.end())
                .filter(|ci| at.contains_key(&chain.sites[*ci]))
                .collect();
            let differ = |x: &dyn Fn(usize) -> u8| {
                shared
                    .iter()
                    .filter(|&&ci| x(ci) != f.haps[h][at[&chain.sites[ci]]])
                    .count()
            };
            let apart = differ(&|ci| old.bit(ci));
            let telling = (0..ids.len())
                .filter(|&x| ids[x].is_some())
                .all(|x| differ(&|ci| f.haps[x][at[&chain.sites[ci]]]) > 0);
            let alike = (f.freq[h] - old.freq).abs() <= 0.5 * f.freq[h].max(old.freq);
            if !old.sealed
                && (shared.len() >= 3 && apart <= 1 || !shared.is_empty() && apart == 0 && telling)
                && alike
                && bits_from(old.end()).is_some()
                && best.is_none_or(|(_, m)| shared.len() > m)
            {
                best = Some((e, shared.len()));
            }
        }
        if let Some((e, _)) = best {
            let mut old = chain.ended.swap_remove(e);
            let more = bits_from(old.end()).expect("checked above");
            old.bits.extend(more);
            old.update(f, index, h);
            kept.push(old);
            continue;
        }
        // A new one, from the first of the component's own alleles after which it holds every
        // chain allele.
        let first = chain
            .sites
            .binary_search(&f.sites[start])
            .expect("component alleles up to the chain's end are chain alleles");
        let from = (first..n)
            .find(|&ci| bits_from(ci).is_some())
            .unwrap_or(n - 1);
        let bits = bits_from(from).expect("the last chain allele is the component's");
        kept.push(ChainHap::new(f, index, h, from, bits));
    }
    chain.haps = kept;
    chain.stopped = false;
    chain.weight += f.total;
    chain.windows += 1;
}

/// A rare haplotype followed across windows: haplotypes that no chain carried and that resemble none
/// of its haplotypes (a minor strain first found part-way along, say) are joined to each other where
/// consecutive windows agree over their overlap.
struct RareChain {
    contig: String,
    sites: Vec<usize>,
    bits: Vec<u8>,
    freq: f64,
    lo: f64,
    hi: f64,
    weight: f64,
    windows: usize,
}

fn chain_rare(items: &[(usize, usize)], fitted: &[Fitted]) -> Vec<RareChain> {
    let mut ordered = items.to_vec();
    ordered.sort();
    let mut chains: Vec<RareChain> = Vec::new();
    for (index, h) in ordered {
        let f = &fitted[index];
        let mut best: Option<(usize, usize)> = None;
        for (c, chain) in chains.iter().enumerate().rev() {
            if chain.contig != f.contig {
                break;
            }
            let last = *chain.sites.last().expect("a chain has sites");
            if last < f.sites[0] || !f.sites.iter().any(|&s| s > last) {
                continue;
            }
            let shared: Vec<(usize, usize)> = f
                .sites
                .iter()
                .enumerate()
                .filter_map(|(fi, s)| chain.sites.binary_search(s).ok().map(|ci| (ci, fi)))
                .collect();
            let inside = f
                .sites
                .iter()
                .all(|&s| s > last || chain.sites.binary_search(&s).is_ok());
            let apart = shared
                .iter()
                .filter(|&&(ci, fi)| chain.bits[ci] != f.haps[h][fi])
                .count();
            let alike = (f.freq[h] - chain.freq).abs() <= 0.5 * f.freq[h].max(chain.freq);
            if shared.len() >= 3
                && inside
                && apart <= 1
                && alike
                && best.is_none_or(|(_, n)| shared.len() > n)
            {
                best = Some((c, shared.len()));
            }
        }
        match best {
            Some((c, _)) => {
                let chain = &mut chains[c];
                let last = *chain.sites.last().expect("a chain has sites");
                for (fi, &s) in f.sites.iter().enumerate() {
                    if s > last {
                        chain.sites.push(s);
                        chain.bits.push(f.haps[h][fi]);
                    }
                }
                let w = chain.weight + f.total;
                chain.freq = (chain.freq * chain.weight + f.freq[h] * f.total) / w;
                chain.lo = (chain.lo * chain.weight + f.ci[h].0 * f.total) / w;
                chain.hi = (chain.hi * chain.weight + f.ci[h].1 * f.total) / w;
                chain.weight = w;
                chain.windows += 1;
            }
            None => chains.push(RareChain {
                contig: f.contig.clone(),
                sites: f.sites.clone(),
                bits: f.haps[h].clone(),
                freq: f.freq[h],
                lo: f.ci[h].0,
                hi: f.ci[h].1,
                weight: f.total,
                windows: 1,
            }),
        }
    }
    chains
}

/// The distinct patterns of the molecules over the alleles `i..=j` (reads overlapping `[lo, hi)`),
/// with how many molecules show each.
fn molecule_rows(cache: &ReadCache, i: usize, j: usize, lo: i64, hi: i64) -> Vec<(Vec<u8>, usize)> {
    let mut distinct: HashMap<Vec<u8>, usize> = HashMap::new();
    for state in haplotype::window_molecules(cache, i, j, lo, hi).into_values() {
        let row: Vec<u8> = state
            .iter()
            .map(|&s| match s {
                haplotype::REF => 0,
                haplotype::ALT => 1,
                _ => MISSING,
            })
            .collect();
        if row.iter().any(|&s| s != MISSING) {
            *distinct.entry(row).or_insert(0) += 1;
        }
    }
    let mut molecules: Vec<(Vec<u8>, usize)> = distinct.into_iter().collect();
    molecules.sort();
    molecules
}

/// The patterns of the molecules that inform at least one of the columns `cols` of `molecules`,
/// which are the alleles `component_sites`.
fn component_patterns(
    molecules: &[(Vec<u8>, usize)],
    cols: &[usize],
    component_sites: &[usize],
    sites: &[Site],
    site_no_new: &[bool],
    long_reads: bool,
) -> Patterns {
    let mut merged: HashMap<Vec<u8>, usize> = HashMap::new();
    for (row, count) in molecules {
        let sub: Vec<u8> = cols.iter().map(|&s| row[s]).collect();
        if sub.iter().any(|&s| s != MISSING) {
            *merged.entry(sub).or_insert(0) += count;
        }
    }
    let mut rows: Vec<(Vec<u8>, usize)> = merged.into_iter().collect();
    rows.sort();
    let counts = rows.iter().map(|(_, c)| *c as f64).collect();
    let mut data = Patterns::new(
        cols.len(),
        rows.into_iter().map(|(r, _)| r).collect(),
        counts,
    );
    data.pos = component_sites.iter().map(|&s| sites[s].pos0).collect();
    if long_reads {
        data.no_new = component_sites.iter().map(|&s| site_no_new[s]).collect();
        // Long reads only: on short reads the exclusion changed haplotypes at multi-allelic sites
        // of the HIV mixture without improving the truth scores.
        let mut k = 0;
        while k < component_sites.len() {
            let pos0 = sites[component_sites[k]].pos0;
            let mut end = k + 1;
            while end < component_sites.len() && sites[component_sites[end]].pos0 == pos0 {
                end += 1;
            }
            if end - k >= 2 {
                let group: Vec<usize> = (k..end)
                    .filter(|&s| !sites[component_sites[s]].siblings.is_empty())
                    .collect();
                if group.len() >= 2 {
                    data.sibling_groups.push(group);
                }
            }
            k = end;
        }
    }
    data
}

/// The chain sites (indices into `chain.sites`) among `component_sites`.
fn overlap_of(chain: &Chain, component_sites: &[usize]) -> Vec<usize> {
    component_sites
        .iter()
        .filter_map(|s| chain.sites.binary_search(s).ok())
        .collect()
}

/// Where the next window starts: half a window further on, so neighbours overlap by half.
fn next_start(sites: &[Site], i: usize, j: usize, max_span: i64) -> usize {
    let stride = (max_span / 2).max(1);
    let mut k = i + 1;
    while k <= j && sites[k].pos0 - sites[i].pos0 < stride {
        k += 1;
    }
    if k > j {
        j + 1
    } else {
        k
    }
}

#[derive(Clone)]
struct Block {
    contig: String,
    sites: Vec<usize>,
    /// Pattern, frequency, interval.
    rows: Vec<(Vec<u8>, f64, f64, f64)>,
    total: f64,
    /// Long reads: for each row, the stretch of `sites` (indices, half-open) where it can be told
    /// from more frequent haplotypes; its consensus sequence covers only that. Empty: everywhere.
    told: Vec<(usize, usize)>,
    /// For each row, its 0-based rank before `--chimeras split` re-sorted the rows, which names it
    /// (`H{id + 1}`) in every output. Empty: the rows have not moved.
    ids: Vec<usize>,
    /// For each row, the mosaics (by id) split into it and the frequency each gave. Empty: none.
    absorbed: Vec<Vec<(usize, f64)>>,
}

impl Block {
    /// The 0-based number that names row `rank`.
    fn id(&self, rank: usize) -> usize {
        self.ids.get(rank).copied().unwrap_or(rank)
    }
}

/// Sites at which a join may disagree with the haplotypes it joins (errors, or private alleles of
/// a parent that was not reported).
const JOIN_MAX_MISMATCHES: usize = 1;

/// Where a block's haplotype sits among the more frequent ones (rows in decreasing frequency).
#[derive(Clone, Debug, PartialEq)]
struct Relation {
    /// The nearest more frequent haplotype that is not a join (fewest differing sites; the more
    /// frequent on a tie).
    parent: Option<usize>,
    /// A join: the haplotypes it copies from 5' to 3', and the first site taken from each one after
    /// the first.
    join: Option<(Vec<usize>, Vec<usize>)>,
    /// Its frequency plus that of every haplotype placed below it; a join's is not passed on.
    clade: f64,
}

/// Relates each haplotype of a block to the more frequent ones that are not joins themselves. Its
/// cheapest copying path through them, in which each switch from one to another and each site that
/// disagrees costs one event, makes it a join (a recombinant, or a chimera of PCR template
/// switching) when the path switches, disagrees at no more than one site (an error), and costs fewer
/// events than its differences from the nearest one; otherwise it sits below that nearest one. No
/// distance is a cut-off: the differences are reported as they are.
fn relations(rows: &[(Vec<u8>, f64, f64, f64)]) -> Vec<Relation> {
    let n = rows.first().map_or(0, |r| r.0.len());
    let alt = |row: usize, k: usize| rows[row].0[k] == 1;
    let mut rel: Vec<Relation> = Vec::with_capacity(rows.len());
    let mut genomes: Vec<usize> = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        let differ = |j: usize| (0..n).filter(|&k| alt(i, k) != alt(j, k)).count();
        let parent = genomes.iter().copied().min_by_key(|&j| (differ(j), j));
        let distance = parent.map_or(0, differ);
        let mut join = None;
        if genomes.len() >= 2 && n >= 2 {
            // Cheapest path: cost[g] = events so far ending on genome g; a switch costs 1 more.
            let miss = |g: usize, k: usize| usize::from(alt(i, k) != alt(genomes[g], k));
            let mut cost: Vec<usize> = (0..genomes.len()).map(|g| miss(g, 0)).collect();
            let mut back = vec![vec![0usize; genomes.len()]; n];
            for (k, back_k) in back.iter_mut().enumerate().skip(1) {
                let best = (0..genomes.len()).min_by_key(|&g| (cost[g], g)).expect("non-empty");
                let mut next = vec![0; genomes.len()];
                for g in 0..genomes.len() {
                    let (c, from) = if cost[best] + 1 < cost[g] { (cost[best] + 1, best) } else { (cost[g], g) };
                    next[g] = c + miss(g, k);
                    back_k[g] = from;
                }
                cost = next;
            }
            let mut g = (0..genomes.len()).min_by_key(|&g| (cost[g], g)).expect("non-empty");
            let total = cost[g];
            let mut path = vec![g; n];
            for k in (1..n).rev() {
                g = back[k][path[k]];
                path[k - 1] = g;
            }
            let breaks: Vec<usize> = (1..n).filter(|&k| path[k] != path[k - 1]).collect();
            let mismatches = total - breaks.len();
            if !breaks.is_empty() && mismatches <= JOIN_MAX_MISMATCHES && total < distance {
                let parents = std::iter::once(path[0])
                    .chain(breaks.iter().map(|&k| path[k]))
                    .map(|g| genomes[g])
                    .collect();
                join = Some((parents, breaks));
            }
        }
        if join.is_none() {
            genomes.push(i);
        }
        rel.push(Relation { parent, join, clade: row.1 });
    }
    for i in (1..rel.len()).rev() {
        if let (None, Some(p)) = (&rel[i].join, rel[i].parent) {
            let c = rel[i].clade;
            rel[p].clade += c;
        }
    }
    rel
}

/// `--chimeras split`: each join's frequency (and interval) goes to the haplotypes it joins, each
/// by the stretch of the block it gives the join (cut midway between the sites a switch falls
/// between), and the join is dropped. Rows (with their `told` ranges) stay in decreasing frequency.
/// Each join is added to `folded` as (its id, the ids it copies, the first site of each later piece).
fn split_joins(
    block: &mut Block,
    rel: &[Relation],
    pos: &[i64],
    folded: &mut Vec<(usize, Vec<usize>, Vec<usize>)>,
) -> (usize, f64) {
    let span = pos[pos.len() - 1] - pos[0];
    let n = block.rows.len();
    let mut add = vec![(0.0, 0.0, 0.0); n];
    let mut absorbed = std::mem::take(&mut block.absorbed);
    absorbed.resize(n, Vec::new());
    let (mut joins, mut freq) = (0, 0.0);
    for (i, r) in rel.iter().enumerate() {
        let Some((parents, breaks)) = &r.join else { continue };
        let (f, lo, hi) = (block.rows[i].1, block.rows[i].2, block.rows[i].3);
        let cuts: Vec<f64> = std::iter::once(pos[0] as f64)
            .chain(breaks.iter().map(|&k| (pos[k - 1] + pos[k]) as f64 / 2.0))
            .chain(std::iter::once(pos[pos.len() - 1] as f64))
            .collect();
        for (j, &p) in parents.iter().enumerate() {
            // With no span to cut (one site, or all at one position) the parents share equally.
            let share = if pos.len() > 1 && span > 0 {
                (cuts[j + 1] - cuts[j]) / span as f64
            } else {
                1.0 / parents.len() as f64
            };
            add[p].0 += f * share;
            add[p].1 += lo * share;
            add[p].2 += hi * share;
            match absorbed[p].iter_mut().find(|(d, _)| *d == block.id(i)) {
                Some(entry) => entry.1 += f * share,
                None => absorbed[p].push((block.id(i), f * share)),
            }
        }
        folded.push((block.id(i), parents.iter().map(|&p| block.id(p)).collect(), breaks.clone()));
        joins += 1;
        freq += f;
    }
    type Kept = ((Vec<u8>, f64, f64, f64), Option<(usize, usize)>, usize, Vec<(usize, f64)>);
    let told = std::mem::take(&mut block.told);
    let ids: Vec<usize> = (0..n).map(|i| block.id(i)).collect();
    let mut kept: Vec<Kept> = std::mem::take(&mut block.rows)
        .into_iter()
        .zip(absorbed)
        .enumerate()
        .filter(|(i, _)| rel[*i].join.is_none())
        .map(|(i, ((bits, f, lo, hi), took))| {
            (
                (bits, f + add[i].0, (lo + add[i].1).clamp(0.0, 1.0), (hi + add[i].2).clamp(0.0, 1.0)),
                told.get(i).copied(),
                ids[i],
                took,
            )
        })
        .collect();
    kept.sort_by(|a, b| b.0 .1.partial_cmp(&a.0 .1).expect("finite"));
    block.ids.clear();
    for (row, t, id, took) in kept {
        block.rows.push(row);
        if !told.is_empty() {
            block.told.push(t.expect("one told range per row"));
        }
        block.ids.push(id);
        block.absorbed.push(took);
    }
    (joins, freq)
}

/// For the rows a block's reads are assigned to (the block before `--chimeras split`): the label
/// of each in the `mosaic` column of the read assignments, and where its reads build
/// consensus, as reference stretches `[from, to)` and the written row each one builds.
#[derive(Clone, Debug, PartialEq)]
struct ReadRoutes {
    labels: Vec<String>,
    routes: Vec<Vec<(i64, i64, usize)>>,
}

impl ReadRoutes {
    /// Each row's reads build that row, whole.
    fn whole(rows: usize) -> Self {
        ReadRoutes {
            labels: vec![".".to_owned(); rows],
            routes: (0..rows).map(|h| vec![(i64::MIN, i64::MAX, h)]).collect(),
        }
    }
}

/// A mosaic's pieces, named by id from 5' to 3', and the called positions each switch falls between:
/// `H1/H2/H1:2272-2278,6364-6412`.
fn mosaic_label(parents: &[usize], breaks: &[usize], members: &[Site]) -> String {
    let names: Vec<String> = parents.iter().map(|p| format!("H{}", p + 1)).collect();
    let at: Vec<String> = breaks
        .iter()
        .map(|&k| format!("{}-{}", members[k - 1].pos0 + 1, members[k].pos0 + 1))
        .collect();
    format!("{}:{}", names.join("/"), at.join(","))
}

/// `--chimeras split` on one block: drops its mosaics until none is left (a haplotype that gains a
/// mosaic's share can overtake one that then reads as a mosaic of it). Returns the mosaics, their
/// frequency summed over rounds, and the routes of the block's reads: a mosaic's read builds each
/// haplotype it copies over the stretch it took from it, up to the last site before a switch and
/// from the first after it; a piece copied from a mosaic folded in a later round follows that one's
/// pieces.
fn split_block(block: &mut Block, members: &[Site]) -> (usize, f64, ReadRoutes) {
    let pos: Vec<i64> = members.iter().map(|s| s.pos0 + 1).collect();
    let rows = block.rows.len();
    let first_freqs: Vec<f64> = block.rows.iter().map(|r| r.1).collect();
    let mut folded = Vec::new();
    let mut joins = 0;
    let mut rel = relations(&block.rows);
    while rel.iter().any(|r| r.join.is_some()) {
        let (j, _) = split_joins(block, &rel, &pos, &mut folded);
        joins += j;
        rel = relations(&block.rows);
    }
    // What the mosaics held before any round: a later round's share of one already took from an
    // earlier join's, which `split_joins` would count again.
    let freq: f64 = folded.iter().map(|(id, _, _)| first_freqs[*id]).sum();
    let routes = split_routes(block, rows, &folded, members);
    (joins, freq, routes)
}

/// The routes of the reads of a block's rows before `--chimeras split` (`rows` of them), given what
/// it `folded` (in order) and the rows it kept (`block`); see [`split_block`].
fn split_routes(
    block: &Block,
    rows: usize,
    folded: &[(usize, Vec<usize>, Vec<usize>)],
    members: &[Site],
) -> ReadRoutes {
    let n = members.len();
    // By site index: [first, end) of the block's sites, and the written row.
    let mut by_sites: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); rows];
    for rank in 0..block.rows.len() {
        by_sites[block.id(rank)] = vec![(0, n, rank)];
    }
    for (id, parents, breaks) in folded.iter().rev() {
        let cuts: Vec<usize> = std::iter::once(0).chain(breaks.iter().copied()).chain(std::iter::once(n)).collect();
        let mut pieces = Vec::new();
        for (j, &p) in parents.iter().enumerate() {
            for &(a, b, row) in &by_sites[p] {
                let (k0, k1) = (cuts[j].max(a), cuts[j + 1].min(b));
                if k0 < k1 {
                    pieces.push((k0, k1, row));
                }
            }
        }
        by_sites[*id] = pieces;
    }
    let to_reference = |&(k0, k1, row): &(usize, usize, usize)| {
        let from = if k0 == 0 { i64::MIN } else { members[k0].pos0 };
        let to = if k1 == n {
            i64::MAX
        } else {
            members[k1 - 1].pos0 + members[k1 - 1].reference.len() as i64
        };
        (from, to, row)
    };
    let mut labels = vec![".".to_owned(); rows];
    for (id, parents, breaks) in folded {
        labels[*id] = mosaic_label(parents, breaks, members);
    }
    let routes = by_sites.iter().map(|v| v.iter().map(to_reference).collect()).collect();
    ReadRoutes { labels, routes }
}

const COALESCE_GAP: usize = 100;
const ASSIGN_MIN_POSTERIOR: f64 = 0.80;
const ASSIGN_MIN_MARGIN: f64 = 0.20;
const ASSIGN_MAX_MISMATCH_FRACTION: f64 = 0.20;
const ASSIGN_NONE_PRIOR: f64 = 0.01;
const CONSENSUS_MIN_DEPTH: usize = 5;
const CONSENSUS_MIN_FRACTION: f64 = 0.80;

/// Mask long-read sites within `MASK_WINDOW` bp of any reference position where at least
/// `MASK_DELETED` of covering reads delete the base (requiring at least 10 covering reads).
/// A PASS deletion of at least `MASK_KEEP_DEL` bases (or a clean 1–2 bp deletion on sample metrics)
/// with no other indel allele within the window is kept: it can be frequent enough to make the mask
/// itself. Noisy shorter deletions are masked like substitutions, since per-read noise there splits
/// haplotypes into near-copies.
fn mask_deleted_sites(
    bam: &mut bam::IndexedReader,
    sites: &mut Vec<Site>,
    primers: &crate::reference::Intervals,
    reads: &HaplotypeConfig,
) -> Result<usize> {
    use bam::record::Cigar;
    if sites.is_empty() {
        return Ok(0);
    }
    let header = bam.header().clone();
    let mut intervals_by_tid: HashMap<u32, Vec<(usize, usize)>> = HashMap::new();
    for s in sites.iter() {
        let Some(tid) = header.tid(s.contig.as_bytes()) else {
            continue;
        };
        let contig_len = header.target_len(tid).unwrap_or(0) as usize;
        if contig_len == 0 {
            continue;
        }
        let lo = (s.pos0 - MASK_WINDOW).max(0) as usize;
        let hi = ((s.pos0 + MASK_WINDOW).max(0) as usize).min(contig_len - 1);
        if lo <= hi {
            intervals_by_tid.entry(tid).or_default().push((lo, hi));
        }
    }
    let mut masked_by_tid: HashMap<u32, Vec<usize>> = HashMap::new();
    for (tid, mut raw) in intervals_by_tid {
        raw.sort_unstable();
        let mut coalesced: Vec<(usize, usize)> = Vec::new();
        for (lo, hi) in raw {
            if let Some(last) = coalesced.last_mut() {
                if lo <= last.1.saturating_add(COALESCE_GAP) {
                    last.1 = last.1.max(hi);
                    continue;
                }
            }
            coalesced.push((lo, hi));
        }
        // One pass over the reads of the whole stretch, counting into difference arrays: a long read
        // overlaps many intervals, and fetching each interval would decode it again every time.
        let (first, last) = (coalesced[0].0, coalesced[coalesced.len() - 1].1);
        let width = last - first + 2;
        let (mut del_diff, mut depth_diff) = (vec![0i64; width], vec![0i64; width]);
        let contig = std::str::from_utf8(header.tid2name(tid)).unwrap_or("");
        let primer_intervals = primers.of_contig(contig);
        bam.fetch((tid, first as i64, (last + 1) as i64))?;
        for result in bam.records() {
            let record = result?;
            if crate::bam_io::is_unusable(&record, reads.min_mapq, reads.exclude_duplicates) {
                continue;
            }
            let read_start = record.pos().max(0) as u64;
            let read_end = record.cigar().end_pos().max(0) as u64;
            let primer_mask = if primer_intervals.is_empty() {
                (0, u64::MAX)
            } else {
                crate::bam_io::primer_mask_for_record(
                    primer_intervals,
                    &record,
                    (read_start, read_end),
                    reads.long_reads,
                )
            };
            let mask_lo = usize::try_from(primer_mask.0).unwrap_or(usize::MAX);
            let mask_hi = usize::try_from(primer_mask.1).unwrap_or(usize::MAX);
            let add_masked = |diff: &mut [i64], start: usize, end: usize| {
                let (s, e) = (
                    start.max(first).max(mask_lo),
                    end.min(last + 1).min(mask_hi),
                );
                if s < e {
                    diff[s - first] += 1;
                    diff[e - first] -= 1;
                }
            };
            let mut pos = read_start as usize;
            for op in record.cigar().iter() {
                match *op {
                    Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                        add_masked(&mut depth_diff, pos, pos + n as usize);
                        pos += n as usize;
                    }
                    Cigar::Del(n) => {
                        add_masked(&mut depth_diff, pos, pos + n as usize);
                        add_masked(&mut del_diff, pos, pos + n as usize);
                        pos += n as usize;
                    }
                    Cigar::RefSkip(n) => pos += n as usize,
                    _ => {}
                }
                if pos > last {
                    break;
                }
            }
        }
        let mut deleted_pos = Vec::new();
        let (mut d, mut n, mut at) = (0i64, 0i64, first);
        for (lo, hi) in coalesced {
            while at < lo {
                d += del_diff[at - first];
                n += depth_diff[at - first];
                at += 1;
            }
            while at <= hi {
                d += del_diff[at - first];
                n += depth_diff[at - first];
                if n >= 10 && (d as f32 / n as f32) >= MASK_DELETED as f32 {
                    deleted_pos.push(at);
                }
                at += 1;
            }
        }
        if !deleted_pos.is_empty() {
            masked_by_tid.insert(tid, deleted_pos);
        }
    }
    // Reference span of each indel allele, extended by the mask window for deletions.
    struct IndelSpan<'a> {
        index: usize,
        contig: &'a str,
        lo: i64,
        hi: i64,
        af: Option<f64>,
    }
    let indel_span = |s: &Site| (s.pos0, s.pos0 + s.reference.len().max(1) as i64 - 1);
    let indels: Vec<IndelSpan<'_>> = sites
        .iter()
        .enumerate()
        .filter(|(_, s)| s.kind != haplotype::Kind::Snv)
        .map(|(index, s)| {
            let (lo, hi) = indel_span(s);
            IndelSpan {
                index,
                contig: s.contig.as_str(),
                lo,
                hi,
                af: s.af,
            }
        })
        .collect();
    let keep: Vec<bool> = sites
        .iter()
        .enumerate()
        .map(|(i, s)| {
            if s.kind != haplotype::Kind::Del
                || (s.event.1.len() < MASK_KEEP_DEL && !is_clean_small_indel(s))
            {
                return false;
            }
            let (lo, hi) = indel_span(s);
            let (lo, hi) = (lo - MASK_WINDOW, hi + MASK_WINDOW);
            !indels.iter().any(|other| {
                other.index != i
                    && other.contig == s.contig
                    && other.lo <= hi
                    && other.hi >= lo
                    && match (s.af, other.af) {
                        (Some(sa), Some(oa)) => oa >= 0.5 * sa,
                        _ => true,
                    }
            })
        })
        .collect();
    // Split heavily deleted reference positions into those explained by a kept (or >=50% fixed)
    // PASS deletion (which only warrant a ±MASK_CALLED_WINDOW mask on neighbours) vs uncalled or
    // noisy deletions (which keep the full ±MASK_WINDOW mask).
    let mut explained_spans_by_tid: HashMap<u32, Vec<(usize, usize)>> = HashMap::new();
    for (i, s) in sites.iter().enumerate() {
        if s.kind == haplotype::Kind::Del && (keep[i] || s.af.is_some_and(|a| a >= 0.50)) {
            if let Some(tid) = header.tid(s.contig.as_bytes()) {
                let ds = s.event.0.max(0) as usize;
                let de = ds + s.event.1.len();
                explained_spans_by_tid.entry(tid).or_default().push((ds, de));
            }
        }
    }
    let split_by_tid: HashMap<u32, (Vec<usize>, Vec<usize>)> = masked_by_tid
        .into_iter()
        .map(|(tid, deleted)| {
            let spans = explained_spans_by_tid.get(&tid);
            let (mut called, mut uncalled) = (Vec::new(), Vec::new());
            for p in deleted {
                let is_called = spans.is_some_and(|sp| sp.iter().any(|&(a, b)| p >= a && p < b));
                if is_called {
                    called.push(p);
                } else {
                    uncalled.push(p);
                }
            }
            (tid, (called, uncalled))
        })
        .collect();
    let has_in_window = |sorted: &[usize], pos0: i64, win: i64, contig_len: usize| -> bool {
        let lo = (pos0 - win).max(0) as usize;
        let hi = ((pos0 + win).max(0) as usize).min(contig_len - 1);
        if lo > hi {
            return false;
        }
        let idx = sorted.partition_point(|&p| p < lo);
        idx < sorted.len() && sorted[idx] <= hi
    };
    let before = sites.len();
    let mut index = 0;
    sites.retain(|s| {
        let kept = keep[index];
        index += 1;
        if kept {
            return true;
        }
        let Some(tid) = header.tid(s.contig.as_bytes()) else {
            return true;
        };
        let Some((called, uncalled)) = split_by_tid.get(&tid) else {
            return true;
        };
        let contig_len = header.target_len(tid).unwrap_or(0) as usize;
        if contig_len == 0 {
            return true;
        }
        !has_in_window(uncalled, s.pos0, MASK_WINDOW, contig_len)
            && !has_in_window(called, s.pos0, MASK_CALLED_WINDOW, contig_len)
    });
    Ok(before - sites.len())
}

#[derive(Clone, Copy, Default)]
struct PosCounts {
    bases: [u32; 4], // A, C, G, T
    del: u32,
    depth: u32,
}

impl PosCounts {
    fn best_base(&self) -> (u8, u32) {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut best_i = 0;
        for i in 1..4 {
            if self.bases[i] > self.bases[best_i] {
                best_i = i;
            }
        }
        (BASES[best_i], self.bases[best_i])
    }
}

fn base_slot(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Assigned-read pileup of one haplotype over the reference stretch its reads cover.
#[derive(Default)]
struct HapPileup {
    /// Reference position of `counts[0]`.
    offset: usize,
    counts: Vec<PosCounts>,
    /// Normalized insertions by anchor position, with their read counts in first-seen order.
    insertions: HashMap<i64, Vec<(Vec<u8>, u32)>>,
    /// Raw deleted reference spans `[start, end)` with their read counts.
    raw_deletions: HashMap<(usize, usize), u32>,
    /// Shared sample kernels; populated only for long-read consensus FASTA export.
    run_model: Option<(std::sync::Arc<crate::run_length::RunLengthModel>, u32)>,
    run_reads: Vec<crate::run_length::Run>,
    run_query: Vec<u32>,
    runs_initialized: bool,
}

impl HapPileup {
    /// Extends the pileup to hold the reference interval `[start, end)`, growing at least
    /// geometrically so that reads arriving in any order cost amortized linear time.
    fn cover(&mut self, start: usize, end: usize) {
        if end <= start {
            return;
        }
        if self.counts.is_empty() {
            self.offset = start;
            self.counts = vec![PosCounts::default(); end - start];
            return;
        }
        if start < self.offset {
            let grow = (self.offset - start)
                .max(self.counts.len())
                .min(self.offset);
            self.counts
                .splice(0..0, std::iter::repeat_n(PosCounts::default(), grow));
            self.offset -= grow;
        }
        let have_end = self.offset + self.counts.len();
        if end > have_end {
            let grow = (end - have_end).max(self.counts.len());
            self.counts
                .resize(self.counts.len() + grow, PosCounts::default());
        }
    }

    /// Counts at `pos` (zero outside the reads' stretch).
    fn at(&self, pos: usize) -> PosCounts {
        pos.checked_sub(self.offset)
            .and_then(|i| self.counts.get(i))
            .copied()
            .unwrap_or_default()
    }

    fn at_mut(&mut self, pos: usize) -> &mut PosCounts {
        &mut self.counts[pos - self.offset]
    }

    fn add_insertion(&mut self, event: (i64, Vec<u8>)) {
        let list = self.insertions.entry(event.0).or_default();
        match list.iter_mut().find(|(b, _)| *b == event.1) {
            Some((_, n)) => *n += 1,
            None => list.push((event.1, 1)),
        }
    }

    fn add_deletion(&mut self, start: usize, end: usize) {
        *self.raw_deletions.entry((start, end)).or_insert(0) += 1;
    }

    fn insertion_count(&self, pos: i64, bases: &[u8]) -> u32 {
        self.insertions
            .get(&pos)
            .and_then(|list| list.iter().find(|(b, _)| b == bases))
            .map_or(0, |&(_, n)| n)
    }
}

/// Accumulates one alignment's bases, whole deletions, and normalized insertions into `pileup`,
/// applying quality, primer, and long-read split-junction filters. Only what lies within the
/// reference stretch `window` (`[from, to)`) counts: a mosaic's read builds each haplotype it
/// copies over the stretch it took from that one.
fn accumulate_read(
    rec: &bam::Record,
    ref_seq: &[u8],
    contig: &str,
    cfg: &HaplotypeConfig,
    primers: &crate::reference::Intervals,
    window: (i64, i64),
    pileup: &mut HapPileup,
) {
    let (from, to) = window;
    use bam::record::Cigar;

    let seq = rec.seq();
    let seq_bytes = seq.as_bytes();
    let qual = rec.qual();
    let mut segments: Vec<(i64, i64, usize)> = Vec::new();
    let mut raw_inserts: Vec<(i64, usize, usize)> = Vec::new();
    let mut raw_dels: Vec<(i64, i64, usize)> = Vec::new();
    let (mut r, mut q) = (rec.pos(), 0usize);
    for op in rec.cigar().iter() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                segments.push((r, r + i64::from(n), q));
                r += i64::from(n);
                q += n as usize;
            }
            Cigar::Ins(n) => {
                raw_inserts.push((r, q, q + n as usize));
                q += n as usize;
            }
            Cigar::Del(n) => {
                raw_dels.push((r, r + i64::from(n), q));
                r += i64::from(n);
            }
            Cigar::RefSkip(n) => r += i64::from(n),
            Cigar::SoftClip(n) => q += n as usize,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    let clamp = |p: i64| p.clamp(0, ref_seq.len() as i64) as usize;
    pileup.cover(clamp(rec.pos().max(from)), clamp(r.min(to)));
    // Looked up once per read: these are tested at every base.
    let primer_intervals = primers.of_contig(contig);
    let primer_mask = if primer_intervals.is_empty() {
        (0, u64::MAX)
    } else {
        crate::bam_io::primer_mask_for_record(
            primer_intervals,
            rec,
            (rec.pos().max(0) as u64, r.max(0) as u64),
            cfg.long_reads,
        )
    };
    let in_primer_at = |pos: i64| -> bool {
        pos >= 0 && crate::bam_io::in_primer_mask(primer_mask, pos as u64)
    };
    let beside_junction = crate::bam_io::junction_test(rec);
    let cons_min_bq = if cfg.long_reads {
        cfg.min_baseq.min(10)
    } else {
        cfg.min_baseq
    };

    for &(seg_s, seg_e, seg_qs) in &segments {
        let start = seg_s.max(0).max(from);
        let end = seg_e.min(ref_seq.len() as i64).min(to);
        for pos in start..end {
            if in_primer_at(pos) {
                continue;
            }
            let qi = seg_qs + (pos - seg_s) as usize;
            let misaligned = cfg.long_reads && beside_junction(qi);
            if misaligned
                || qi >= qual.len()
                || !crate::bam_io::usable_bq(qual[qi], cons_min_bq)
            {
                continue;
            }
            let b = seq_bytes[qi].to_ascii_uppercase();
            if let Some(slot) = base_slot(b) {
                let c = pileup.at_mut(pos as usize);
                c.bases[slot] += 1;
                c.depth += 1;
            }
        }
    }

    for (del_s, del_e, del_q) in raw_dels {
        if cfg.long_reads && beside_junction(del_q) || del_s < from || del_e > to {
            continue;
        }
        let start = del_s.max(0);
        let end = del_e.min(ref_seq.len() as i64);
        for pos in start..end {
            if in_primer_at(pos) {
                continue;
            }
            let c = pileup.at_mut(pos as usize);
            c.del += 1;
            c.depth += 1;
        }
        if start < end && !in_primer_at(start) && !in_primer_at(end - 1) {
            pileup.add_deletion(start as usize, end as usize);
        }
    }

    for (ins_r, qs, qe) in raw_inserts {
        if ins_r < 0
            || qe <= qs
            || qe > seq_bytes.len()
            || qe > qual.len()
            || (ins_r > 0 && ins_r - 1 < from)
            || ins_r < from
            || ins_r >= to
        {
            continue;
        }
        if (ins_r > 0 && in_primer_at(ins_r - 1)) || in_primer_at(ins_r) {
            continue;
        }
        // The inserted bases' mean quality: a read whose insertion has one low base still shows
        // the insertion, and its flanking bases count it in the depth.
        let mean_qual = (qs..qe).map(|i| u32::from(qual[i])).sum::<u32>() / (qe - qs) as u32;
        let ok_qual = (qs..qe).all(|i| qual[i] != 255 && (!cfg.long_reads || !beside_junction(i)))
            && mean_qual >= u32::from(cons_min_bq);
        if !ok_qual {
            continue;
        }
        let bases: Vec<u8> = seq_bytes[qs..qe]
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect();
        pileup.add_insertion(haplotype::normalize_event(ref_seq, ins_r, bases));
    }
    if pileup.run_model.is_some() {
        if !pileup.runs_initialized {
            pileup.run_reads = crate::run_length::consensus_runs(ref_seq);
            pileup.runs_initialized = true;
        }
        let mask = crate::run_length::ReadMask {
            primer_mask,
            junction: crate::bam_io::junction_bounds(rec),
        };
        crate::run_length::observe(
            crate::run_length::runs_within(&mut pileup.run_reads, from, to),
            rec,
            ref_seq,
            &mask,
            crate::indel_model::SPAN_FLANK,
            &mut pileup.run_query,
        );
    }
}

struct ConsensusSeq {
    seq: Vec<u8>,
    ext_start: usize,
    ext_end: usize,
    median_depth: u32,
    n_ambig: usize,
    uncalled_diffs: usize,
    conflicts: usize,
}

/// Builds a consensus sequence for one haplotype from its assigned-read pileup over the stretch
/// its reads cover at `min_depth` (extended contiguously beyond its sites while they do), writing
/// `N` anywhere inside it where depth is below `min_depth` or agreement is below `min_frac`.
/// Reads of a haplotype that carry a VCF indel (its left-aligned event) and reads over it;
/// `dels` holds the haplotype's raw deletions by left-aligned event.
fn read_indel_support(
    pileup: &HapPileup,
    ref_seq: &[u8],
    site: &Site,
    dels: &HashMap<(i64, Vec<u8>), u32>,
) -> (u32, u32) {
    let p = site.event.0.max(0) as usize;
    match site.kind {
        haplotype::Kind::Ins => {
            let depth = if p > 0 {
                pileup.at(p - 1).depth.min(pileup.at(p).depth)
            } else {
                pileup.at(p).depth
            };
            (pileup.insertion_count(site.event.0, &site.event.1.to_ascii_uppercase()), depth)
        }
        haplotype::Kind::Del => {
            let e = (p + site.event.1.len()).min(ref_seq.len());
            let depth = (p..e).map(|q| pileup.at(q).depth).max().unwrap_or(0);
            let key = (site.event.0, site.event.1.to_ascii_uppercase());
            (dels.get(&key).copied().unwrap_or(0), depth)
        }
        haplotype::Kind::Snv => (0, 0),
    }
}

/// A haplotype's raw deletions counted by left-aligned event.
fn normalized_deletions(pileup: &HapPileup, ref_seq: &[u8]) -> HashMap<(i64, Vec<u8>), u32> {
    let mut out = HashMap::new();
    for (&(s, e), &n) in &pileup.raw_deletions {
        if s < e && e <= ref_seq.len() {
            let event = haplotype::normalize_event(ref_seq, s as i64, ref_seq[s..e].to_ascii_uppercase());
            *out.entry(event).or_insert(0) += n;
        }
    }
    out
}

/// The PASS small indels (left out of phasing) that `rows[target_range]` carry: on a row when
/// at least `min_depth` reads over the indel show it and either its share reaches
/// [`CONSENSUS_MIN_FRACTION`] (fixed/consensus) or its share is at least 0.5 and another row on the
/// same contig with `min_depth` reads over it shows it in at most that share less 0.4.
fn carried_read_indels<'a>(
    ref_seq: &[u8],
    contig: &str,
    read_indels: &'a [Site],
    rows: &[&HapPileup],
    target_range: std::ops::Range<usize>,
    min_depth: usize,
) -> Vec<Vec<&'a Site>> {
    let mut carried = vec![Vec::new(); target_range.len()];
    if rows.is_empty() || target_range.is_empty() {
        return carried;
    }
    let covered = |p: usize| rows.iter().any(|r| r.at(p).depth as usize >= min_depth);
    let cands: Vec<&Site> = read_indels
        .iter()
        .filter(|s| s.contig == contig && covered(s.event.0.max(0) as usize))
        .collect();
    if cands.is_empty() {
        return carried;
    }
    let dels: Vec<HashMap<(i64, Vec<u8>), u32>> =
        if cands.iter().any(|s| s.kind == haplotype::Kind::Del) {
            rows.iter().map(|r| normalized_deletions(r, ref_seq)).collect()
        } else {
            vec![HashMap::new(); rows.len()]
        };
    for site in cands {
        let support: Vec<(u32, u32)> = rows
            .iter()
            .zip(&dels)
            .map(|(r, d)| read_indel_support(r, ref_seq, site, d))
            .collect();
        let share =
            |(c, d): (u32, u32)| (d as usize >= min_depth).then(|| f64::from(c) / f64::from(d));
        for (local_idx, r) in target_range.clone().enumerate() {
            let (c, d) = support[r];
            let Some(s_r) = share((c, d)) else { continue };
            if (c as usize) < min_depth {
                continue;
            }
            let fixed = s_r >= CONSENSUS_MIN_FRACTION;
            let contrast = s_r >= 0.5
                && support
                    .iter()
                    .enumerate()
                    .any(|(o, &sd)| o != r && share(sd).is_some_and(|s_o| s_o <= s_r - 0.4));
            if fixed || contrast {
                carried[local_idx].push(site);
            }
        }
    }
    carried
}

fn build_consensus_sequence(
    ref_seq: &[u8],
    block_sites: &[Site],
    bits: &[u8],
    pileup: &HapPileup,
    min_depth: usize,
    min_frac: f64,
    read_indels: &[&Site],
) -> ConsensusSeq {
    let (site_first, site_last_end) = if block_sites.is_empty() {
        (0usize, ref_seq.len())
    } else {
        let first = (block_sites[0].pos0.max(0) as usize).min(ref_seq.len());
        let last_end = block_sites
            .iter()
            .map(|s| s.pos0.max(0) as usize + s.reference.len())
            .max()
            .unwrap_or(first + 1)
            .max(first)
            .min(ref_seq.len());
        (first, last_end)
    };

    let mut ext_start = site_first;
    while ext_start > 0 && pileup.at(ext_start - 1).depth as usize >= min_depth {
        ext_start -= 1;
    }
    let mut ext_end = site_last_end;
    while ext_end < ref_seq.len() && pileup.at(ext_end).depth as usize >= min_depth {
        ext_end += 1;
    }
    // Where the haplotype's own reads end, `N` with an isolated modelled base at each called
    // site says nothing the table does not: the sequence stops there.
    let covered = |p: usize| pileup.at(p).depth as usize >= min_depth;
    let Some(first) = (ext_start..ext_end).find(|&p| covered(p)) else {
        return ConsensusSeq {
            seq: Vec::new(),
            ext_start: 0,
            ext_end: 0,
            median_depth: 0,
            n_ambig: 0,
            uncalled_diffs: 0,
            conflicts: 0,
        };
    };
    let last = (first..ext_end).rev().find(|&p| covered(p)).expect("first is covered");
    (ext_start, ext_end) = (first, last + 1);

    let mut depths: Vec<u32> = (ext_start..ext_end).map(|p| pileup.at(p).depth).collect();
    depths.sort_unstable();
    let median_depth = if depths.is_empty() {
        0
    } else {
        depths[depths.len() / 2]
    };

    let mut called_snv: HashMap<usize, u8> = HashMap::new();
    let mut called_dels: Vec<(usize, usize, bool)> = Vec::new();
    let mut called_ins: HashMap<usize, Vec<(Vec<u8>, bool)>> = HashMap::new();
    for (&b, s) in bits.iter().zip(block_sites) {
        match s.kind {
            haplotype::Kind::Snv => {
                let p = s.pos0.max(0) as usize;
                if b == 1 {
                    called_snv.insert(p, s.alt[0].to_ascii_uppercase());
                } else {
                    called_snv
                        .entry(p)
                        .or_insert_with(|| s.reference[0].to_ascii_uppercase());
                }
            }
            haplotype::Kind::Del => {
                let ds = s.event.0.max(0) as usize;
                let de = (ds + s.event.1.len()).min(ref_seq.len());
                called_dels.push((ds, de, b == 1));
            }
            haplotype::Kind::Ins => {
                let ip = s.event.0.max(0) as usize;
                called_ins
                    .entry(ip)
                    .or_default()
                    .push((s.event.1.to_ascii_uppercase(), b == 1));
            }
        }
    }

    let proposed = pileup.run_model.as_ref().map_or_else(Vec::new, |(m, tid)| {
        m.consensus_genotypes(*tid, &pileup.run_reads, min_depth, min_frac)
    });
    let mut run_fixes = std::collections::BTreeMap::new();
    let mut run_fixed = vec![false; ext_end - ext_start];
    for fix in proposed {
        if fix.start < ext_start || fix.end > ext_end {
            continue;
        }
        let lo = fix.start.saturating_sub(2);
        let hi = (fix.end + 2).min(ref_seq.len());
        // An allele the haplotype carries beside the run changes it; one it lacks does not.
        if block_sites.iter().zip(bits).any(|(s, &b)| {
            let s0 = s.pos0.max(0) as usize;
            let e = s0 + s.reference.len().max(1);
            b == 1 && s0 < hi && e > lo
        }) || read_indels.iter().any(|s| {
            let s0 = s.pos0.max(0) as usize;
            let e = s0 + s.reference.len().max(1);
            s0 < hi && e > lo
        }) {
            continue;
        }
        let strong_insert = pileup.insertions.iter().any(|(&pos, alleles)| {
            if pos < fix.start as i64 || pos >= fix.end as i64 {
                return false;
            }
            let pos = pos as usize;
            let n = if pos > 0 {
                pileup.at(pos - 1).depth.min(pileup.at(pos).depth)
            } else {
                pileup.at(pos).depth
            };
            alleles.iter().any(|&(ref bases, count)| {
                bases.iter().any(|&b| !b.eq_ignore_ascii_case(&fix.base))
                    && count as usize >= min_depth
                    && f64::from(count) >= min_frac * f64::from(n.max(1))
            })
        });
        let strong_del = pileup.raw_deletions.iter().any(|(&(s, e), &count)| {
            if s >= fix.end || e <= fix.start || (s > fix.start && e < fix.end) {
                return false;
            }
            let n = (s..e).map(|p| pileup.at(p).depth).max().unwrap_or(0);
            count as usize >= min_depth && f64::from(count) >= min_frac * f64::from(n.max(1))
        });
        if strong_insert || strong_del {
            continue;
        }
        for flag in &mut run_fixed[fix.start - ext_start..fix.end - ext_start] {
            *flag = true;
        }
        run_fixes.insert(fix.start, fix);
    }

    let span_depth_at = |pos: usize| -> usize {
        if pos > 0 && pos < ref_seq.len() {
            pileup.at(pos - 1).depth.min(pileup.at(pos).depth) as usize
        } else if pos < ref_seq.len() {
            pileup.at(pos).depth as usize
        } else {
            0
        }
    };

    let mut seq = Vec::with_capacity(ext_end - ext_start);
    let mut n_ambig = 0usize;
    let mut uncalled_diffs = 0usize;
    let mut conflicts = 0usize;

    // Group raw deletions in [ext_start, ext_end) by left-normalized event so right-shifted gaps
    // on individual reads count toward the same event and are never double-deleted.
    struct DelGroup {
        norm: (i64, Vec<u8>),
        total_count: u32,
        rep: (usize, usize),
        rep_count: u32,
        raw_spans: Vec<(usize, usize)>,
    }
    let mut raw_del_list: Vec<((usize, usize), u32)> = pileup
        .raw_deletions
        .iter()
        .filter(|&(&(s, e), &cnt)| cnt > 0 && s < e && e <= ref_seq.len() && s >= ext_start && e <= ext_end)
        .map(|(&span, &cnt)| (span, cnt))
        .collect();
    raw_del_list.sort_unstable_by_key(|&((s, e), _)| (s, e));
    let mut del_group_map: std::collections::BTreeMap<(i64, Vec<u8>), DelGroup> =
        std::collections::BTreeMap::new();
    for ((s, e), cnt) in raw_del_list {
        let deleted = ref_seq[s..e].to_ascii_uppercase();
        let norm = haplotype::normalize_event(ref_seq, s as i64, deleted);
        del_group_map
            .entry(norm.clone())
            .and_modify(|g| {
                g.total_count += cnt;
                g.raw_spans.push((s, e));
                if cnt > g.rep_count || (cnt == g.rep_count && (s, e) < g.rep) {
                    g.rep = (s, e);
                    g.rep_count = cnt;
                }
            })
            .or_insert_with(|| DelGroup {
                norm,
                total_count: cnt,
                rep: (s, e),
                rep_count: cnt,
                raw_spans: vec![(s, e)],
            });
    }
    let del_groups: Vec<DelGroup> = del_group_map.into_values().collect();
    let del_count_for = |norm: &(i64, Vec<u8>)| -> u32 {
        del_groups
            .binary_search_by(|g| g.norm.cmp(norm))
            .map_or(0, |idx| del_groups[idx].total_count)
    };

    let mut active_called_dels: Vec<(usize, usize)> = Vec::new();
    for &(ds, de, active) in &called_dels {
        if ds >= de || de > ref_seq.len() {
            continue;
        }
        let norm_key = (ds as i64, ref_seq[ds..de].to_ascii_uppercase());
        let ev_depth = (ds..de)
            .map(|p| pileup.at(p).depth as usize)
            .max()
            .unwrap_or(0);
        let ev_cnt = del_count_for(&norm_key);
        let ev_supported = ev_depth >= min_depth
            && ev_cnt as usize >= min_depth
            && (ev_cnt as f64 / ev_depth as f64) >= min_frac;
        let all_del = pileup.raw_deletions.is_empty()
            && (ds..de).all(|p| {
                let dc = pileup.at(p);
                (dc.depth as usize) >= min_depth && (dc.del as f64 / dc.depth as f64) >= min_frac
            });
        if active {
            active_called_dels.push((ds, de));
            if ev_depth >= min_depth && !ev_supported && !all_del {
                conflicts += 1;
            }
        } else if ev_supported || all_del {
            conflicts += 1;
        }
    }
    // Small indels left out of phasing that this haplotype's reads carry and another row's lack
    // (`carried_read_indels`) are written like the model's own.
    let mut read_ins: HashMap<usize, Vec<u8>> = HashMap::new();
    for s in read_indels {
        let p = s.event.0.max(0) as usize;
        match s.kind {
            haplotype::Kind::Del => {
                let e = p + s.event.1.len();
                if p >= ext_start
                    && e <= ext_end
                    && !active_called_dels.iter().any(|&(ds, de)| p < de && e > ds)
                {
                    active_called_dels.push((p, e));
                    uncalled_diffs += 1;
                    conflicts += (p..e).filter(|q| called_snv.contains_key(q)).count();
                }
            }
            haplotype::Kind::Ins => {
                if (p > ext_start || (p == 0 && ext_start == 0))
                    && p < ext_end
                    && !called_ins.get(&p).is_some_and(|l| l.iter().any(|(_, a)| *a))
                {
                    read_ins.insert(p, s.event.1.to_ascii_uppercase());
                }
            }
            haplotype::Kind::Snv => {}
        }
    }

    const SHIFT_GUARD: usize = 5;
    let mut shifted_active_del_pos = vec![false; ext_end - ext_start];
    let mark_raw_spans = |spans: &[(usize, usize)], mask: &mut [bool]| {
        for &(s, e) in spans {
            for p in s.max(ext_start)..e.min(ext_end) {
                mask[p - ext_start] = true;
            }
        }
    };
    let mut suppressed_groups = vec![false; del_groups.len()];
    for (gi, g) in del_groups.iter().enumerate() {
        let apply_span = if g.norm.0 >= ext_start as i64
            && (g.norm.0 as usize + g.norm.1.len()) <= ext_end
        {
            (g.norm.0 as usize, g.norm.0 as usize + g.norm.1.len())
        } else {
            g.rep
        };
        let (as_, ae) = apply_span;
        let matches_active = active_called_dels
            .iter()
            .any(|&(ds, de)| g.norm.0 == ds as i64 && g.norm.1 == ref_seq[ds..de].to_ascii_uppercase());
        let suppresses_active = matches_active
            || active_called_dels.iter().any(|&(ds, de)| {
                let overlaps = as_ < de && ae > ds;
                if overlaps {
                    return true;
                }
                let nearby = as_ <= de.saturating_add(SHIFT_GUARD)
                    && ae.saturating_add(SHIFT_GUARD) >= ds;
                if !nearby {
                    return false;
                }
                let dom_norm = (ds as i64, ref_seq[ds..de].to_ascii_uppercase());
                let dom_cnt = del_count_for(&dom_norm);
                let dom_depth = (ds.min(as_)..de.max(ae))
                    .map(|p| pileup.at(p).depth as usize)
                    .max()
                    .unwrap_or(0);
                if dom_depth >= min_depth
                    && ((dom_cnt + g.total_count) as f64) > 1.2 * dom_depth as f64
                {
                    return false;
                }
                if (ae - as_) == (de - ds) {
                    return true;
                }
                let lo = ds.min(as_).saturating_sub(3);
                let hi = de.max(ae).saturating_add(3).min(ref_seq.len());
                let with_c: Vec<u8> = ref_seq[lo..as_]
                    .iter()
                    .chain(&ref_seq[ae..hi])
                    .map(|b| b.to_ascii_uppercase())
                    .collect();
                let with_dom: Vec<u8> = ref_seq[lo..ds]
                    .iter()
                    .chain(&ref_seq[de..hi])
                    .map(|b| b.to_ascii_uppercase())
                    .collect();
                let reference: Vec<u8> = ref_seq[lo..hi]
                    .iter()
                    .map(|b| b.to_ascii_uppercase())
                    .collect();
                let ed_dom = crate::indel_model::edit_distance(&with_c, &with_dom);
                let ed_ref = crate::indel_model::edit_distance(&with_c, &reference);
                ed_dom < ed_ref && ed_dom <= 2 && ed_dom < (ae - as_).min(de - ds)
            });
        if suppresses_active {
            suppressed_groups[gi] = true;
            mark_raw_spans(&g.raw_spans, &mut shifted_active_del_pos);
        }
    }

    // Reads can supply a deletion the model left out, including one it phased as absent and one
    // over called substitutions (the model's state there was inferred, since the reads have no
    // base); an active called deletion it overlaps, or an active called insertion inside it, stays.
    let mut uncalled_candidates: Vec<(usize, usize, u32, usize, bool)> = Vec::new();
    for (gi, g) in del_groups.iter().enumerate() {
        if suppressed_groups[gi] {
            continue;
        }
        let (as_, ae) = if g.norm.0 >= ext_start as i64
            && (g.norm.0 as usize + g.norm.1.len()) <= ext_end
        {
            (g.norm.0 as usize, g.norm.0 as usize + g.norm.1.len())
        } else if g.rep.0 >= ext_start && g.rep.1 <= ext_end {
            g.rep
        } else {
            continue;
        };
        if (as_..ae).any(|p| p >= ext_start && p < ext_end && run_fixed[p - ext_start]) {
            continue;
        }
        if active_called_dels.iter().any(|&(ds, de)| as_ < de && ae > ds)
            || (as_ + 1..ae).any(|p| called_ins.get(&p).is_some_and(|l| l.iter().any(|(_, a)| *a)))
        {
            continue;
        }
        let ev_depth = (as_..ae)
            .map(|p| pileup.at(p).depth as usize)
            .max()
            .unwrap_or(0);
        if ev_depth < min_depth || (g.total_count as usize) < min_depth {
            continue;
        }
        let frac = g.total_count as f64 / ev_depth as f64;
        let exact = frac >= min_frac;
        // Beside an active called deletion that this haplotype's reads do not carry together with
        // the group (they show one or the other), the group is that deletion written another way.
        let near_active = active_called_dels.iter().any(|&(ds, de)| {
            if !(as_ <= de + SHIFT_GUARD && ae + SHIFT_GUARD >= ds) {
                return false;
            }
            let dom_cnt = del_count_for(&(ds as i64, ref_seq[ds..de].to_ascii_uppercase()));
            let dom_depth = (ds.min(as_)..de.max(ae))
                .map(|p| pileup.at(p).depth as usize)
                .max()
                .unwrap_or(0);
            !(dom_depth >= min_depth && ((dom_cnt + g.total_count) as f64) > 1.2 * dom_depth as f64)
        });
        let modal_clustered = !exact
            && !near_active
            && frac >= 0.50
            && (as_..ae).all(|p| pileup.at(p).depth as usize >= min_depth)
            && {
                let mut min_del_frac = 1.0f64;
                let mut sum_del_frac = 0.0f64;
                let len = (ae - as_) as f64;
                for p in as_..ae {
                    let c = pileup.at(p);
                    let df = c.del as f64 / c.depth as f64;
                    min_del_frac = min_del_frac.min(df);
                    sum_del_frac += df;
                }
                min_del_frac >= 0.70 && (sum_del_frac / len) >= min_frac
            };
        if exact || modal_clustered {
            uncalled_candidates.push((as_, ae, g.total_count, gi, exact));
        }
    }
    uncalled_candidates.sort_by(|a, b| {
        b.4.cmp(&a.4)
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| a.0.cmp(&b.0))
            .then_with(|| (b.1 - b.0).cmp(&(a.1 - a.0)))
    });
    let mut selected_uncalled_dels: Vec<(usize, usize)> = Vec::new();
    for (as_, ae, _, gi, _) in uncalled_candidates {
        if selected_uncalled_dels.iter().any(|&(s, e)| as_ < e && ae > s) {
            continue;
        }
        selected_uncalled_dels.push((as_, ae));
        mark_raw_spans(&del_groups[gi].raw_spans, &mut shifted_active_del_pos);
        uncalled_diffs += 1;
        conflicts += (as_..ae).filter(|p| called_snv.contains_key(p)).count();
    }

    let in_any = |spans: &[(usize, usize)], pos: usize| -> bool {
        spans.iter().any(|&(s, e)| pos >= s && pos < e)
    };
    let strictly_inside_any = |spans: &[(usize, usize)], pos: usize| -> bool {
        spans.iter().any(|&(s, e)| s < pos && pos < e)
    };

    for (pos, &ref_base) in ref_seq.iter().enumerate().take(ext_end).skip(ext_start) {
        if let Some(fix) = run_fixes.get(&pos) {
            seq.extend(std::iter::repeat_n(fix.base, fix.length));
            if fix.length != fix.end - fix.start {
                uncalled_diffs += 1;
            }
        }
        if run_fixed[pos - ext_start] {
            continue;
        }
        let sdepth = span_depth_at(pos);
        if let Some(c_ins_list) = called_ins.get(&pos) {
            for (ins_bases, active) in c_ins_list {
                let obs = pileup.insertion_count(pos as i64, ins_bases) as usize;
                let supported = sdepth >= min_depth
                    && obs >= min_depth
                    && (obs as f64 / sdepth as f64) >= min_frac;
                if *active {
                    seq.extend_from_slice(ins_bases);
                    if sdepth >= min_depth && !supported {
                        conflicts += 1;
                    }
                } else if supported {
                    conflicts += 1;
                }
            }
        }
        if let Some(bases) = read_ins.get(&pos) {
            if !strictly_inside_any(&active_called_dels, pos)
                && !strictly_inside_any(&selected_uncalled_dels, pos)
            {
                seq.extend_from_slice(bases);
                uncalled_diffs += 1;
            }
        }
        // Alternative insertions at one position are mutually exclusive: keep an active model
        // allele (and its conflict above), rather than concatenating a competing uncalled allele.
        if sdepth >= min_depth
            && !called_ins
                .get(&pos)
                .is_some_and(|list| list.iter().any(|(_, active)| *active))
            && !read_ins.contains_key(&pos)
            && !strictly_inside_any(&active_called_dels, pos)
            && !strictly_inside_any(&selected_uncalled_dels, pos)
        {
            // No active called allele is here, so every observed one competes, a called allele
            // the model phased as absent included.
            let mut best_uncalled_ins: Option<(&[u8], u32)> = None;
            let observed = pileup.insertions.get(&(pos as i64));
            for (bases, cnt) in observed.into_iter().flatten() {
                let cnt = *cnt;
                if (cnt as usize) >= min_depth
                    && (cnt as f64 / sdepth as f64) >= min_frac
                    && best_uncalled_ins.is_none_or(|(_, bc)| cnt > bc)
                {
                    best_uncalled_ins = Some((bases.as_slice(), cnt));
                }
            }
            if let Some((bases, _)) = best_uncalled_ins {
                seq.extend_from_slice(bases);
                uncalled_diffs += 1;
            } else {
                // Noisy reads write one insertion differently: when insertions together reach
                // `min_frac`, the modal length's column-wise majority is written.
                let list = observed.map(Vec::as_slice).unwrap_or(&[]);
                let total: u32 = list.iter().map(|(_, c)| c).sum();
                if total as usize >= min_depth && f64::from(total) >= min_frac * sdepth as f64 {
                    let mut by_len: std::collections::BTreeMap<usize, u32> =
                        std::collections::BTreeMap::new();
                    for (b, c) in list {
                        *by_len.entry(b.len()).or_insert(0) += c;
                    }
                    let (len, n_len) = by_len
                        .iter()
                        .max_by_key(|&(&l, &n)| (n, std::cmp::Reverse(l)))
                        .map(|(&l, &n)| (l, n))
                        .expect("non-empty");
                    if n_len as usize >= min_depth {
                        let mut cons = Vec::with_capacity(len);
                        for i in 0..len {
                            let mut col: HashMap<u8, u32> = HashMap::new();
                            for (b, c) in list.iter().filter(|(b, _)| b.len() == len) {
                                *col.entry(b[i].to_ascii_uppercase()).or_insert(0) += c;
                            }
                            let (&base, &n) = col
                                .iter()
                                .max_by_key(|&(&b, &n)| (n, std::cmp::Reverse(b)))
                                .expect("column");
                            if 2 * n < n_len {
                                break;
                            }
                            cons.push(base);
                        }
                        if cons.len() == len {
                            seq.extend_from_slice(&cons);
                            uncalled_diffs += 1;
                        }
                    }
                }
            }
        }

        if in_any(&active_called_dels, pos) || in_any(&selected_uncalled_dels, pos) {
            continue;
        }

        let c = pileup.at(pos);
        let depth = c.depth as usize;
        let del_supported = depth >= min_depth && (c.del as f64 / depth as f64) >= min_frac;

        if let Some(&model_base) = called_snv.get(&pos) {
            let mut base = model_base;
            if depth >= min_depth {
                let (best_b, best_cnt) = c.best_base();
                let base_supported = (best_cnt as f64 / depth as f64) >= min_frac;
                if del_supported || (base_supported && best_b != model_base) {
                    conflicts += 1;
                }
                // The haplotype's state at a called site can be inferred (an allele its reads show was
                // not called, so the state came from a relative); reads that agree on another base win.
                if base_supported && best_b != model_base {
                    base = best_b;
                    uncalled_diffs += 1;
                }
            }
            seq.push(base);
            continue;
        }

        if depth < min_depth {
            seq.push(b'N');
            n_ambig += 1;
        } else {
            let base_depth = depth - c.del as usize;
            let del_frac = c.del as f64 / depth as f64;
            let (best_b, best_cnt) = c.best_base();
            if shifted_active_del_pos[pos - ext_start] {
                if base_depth >= min_depth && (best_cnt as f64 / base_depth as f64) >= min_frac {
                    if best_b != ref_base {
                        uncalled_diffs += 1;
                    }
                    seq.push(best_b);
                } else {
                    seq.push(ref_base);
                }
            } else if del_frac < 0.50 && base_depth >= min_depth {
                // Do not let moderate deletion noise (<50%) mask a clear reference base across non-deleted reads.
                if best_b == ref_base && (best_cnt as f64 / base_depth as f64) >= min_frac {
                    seq.push(best_b);
                } else if best_b != ref_base && (best_cnt as f64 / depth as f64) >= min_frac {
                    uncalled_diffs += 1;
                    seq.push(best_b);
                } else {
                    seq.push(b'N');
                    n_ambig += 1;
                }
            } else {
                seq.push(b'N');
                n_ambig += 1;
            }
        }
    }

    ConsensusSeq {
        seq,
        ext_start,
        ext_end,
        median_depth,
        n_ambig,
        uncalled_diffs,
        conflicts,
    }
}

fn write_fasta_record<W: Write>(out: &mut W, header: &str, seq: &[u8]) -> Result<()> {
    writeln!(out, ">{header}")?;
    for chunk in seq.chunks(80) {
        out.write_all(chunk)?;
        writeln!(out)?;
    }
    Ok(())
}

/// Reference interval `[lo, hi)` whose reads bear on each block's alleles.
fn block_spans(sites: &[Site], blocks: &[Block]) -> Vec<(i64, i64)> {
    blocks
        .iter()
        .map(|block| {
            let lo = sites[block.sites[0]].pos0.max(0);
            let hi = block
                .sites
                .iter()
                .map(|&s| sites[s].pos0 + sites[s].reference.len() as i64 + 1)
                .max()
                .unwrap_or(lo + 1);
            (lo, hi)
        })
        .collect()
}

/// Block indices by contig, in block order within each contig.
fn contig_groups(blocks: &[Block]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut index: HashMap<&str, usize> = HashMap::new();
    for (b, block) in blocks.iter().enumerate() {
        let g = *index.entry(block.contig.as_str()).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[g].push(b);
    }
    groups
}

/// Whether an alignment over `[start, end)` overlaps `span`, as an indexed fetch of `span` decides
/// (an alignment without reference length occupies its start).
fn overlaps(start: i64, end: i64, span: (i64, i64)) -> bool {
    start < span.1 && end.max(start + 1) > span.0
}

/// Whether haplotype `ha` of block `a` and `hb` of block `b` differ at more than
/// `ASSIGN_MAX_MISMATCH_FRACTION` of the alleles the two blocks share (so cannot be one genome).
fn haplotypes_contradict(a: &Block, ha: usize, b: &Block, hb: usize) -> bool {
    let (shared, differ) = shared_alleles(a, ha, b, hb);
    differ > 0 && differ as f64 > ASSIGN_MAX_MISMATCH_FRACTION * shared as f64
}

/// The alleles haplotype `ha` of block `a` and `hb` of block `b` both hold, and how many of them
/// differ.
fn shared_alleles(a: &Block, ha: usize, b: &Block, hb: usize) -> (usize, usize) {
    let (pa, pb) = (&a.rows[ha].0, &b.rows[hb].0);
    let (mut i, mut j, mut shared, mut differ) = (0, 0, 0usize, 0usize);
    while i < a.sites.len() && j < b.sites.len() {
        match a.sites[i].cmp(&b.sites[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared += 1;
                differ += usize::from(pa[i] != pb[j]);
                i += 1;
                j += 1;
            }
        }
    }
    (shared, differ)
}

/// One molecule scored against the haplotypes of one block where it informs at least one allele.
struct ReadAssignment {
    read: usize,
    block_idx: usize,
    hap: Option<usize>,
    posterior: f64,
    margin: f64,
    informative: usize,
    mismatches: usize,
}

/// Whether `new` should replace `old` as a molecule's primary row: an assigned row over an
/// unassigned one, then more informative sites, then the larger margin; ties keep the earlier block.
fn prefer_primary(new: &ReadAssignment, old: &ReadAssignment) -> bool {
    if new.hap.is_some() != old.hap.is_some() {
        return new.hap.is_some();
    }
    if new.informative != old.informative {
        return new.informative > old.informative;
    }
    if new.margin != old.margin {
        return new.margin > old.margin;
    }
    new.block_idx < old.block_idx
}

/// A molecule's informed alleles in one block: (index among the block's sites, state), by index.
type SparseStates = Vec<(usize, u8)>;

/// Adds one record's states to its molecule's, marking alleles where mates disagree `CONFLICT`.
fn merge_states(into: &mut SparseStates, add: &[(usize, u8)]) {
    if into.is_empty() {
        into.extend_from_slice(add);
        return;
    }
    let mut merged = Vec::with_capacity(into.len() + add.len());
    let (mut a, mut b) = (0, 0);
    while a < into.len() || b < add.len() {
        if b == add.len() || (a < into.len() && into[a].0 < add[b].0) {
            merged.push(into[a]);
            a += 1;
        } else if a == into.len() || add[b].0 < into[a].0 {
            merged.push(add[b]);
            b += 1;
        } else {
            let state = if into[a].1 == add[b].1 {
                into[a].1
            } else {
                haplotype::CONFLICT
            };
            merged.push((into[a].0, state));
            a += 1;
            b += 1;
        }
    }
    *into = merged;
}

/// Scores every molecule overlapping each reconstructed block against its haplotypes (`blocks`),
/// optionally writing per-read assignments (`assign_path`: one row per molecule and block it
/// informs, with one primary row per molecule) and/or consensus FASTA sequences of the rows of
/// `out_blocks` (`consensus_fasta_path`): every molecule assigned in a block builds the rows its
/// haplotype's `routes` name, over their stretches. Without `--chimeras split` the two block lists
/// are the same and each haplotype's reads build it whole.
#[allow(clippy::too_many_arguments)]
fn assign_reads_and_consensus(
    bam: &mut bam::IndexedReader,
    contig_order: &[String],
    reference: &HashMap<String, Vec<u8>>,
    primers: &crate::reference::Intervals,
    sites: &[Site],
    read_indels: &[Site],
    blocks: &[Block],
    sets: &[WrittenSet],
    cfg: &ReconstructConfig,
    assign_path: Option<&Path>,
    summary: &mut ReconstructSummary,
) -> Result<()> {
    let header = bam.header().clone();
    let eps = cfg.error_rate.clamp(1e-12, 1.0 - 1e-12);
    let ln_match = (1.0 - eps).ln();
    let ln_miss = eps.ln();
    let mut upper_reference: HashMap<&str, Vec<u8>> = HashMap::new();
    for block in blocks {
        if !upper_reference.contains_key(block.contig.as_str()) {
            let Some(seq) = reference.get(&block.contig) else {
                bail!(
                    "VCF contig {} is absent from the reference FASTA",
                    block.contig
                );
            };
            upper_reference.insert(block.contig.as_str(), seq.to_ascii_uppercase());
        }
    }
    // A read bears on alleles from this far left of its start up to just past its end, as when
    // the haplotypes were fitted (`ReadCache`).
    let max_ref = sites
        .iter()
        .map(|s| s.reference.len() as i64)
        .max()
        .unwrap_or(1);
    let margin = cfg.reads.max_span + max_ref + 1;
    struct ReadMeta {
        qname: Vec<u8>,
        rg: Option<String>,
        pos: Option<i64>,
        mol_key: u128,
    }
    let mut names: Vec<ReadMeta> = Vec::new();
    let mut ids: crate::read_identity::KeyMap<usize> = Default::default();
    let mut mol_scratch: Vec<u8> = Vec::new();
    let mut states: Vec<u8> = Vec::new();
    let mut informed: SparseStates = Vec::new();
    let spans = block_spans(sites, blocks);
    let groups = contig_groups(blocks);
    // Molecules of each block, in the order their first record comes in the BAM.
    let mut block_molecules: Vec<Vec<(usize, SparseStates)>> = vec![Vec::new(); blocks.len()];
    for group in &groups {
        let contig = &blocks[group[0]].contig;
        let Some(tid) = header.tid(contig.as_bytes()) else {
            bail!("VCF contig {contig} is absent from the BAM");
        };
        let seq = &upper_reference[contig.as_str()];
        // The contig's alleles from the group's first to last; each read's states are worked out
        // once over them and handed to the blocks it overlaps.
        let gmin = group
            .iter()
            .map(|&b| blocks[b].sites[0])
            .min()
            .expect("non-empty");
        let gmax = group
            .iter()
            .flat_map(|&b| blocks[b].sites.last())
            .max()
            .copied()
            .expect("non-empty");
        let members: Vec<usize> = (gmin..=gmax)
            .filter(|&i| sites[i].contig == *contig)
            .collect();
        let local: Vec<Site> = members.iter().map(|&i| sites[i].clone()).collect();
        let block_local: Vec<Vec<usize>> = group
            .iter()
            .map(|&b| {
                blocks[b]
                    .sites
                    .iter()
                    .map(|s| members.binary_search(s).expect("block site on its contig"))
                    .collect()
            })
            .collect();
        let mut by_read: Vec<HashMap<usize, usize>> = vec![HashMap::new(); group.len()];
        let lo = group.iter().map(|&b| spans[b].0).min().expect("non-empty");
        let hi = group.iter().map(|&b| spans[b].1).max().expect("non-empty");
        // One pass over the contig's reads; each is scored against the blocks it overlaps.
        bam.fetch((tid, lo, hi))?;
        let mut rec = bam::Record::new();
        while let Some(result) = bam.read(&mut rec) {
            result?;
            let voff = bam.tell();
            if crate::bam_io::is_unusable(&rec, cfg.reads.min_mapq, cfg.reads.exclude_duplicates) {
                continue;
            }
            let (start, end) = (rec.pos(), rec.cigar().end_pos());
            let first = local.partition_point(|s| s.pos0 < start - margin);
            let stop = local.partition_point(|s| s.pos0 <= end + 2);
            if first >= stop || !group.iter().any(|&b| overlaps(start, end, spans[b])) {
                continue;
            }
            states.clear();
            states.resize(stop - first, haplotype::NA);
            haplotype::read_states(
                &rec,
                &local[first..stop],
                seq,
                &cfg.reads,
                primers,
                &mut states,
            );
            if states
                .iter()
                .all(|&s| s != haplotype::REF && s != haplotype::ALT)
            {
                continue;
            }
            let mut read: Option<usize> = None;
            for (g, &b) in group.iter().enumerate() {
                if !overlaps(start, end, spans[b]) {
                    continue;
                }
                let bl = &block_local[g];
                let from = bl.partition_point(|&l| l < first);
                let to = bl.partition_point(|&l| l < stop);
                informed.clear();
                informed.extend((from..to).filter_map(|i| {
                    let state = states[bl[i] - first];
                    (state == haplotype::REF || state == haplotype::ALT).then_some((i, state))
                }));
                if informed.is_empty() {
                    continue;
                }
                let read = *read.get_or_insert_with(|| {
                    let key = crate::read_identity::molecule_key_at(&mut mol_scratch, &rec, Some(voff));
                    *ids.entry(key).or_insert_with(|| {
                        let id = names.len();
                        let rg = match rec.aux(b"RG") {
                            Ok(bam::record::Aux::String(s)) => Some(s.to_owned()),
                            _ => None,
                        };
                        let pos = (!rec.is_paired()).then(|| rec.pos() + 1);
                        names.push(ReadMeta {
                            qname: rec.qname().to_vec(),
                            rg,
                            pos,
                            mol_key: key,
                        });
                        id
                    })
                });
                let molecules = &mut block_molecules[b];
                match by_read[g].entry(read) {
                    std::collections::hash_map::Entry::Occupied(slot) => {
                        merge_states(&mut molecules[*slot.get()].1, &informed);
                    }
                    std::collections::hash_map::Entry::Vacant(slot) => {
                        slot.insert(molecules.len());
                        molecules.push((read, informed.clone()));
                    }
                }
            }
        }
    }
    let mut rows: Vec<ReadAssignment> = Vec::new();
    // For each row left unassigned, the haplotype whose consensus it builds, if any.
    let mut shared_reads: Vec<Vec<usize>> = Vec::new();
    for (block_idx, block) in blocks.iter().enumerate() {
        let k = block.rows.len();
        let mut ln_lik = vec![0.0; k];
        let mut terms = vec![0.0; k + 1]; // final term: none of the fitted haplotypes
        let mut mismatches = vec![0usize; k];
        for (read, mol_states) in std::mem::take(&mut block_molecules[block_idx]) {
            let informative = mol_states
                .iter()
                .filter(|&&(_, s)| s == haplotype::REF || s == haplotype::ALT)
                .count();
            if informative == 0 {
                continue;
            }
            for (h, (bits, freq, _, _)) in block.rows.iter().enumerate() {
                let mm = mol_states
                    .iter()
                    .filter(|&&(i, s)| match s {
                        haplotype::REF => bits[i] != 0,
                        haplotype::ALT => bits[i] != 1,
                        _ => false,
                    })
                    .count();
                mismatches[h] = mm;
                let matches = informative - mm;
                let ll = matches as f64 * ln_match + mm as f64 * ln_miss;
                ln_lik[h] = ll;
                terms[h] = (freq * (1.0 - ASSIGN_NONE_PRIOR)).max(1e-300).ln() + ll;
            }
            terms[k] = ASSIGN_NONE_PRIOR.ln() + informative as f64 * 0.5f64.ln();
            let lse = log_sum_exp(&terms);
            let mut order: Vec<usize> = (0..k).collect();
            order.sort_by(|&a, &b| terms[b].partial_cmp(&terms[a]).expect("finite"));
            let h1 = order[0];
            let p1 = (terms[h1] - lse).exp();
            let p_none = (terms[k] - lse).exp();
            let (margin, like_better) = if k > 1 {
                let h2 = order[1];
                let p2 = (terms[h2] - lse).exp();
                (p1 - p2.max(p_none), ln_lik[h1] > ln_lik[h2] + 1e-12)
            } else {
                (p1 - p_none, true)
            };
            let fits = (mismatches[h1] as f64) <= ASSIGN_MAX_MISMATCH_FRACTION * informative as f64;
            let assigned =
                fits && like_better && p1 >= ASSIGN_MIN_POSTERIOR && margin >= ASSIGN_MIN_MARGIN;
            // A molecule that cannot choose between haplotypes because they are the
            // same wherever it reads them (a stretch they share) most likely comes from the most
            // frequent of them, and builds that one's consensus: a long row there would otherwise
            // have no depth. (Rarer ones may differ there at alleles not called.)
            let mut alike: Vec<usize> = Vec::new();
            if !assigned && fits && k > 1 {
                let same = |h: usize| {
                    mol_states.iter().all(|&(i, s)| {
                        !(s == haplotype::REF || s == haplotype::ALT)
                            || block.rows[h].0[i] == block.rows[h1].0[i]
                    })
                };
                alike = (0..k).filter(|&h| same(h)).collect();
                let p_alike: f64 = alike.iter().map(|&h| (terms[h] - lse).exp()).sum();
                let p_other = (0..k)
                    .filter(|h| !alike.contains(h))
                    .map(|h| (terms[h] - lse).exp())
                    .fold(p_none, f64::max);
                if alike.len() < 2
                    || p_alike < ASSIGN_MIN_POSTERIOR
                    || p_alike - p_other < ASSIGN_MIN_MARGIN
                {
                    alike.clear();
                }
                alike.truncate(1);
            }
            shared_reads.push(alike);
            rows.push(ReadAssignment {
                read,
                block_idx,
                hap: assigned.then_some(h1),
                posterior: p1,
                margin,
                informative,
                mismatches: mismatches[h1],
            });
        }
    }

    // One primary row per molecule; the summary counts molecules by it.
    let mut primary: Vec<Option<usize>> = vec![None; names.len()];
    for (i, row) in rows.iter().enumerate() {
        let slot = &mut primary[row.read];
        if slot.is_none_or(|j| prefer_primary(row, &rows[j])) {
            *slot = Some(i);
        }
    }
    // A molecule is one genome: an assignment in another block whose haplotype contradicts the
    // primary one over the alleles both blocks hold is the weaker call (a close relative matching
    // a block's only haplotype at the few alleles the read informs) and is withdrawn.
    let mut contradicts: HashMap<(usize, usize, usize, usize), bool> = HashMap::new();
    for i in 0..rows.len() {
        let (Some(h), Some(p)) = (rows[i].hap, primary[rows[i].read]) else {
            continue;
        };
        let (pb, ph) = (rows[p].block_idx, rows[p].hap.unwrap_or(usize::MAX));
        if p == i || ph == usize::MAX {
            continue;
        }
        let b = rows[i].block_idx;
        let conflict = *contradicts
            .entry((pb, ph, b, h))
            .or_insert_with(|| haplotypes_contradict(&blocks[pb], ph, &blocks[b], h));
        if conflict {
            rows[i].hap = None;
        }
    }
    let mut is_primary = vec![false; rows.len()];
    for &i in primary.iter().flatten() {
        is_primary[i] = true;
        if rows[i].hap.is_some() {
            summary.assigned_reads += 1;
        } else {
            summary.unassigned_reads += 1;
        }
    }
    if let Some(path) = assign_path {
        let mut w = std::io::BufWriter::new(
            std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
        );
        writeln!(
            w,
            "read\tcontig\tblock\thaplotype\tassignment\tposterior\tmargin\tinformative_sites\tmismatches\tprimary\tmosaic\tread_group\tpos\tmolecule"
        )?;
        for (row, &prim) in rows.iter().zip(&is_primary) {
            let b_num = row.block_idx + 1;
            let ReadMeta {
                qname: ref raw_name,
                ref rg,
                pos,
                mol_key,
            } = names[row.read];
            let name = String::from_utf8_lossy(raw_name);
            let (hap, label) = match row.hap {
                Some(h) => {
                    let id = blocks[row.block_idx].id(h) + 1;
                    (format!("H{id}"), format!("b{b_num}/H{id}"))
                }
                None => ("unassigned".to_owned(), "unassigned".to_owned()),
            };
            writeln!(
                w,
                "{name}\t{}\t{b_num}\t{hap}\t{label}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{mol_key:032x}",
                blocks[row.block_idx].contig,
                row.posterior,
                row.margin,
                row.informative,
                row.mismatches,
                u8::from(prim),
                row.hap.map_or(".", |h| sets[0].routes[row.block_idx].labels[h].as_str()),
                rg.as_deref().unwrap_or("."),
                pos.map_or_else(|| ".".to_owned(), |p| p.to_string()),
            )?;
        }
        w.flush()?;
    }

    // One pass over the reads builds the consensus of every table's haplotypes: the tables differ
    // only in where the reads of a mosaic go (`ReadRoutes`).
    let fasta_sets: Vec<&WrittenSet> = sets.iter().filter(|set| set.fasta.is_some()).collect();
    if fasta_sets.is_empty() {
        return Ok(());
    }
    // Every molecule assigned in a block builds that block's consensus, as does one alike for
    // several of its haplotypes (unless its primary haplotype contradicts the one it builds) that
    // lies within the block's alleles, so that it does not extend the sequence beyond them.
    let mut assigned_by_block: Vec<HashMap<usize, Vec<usize>>> = vec![HashMap::new(); blocks.len()];
    let mut alike_by_block: Vec<HashSet<usize>> = vec![HashSet::new(); blocks.len()];
    // Per table and written row: reads assigned to it, and reads of mosaics split into it that build it.
    let mut assigned_counts: Vec<Vec<Vec<usize>>> = fasta_sets
        .iter()
        .map(|set| set.blocks.iter().map(|b| vec![0; b.rows.len()]).collect())
        .collect();
    let mut mosaic_counts = assigned_counts.clone();
    for (i, row) in rows.iter().enumerate() {
        let primary_hap = primary[row.read]
            .filter(|&p| p != i)
            .and_then(|p| rows[p].hap.map(|h| (rows[p].block_idx, h)));
        // Direct assignment: a molecule phased in this block builds its consensus unless its
        // primary haplotype contradicts it. Shared reads on long reads additionally require at
        // least one shared phased allele so disjoint blocks do not leak unphased reads.
        let agrees_direct = |h: usize| {
            primary_hap.is_none_or(|(pb, ph)| {
                !haplotypes_contradict(&blocks[pb], ph, &blocks[row.block_idx], h)
            })
        };
        let agrees_shared = |h: usize| {
            primary_hap.is_none_or(|(pb, ph)| {
                if cfg.reads.long_reads {
                    let (shared, diff) = shared_alleles(&blocks[pb], ph, &blocks[row.block_idx], h);
                    shared > 0 && diff == 0
                } else {
                    !haplotypes_contradict(&blocks[pb], ph, &blocks[row.block_idx], h)
                }
            })
        };
        if let Some(h) = row.hap {
            if agrees_direct(h) {
                assigned_by_block[row.block_idx].insert(row.read, vec![h]);
                for (k, set) in fasta_sets.iter().enumerate() {
                    match set.routes[row.block_idx].routes[h].as_slice() {
                        &[(from, to, o)] if from == i64::MIN && to == i64::MAX => {
                            assigned_counts[k][row.block_idx][o] += 1
                        }
                        pieces => {
                            let mut built: Vec<usize> = pieces.iter().map(|p| p.2).collect();
                            built.sort_unstable();
                            built.dedup();
                            for o in built {
                                mosaic_counts[k][row.block_idx][o] += 1;
                            }
                        }
                    }
                }
            }
            continue;
        }
        let alike: Vec<usize> = shared_reads[i]
            .iter()
            .copied()
            .filter(|&h| agrees_shared(h))
            .collect();
        if !alike.is_empty() {
            assigned_by_block[row.block_idx].insert(row.read, alike);
            alike_by_block[row.block_idx].insert(row.read);
        }
    }
    let run_model = if cfg.reads.long_reads {
        Some(crate::run_length::train_consensus(
            bam, reference, primers, &cfg.reads,
        )?)
    } else {
        None
    };
    let mut pileups: Vec<Vec<Vec<HapPileup>>> = fasta_sets
        .iter()
        .map(|set| {
            set.blocks
                .iter()
                .map(|b| (0..b.rows.len()).map(|_| HapPileup::default()).collect())
                .collect()
        })
        .collect();
    if let Some(ref model) = run_model {
        for (k, set) in fasta_sets.iter().enumerate() {
            for (b, block) in set.blocks.iter().enumerate() {
                let tid = header
                    .tid(block.contig.as_bytes())
                    .expect("checked while assigning");
                for pileup in &mut pileups[k][b] {
                    pileup.run_model = Some((model.clone(), tid));
                }
            }
        }
    }
    for group in &groups {
        let contig = &blocks[group[0]].contig;
        let tid = header
            .tid(contig.as_bytes())
            .expect("checked while assigning");
        let seq = &upper_reference[contig.as_str()];
        let wanted: Vec<usize> = group
            .iter()
            .copied()
            .filter(|&b| !assigned_by_block[b].is_empty())
            .collect();
        if wanted.is_empty() {
            continue;
        }
        let lo = wanted.iter().map(|&b| spans[b].0).min().expect("non-empty");
        let hi = wanted.iter().map(|&b| spans[b].1).max().expect("non-empty");
        bam.fetch((tid, lo, hi))?;
        let mut rec = bam::Record::new();
        while let Some(result) = bam.read(&mut rec) {
            result?;
            let voff = bam.tell();
            if crate::bam_io::is_unusable(&rec, cfg.reads.min_mapq, cfg.reads.exclude_duplicates) {
                continue;
            }
            let Some(&read) = ids.get(&crate::read_identity::molecule_key_at(
                &mut mol_scratch,
                &rec,
                Some(voff),
            )) else {
                continue;
            };
            let (start, end) = (rec.pos(), rec.cigar().end_pos());
            for &b in &wanted {
                if !overlaps(start, end, spans[b])
                    || alike_by_block[b].contains(&read) && (start < spans[b].0 || end > spans[b].1)
                {
                    continue;
                }
                for &h in assigned_by_block[b].get(&read).into_iter().flatten() {
                    for (k, set) in fasta_sets.iter().enumerate() {
                        for &(from, to, o) in &set.routes[b].routes[h] {
                            accumulate_read(&rec, seq, contig, &cfg.reads, primers, (from, to), &mut pileups[k][b][o]);
                        }
                    }
                }
            }
        }
    }
    let clonal_records =
        clonal_consensus_records(bam, contig_order, reference, primers, read_indels, blocks, cfg, run_model.as_ref())?;

    for (k, set) in fasta_sets.iter().enumerate() {
        let fasta_path = set.fasta.expect("only tables with a FASTA");
        let mut w = std::io::BufWriter::new(
            std::fs::File::create(fasta_path)
                .with_context(|| format!("creating {}", fasta_path.display()))?,
        );
        for (block_idx, block) in set.blocks.iter().enumerate() {
            let b_num = block_idx + 1;
            let seq = &upper_reference[block.contig.as_str()];
            let block_sites: Vec<Site> = block.sites.iter().map(|&s| sites[s].clone()).collect();
            let (assigned_counts, mosaic_counts) = (&assigned_counts[k][block_idx], &mosaic_counts[k][block_idx]);
            let site_first = (block_sites[0].pos0.max(0) as usize).min(seq.len()) + 1;
            let site_last = block_sites
                .iter()
                .map(|s| s.pos0.max(0) as usize + s.reference.len())
                .max()
                .unwrap_or(site_first)
                .min(seq.len());
            let inf = block.total.round() as usize;
            let n_sites = block_sites.len();
            let mut contig_rows: Vec<&HapPileup> = Vec::new();
            let mut target_start = 0usize;
            for (ob, ob_block) in set.blocks.iter().enumerate() {
                if ob_block.contig == block.contig {
                    if ob == block_idx {
                        target_start = contig_rows.len();
                    }
                    contig_rows.extend(pileups[k][ob].iter());
                }
            }
            let target_end = target_start + pileups[k][block_idx].len();
            let carried = carried_read_indels(
                seq,
                &block.contig,
                read_indels,
                &contig_rows,
                target_start..target_end,
                CONSENSUS_MIN_DEPTH,
            );
            for (rank, (bits, freq, rlo, rhi)) in block.rows.iter().enumerate() {
                let rank_num = block.id(rank) + 1;
                let mol = (freq * block.total).round() as usize;
                let (t0, t1) = block.told.get(rank).copied().unwrap_or((0, n_sites));
                let cons = build_consensus_sequence(
                    seq,
                    &block_sites[t0..t1],
                    &bits[t0..t1],
                    &pileups[k][block_idx][rank],
                    CONSENSUS_MIN_DEPTH,
                    CONSENSUS_MIN_FRACTION,
                    &carried[rank],
                );
                let ext_first = cons.ext_start + 1;
                let ext_last = cons.ext_end;
                let mosaic_reads = if set.split {
                    format!(" mosaic_reads={}", mosaic_counts[rank])
                } else {
                    String::new()
                };
                let hdr = format!(
                    "b{b_num}_H{rank_num} contig={} span={ext_first}..{ext_last} sites_span={site_first}..{site_last} frequency={freq:.6} ci={rlo:.6}..{rhi:.6} molecules={mol} informative_molecules={inf} assigned_reads={}{mosaic_reads} median_depth={} n_sites={n_sites} n_ambig={} uncalled_diffs={} conflicts={}",
                    block.contig,
                    assigned_counts[rank],
                    cons.median_depth,
                    cons.n_ambig,
                    cons.uncalled_diffs,
                    cons.conflicts,
                );
                if cons.seq.is_empty() {
                    continue;
                }
                write_fasta_record(&mut w, &hdr, &cons.seq)?;
            }
        }
        write_clonal_records(&mut w, set.blocks.len(), &clonal_records)?;
        w.flush()?;
    }
    Ok(())
}

/// Writes reconstructed haplotype sequences over each block's genomic span in FASTA format.
fn write_haplotype_fasta(
    reference: &HashMap<String, Vec<u8>>,
    sites: &[Site],
    blocks: &[Block],
    clonal: &[ClonalRecord],
    path: &Path,
) -> Result<()> {
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    for (block_idx, block) in blocks.iter().enumerate() {
        let block_num = block_idx + 1;
        let members: Vec<&Site> = block.sites.iter().map(|&s| &sites[s]).collect();
        if members.is_empty() {
            continue;
        }
        let Some(ref_seq) = reference.get(&block.contig) else {
            bail!(
                "VCF contig {} is absent from the reference FASTA",
                block.contig
            );
        };
        let start0 = (members[0].pos0.max(0) as usize).min(ref_seq.len());
        let end0 = members
            .iter()
            .map(|s| s.pos0.max(0) as usize + s.reference.len())
            .max()
            .unwrap_or(start0 + 1)
            .max(start0)
            .min(ref_seq.len());
        let first = start0 + 1;
        let last = end0;
        let inf = block.total.round() as usize;
        let n_sites = members.len();
        for (rank, (bits, freq, lo, hi)) in block.rows.iter().enumerate() {
            let rank_num = block.id(rank) + 1;
            let mut seq = ref_seq[start0..end0].to_ascii_uppercase();
            let mut edits: Vec<(usize, usize, Vec<u8>)> = Vec::new();
            for (&b, s) in bits.iter().zip(&members) {
                if b != 1 {
                    continue;
                }
                let p = usize::try_from(s.pos0.max(0)).unwrap_or(0);
                if p < start0 {
                    continue;
                }
                if s.reference.len() == 1 && s.alt.len() == 1 {
                    let idx = p - start0;
                    if idx < seq.len() {
                        edits.push((idx, idx + 1, vec![s.alt[0].to_ascii_uppercase()]));
                    }
                } else if s.alt.len() == 1 && s.reference.len() > 1 {
                    let (start, end) = if s.pos0 == 0
                        && !s.reference[0].eq_ignore_ascii_case(&s.alt[0])
                        && s.reference
                            .last()
                            .is_some_and(|b| b.eq_ignore_ascii_case(&s.alt[0]))
                    {
                        (0, (s.reference.len() - 1).min(seq.len()))
                    } else {
                        (
                            p + 1 - start0,
                            (p + s.reference.len() - start0).min(seq.len()),
                        )
                    };
                    if start < end {
                        edits.push((start, end, Vec::new()));
                    }
                } else if s.reference.len() == 1 && s.alt.len() > 1 {
                    let (at, ins) = if s.pos0 == 0
                        && !s.alt[0].eq_ignore_ascii_case(&s.reference[0])
                        && s.alt
                            .last()
                            .is_some_and(|b| b.eq_ignore_ascii_case(&s.reference[0]))
                    {
                        (0, s.alt[..s.alt.len() - 1].to_ascii_uppercase())
                    } else {
                        (p + 1 - start0, s.alt[1..].to_ascii_uppercase())
                    };
                    if at <= seq.len() {
                        edits.push((at, at, ins));
                    }
                }
            }
            // Insertions (start == end) first, then the longer span of those that start together,
            // so a deletion goes in ahead of an SNV inside it.
            edits.sort_by_key(|e| (e.0, e.0 != e.1, std::cmp::Reverse(e.1), !e.2.is_empty()));
            let mut kept_edits: Vec<(usize, usize, Vec<u8>)> = Vec::with_capacity(edits.len());
            for (start, end, rep) in edits {
                if let Some((ps, pe, _)) = kept_edits.last() {
                    if start < *pe || (start == end && *ps == *pe && start == *ps) {
                        continue;
                    }
                }
                kept_edits.push((start, end, rep));
            }
            for (start, end, rep) in kept_edits.into_iter().rev() {
                seq.splice(start..end, rep);
            }
            let mol = (freq * block.total).round() as usize;
            let hdr = format!(
                "b{block_num}_H{rank_num} contig={} span={first}..{last} frequency={freq:.6} ci={lo:.6}..{hi:.6} molecules={mol} informative_molecules={inf} n_sites={n_sites}",
                block.contig
            );
            write_fasta_record(&mut out, &hdr, &seq)?;
        }
    }
    write_clonal_records(&mut out, blocks.len(), clonal)?;
    out.flush()?;
    Ok(())
}

/// A contig's 100%-share consensus record when the reads cover it but no block was reconstructed on
/// it (a clonal or pure sample): the contig, its consensus from all its reads, and the number of
/// molecules.
type ClonalRecord = (String, ConsensusSeq, usize);

/// One [`ClonalRecord`] for each contig of `contig_order` with reads but no block in `blocks`.
#[allow(clippy::too_many_arguments)]
fn clonal_consensus_records(
    bam: &mut bam::IndexedReader,
    contig_order: &[String],
    reference: &HashMap<String, Vec<u8>>,
    primers: &crate::reference::Intervals,
    read_indels: &[Site],
    blocks: &[Block],
    cfg: &ReconstructConfig,
    run_model: Option<&std::sync::Arc<crate::run_length::RunLengthModel>>,
) -> Result<Vec<ClonalRecord>> {
    let header = bam.header().clone();
    let mut clonal_records: Vec<ClonalRecord> = Vec::new();
    let contigs_with_blocks: HashSet<&str> = blocks.iter().map(|b| b.contig.as_str()).collect();
    let mut mol_scratch = Vec::new();
    for contig in contig_order {
        if contigs_with_blocks.contains(contig.as_str()) {
            continue;
        }
        let Some(tid) = header.tid(contig.as_bytes()) else {
            continue;
        };
        let Some(raw_seq) = reference.get(contig) else {
            continue;
        };
        let upper_seq = raw_seq.to_ascii_uppercase();
        if upper_seq.is_empty() {
            continue;
        }
        let mut pileup = HapPileup::default();
        if let Some(model) = run_model {
            pileup.run_model = Some((model.clone(), tid));
        }
        let mut seen_mols: HashSet<u128> = HashSet::new();
        bam.fetch((tid, 0, upper_seq.len() as i64))?;
        let mut rec = bam::Record::new();
        while let Some(result) = bam.read(&mut rec) {
            result?;
            let voff = bam.tell();
            if crate::bam_io::is_unusable(&rec, cfg.reads.min_mapq, cfg.reads.exclude_duplicates) {
                continue;
            }
            seen_mols.insert(crate::read_identity::molecule_key_at(
                &mut mol_scratch,
                &rec,
                Some(voff),
            ));
            accumulate_read(
                &rec,
                &upper_seq,
                contig,
                &cfg.reads,
                primers,
                (i64::MIN, i64::MAX),
                &mut pileup,
            );
        }
        if seen_mols.is_empty() {
            continue;
        }
        let carried = carried_read_indels(
            &upper_seq,
            contig,
            read_indels,
            &[&pileup],
            0..1,
            CONSENSUS_MIN_DEPTH,
        );
        let cons = build_consensus_sequence(
            &upper_seq,
            &[],
            &[],
            &pileup,
            CONSENSUS_MIN_DEPTH,
            CONSENSUS_MIN_FRACTION,
            &carried[0],
        );
        if !cons.seq.is_empty() {
            clonal_records.push((contig.clone(), cons, seen_mols.len()));
        }
    }
    Ok(clonal_records)
}

/// Writes the clonal records after a file's `n_blocks` blocks, numbered on from the last block so
/// no record shares an ID with a block's.
fn write_clonal_records<W: Write>(w: &mut W, n_blocks: usize, records: &[ClonalRecord]) -> Result<()> {
    for (j, (contig, cons, n_reads)) in records.iter().enumerate() {
        let b_num = n_blocks + j + 1;
        let ext_first = cons.ext_start + 1;
        let ext_last = cons.ext_end;
        let hdr = format!(
            "b{b_num}_H1 contig={contig} span={ext_first}..{ext_last} sites_span=0..0 frequency=1.000000 ci=1.000000..1.000000 molecules={n_reads} informative_molecules={n_reads} assigned_reads={n_reads} median_depth={} n_sites=0 n_ambig={} uncalled_diffs={} conflicts={}",
            cons.median_depth,
            cons.n_ambig,
            cons.uncalled_diffs,
            cons.conflicts,
        );
        write_fasta_record(w, &hdr, &cons.seq)?;
    }
    Ok(())
}

struct ContigOutput {
    blocks: Vec<Block>,
    windows: usize,
    /// Windows whose search for haplotypes stopped at `--max-haplotypes-per-block`.
    limited: usize,
    local: usize,
}

#[allow(clippy::too_many_arguments)]
fn reconstruct_contig(
    bam: &mut bam::IndexedReader,
    reference: &HashMap<String, Vec<u8>>,
    primers: &crate::reference::Intervals,
    sites: &[Site],
    site_no_new: &[bool],
    range: (usize, usize),
    max_ref: i64,
    cfg: &ReconstructConfig,
    threads: usize,
) -> Result<ContigOutput> {
    let header = bam.header().clone();
    let mut out = ContigOutput {
        blocks: Vec::new(),
        windows: 0,
        limited: 0,
        local: 0,
    };
    let mut cache: Option<ReadCache> = None;
    let mut fitted: Vec<Fitted> = Vec::new();
    let mut chains: Vec<Chain> = Vec::new();
    let mut residual: Vec<(usize, usize)> = Vec::new();
    let long = cfg.reads.long_reads;
    // Long reads: how far left of a window a join looks for alleles that tell its haplotypes apart.
    let lookback = if long { cfg.reads.max_span } else { 0 };
    let min_fraction = cfg.reads.min_haplotype_fraction;
    let mut i = range.0;
    while i < range.1 {
        let contig = sites[i].contig.clone();
        if cache
            .as_ref()
            .is_none_or(|c| i >= c.to || c.contig != contig)
        {
            let Some(tid) = header.tid(contig.as_bytes()) else {
                bail!("VCF contig {contig} is absent from the BAM");
            };
            let mut from = i;
            while from > 0
                && sites[from - 1].contig == contig
                && sites[i].pos0 - sites[from - 1].pos0 <= lookback
            {
                from -= 1;
            }
            let mut built = ReadCache::build(
                bam, tid, reference, sites, from, &cfg.reads, primers, max_ref,
            )?;
            if built.to <= i {
                built = ReadCache::build(
                    bam, tid, reference, sites, i, &cfg.reads, primers, max_ref,
                )?;
            }
            cache = Some(built);
        }
        let cache_ref = cache.as_ref().expect("cache built above");
        let (j, lo, hi) = haplotype::window_bounds(sites, i, cfg.reads.max_span);
        out.windows += 1;
        let molecules = molecule_rows(cache_ref, i, j, lo, hi);
        for component in components(&molecules, j + 1 - i, cfg.reads.min_molecules) {
            if component.members.len() < 2 {
                continue;
            }
            let own: Vec<usize> = component.members.iter().map(|&s| i + s).collect();
            if chains
                .iter()
                .rev()
                .take_while(|c| c.contig == contig)
                .any(|c| own.iter().all(|s| c.sites.binary_search(s).is_ok()))
            {
                continue; // already covered within an earlier chain
            }
            let mut chain = continues(&chains, &own, &contig, if long { 1 } else { 3 });
            if let Some(c) = chain {
                if own.iter().all(|s| chains[c].sites.binary_search(s).is_ok()) {
                    continue; // nothing beyond the chain
                }
            }
            // The component's own patterns: molecules that inform at least one of its alleles.
            let own_data = component_patterns(&molecules, &component.members, &own, sites, site_no_new, long);
            // A haplotype's identity is carried forward only if the window can tell it from the
            // others: of two that agree over the overlap, the rarer is left to be found again.
            let mut carried: Vec<usize> = Vec::new();
            // Long reads, a join told apart only with molecules: its patterns, alleles, the first
            // of the component's own, and the carried pairs that molecules must join.
            let mut wide: Option<(Patterns, Vec<usize>, usize)> = None;
            let mut checked: Vec<(usize, usize)> = Vec::new();
            let mut sealed: Vec<usize> = Vec::new();
            if let Some(c) = chain {
                let haps = &chains[c].haps;
                let base = overlap_of(&chains[c], &own);
                let pos: Vec<i64> = chains[c].sites.iter().map(|&s| sites[s].pos0).collect();
                let base_apart =
                    |a: usize, k: usize| base.len() >= 3 && sites_apart(haps, &base, a, k, 2);
                let mut clean = false;
                if base.len() >= 3 {
                    (carried, clean) = carry(
                        haps,
                        &pos,
                        min_fraction,
                        long,
                        cfg.reads.tuning.near_copy_events,
                        &base_apart,
                    );
                }
                if long && !clean {
                    // A molecule reaches well beyond the overlap, so a pair the overlap cannot
                    // tell apart may differ further left in the chain, where molecules that also
                    // read beyond the chain can say which of them goes where.
                    let back: Vec<usize> = chains[c]
                        .sites
                        .iter()
                        .copied()
                        .filter(|&s| {
                            s < own[0]
                                && s >= cache_ref.from
                                && sites[own[0]].pos0 - sites[s].pos0 <= lookback
                        })
                        .collect();
                    let first = back.first().copied().unwrap_or(i);
                    let wide_sites: Vec<usize> = back.iter().chain(&own).copied().collect();
                    let overlap = overlap_of(&chains[c], &wide_sites);
                    // Every pair the window's own overlap does not tell apart is checked by
                    // molecules after the fit, so one differing site will do here.
                    carried = carry(haps, &pos, min_fraction, long, cfg.reads.tuning.near_copy_events, &|a, k| {
                        base_apart(a, k) || sites_apart(haps, &overlap, a, k, 1)
                    })
                    .0;
                    for (x, &a) in carried.iter().enumerate() {
                        for &k in &carried[x + 1..] {
                            if !base_apart(a, k) || !base_apart(k, a) {
                                checked.push((a, k));
                            }
                        }
                    }
                    if !carried.is_empty() {
                        let rows = molecule_rows(cache_ref, first, j, sites[first].pos0.max(0), hi);
                        let cols: Vec<usize> = wide_sites.iter().map(|&s| s - first).collect();
                        let mut data = component_patterns(&rows, &cols, &wide_sites, sites, site_no_new, long);
                        data.no_new[..back.len()].fill(true);
                        wide = Some((data, wide_sites, back.len()));
                    }
                } else if !long && !clean && base.len() >= 3 {
                    // On short reads, pairs separated by at least one site in the overlap can
                    // still be carried when paired-end molecules directly bridge that site to
                    // the new alleles (verified by `joined` after the fit).
                    carried = carry(
                        haps,
                        &pos,
                        min_fraction,
                        long,
                        cfg.reads.tuning.near_copy_events,
                        &|a, k| base_apart(a, k) || overlap_diffs(haps, &base, a, k) >= 1,
                    )
                    .0;
                    for (x, &a) in carried.iter().enumerate() {
                        for &k in &carried[x + 1..] {
                            if !base_apart(a, k) || !base_apart(k, a) {
                                checked.push((a, k));
                            }
                        }
                    }
                }
            }
            let (mut data, mut component_sites, mut start) = match wide {
                Some(w) => w,
                None => (own_data, own.clone(), 0),
            };
            let continued = chain;
            let model = loop {
                chain = chain.filter(|_| !carried.is_empty());
                let seeds: Vec<(Vec<u8>, f64)> = chain.map_or_else(Vec::new, |c| {
                    carried
                        .iter()
                        .map(|&a| {
                            let bits = component_sites
                                .iter()
                                .map(|s| {
                                    chains[c]
                                        .sites
                                        .binary_search(s)
                                        .map_or(MISSING, |ci| chains[c].haps[a].bit(ci))
                                })
                                .collect();
                            (bits, chains[c].haps[a].freq)
                        })
                        .collect()
                });
                let model = reconstruct_with_threads(&data, cfg, &seeds, threads);
                let Some(c) = chain.filter(|_| !checked.is_empty()) else {
                    break model;
                };
                // Pairs told apart only left of the window go on only where molecules join both
                // sides; otherwise the window would pair them up by frequency.
                let last = *chains[c].sites.last().expect("a chain has sites");
                let left: Vec<bool> = component_sites.iter().map(|&s| s <= last).collect();
                let fitted_as = |a: usize| {
                    let x = carried.iter().position(|&k| k == a)?;
                    model.ids.iter().position(|&id| id == Some(x))
                };
                let mut torn: Vec<usize> = Vec::new();
                let mut abort_short = false;
                for &(a, k) in &checked {
                    if let (Some(ha), Some(hk)) = (fitted_as(a), fitted_as(k)) {
                        let need = cfg.reads.min_haplotype_molecules;
                        if !joined(&data, &model.haps, ha, hk, &left, need) {
                            if !long {
                                if chains[c].haps[a].freq >= 0.05 && chains[c].haps[k].freq >= 0.05
                                {
                                    abort_short = true;
                                } else {
                                    let drop = if chains[c].haps[a].freq < chains[c].haps[k].freq {
                                        a
                                    } else {
                                        k
                                    };
                                    torn.push(drop);
                                }
                            } else {
                                torn.extend([a, k]);
                            }
                        }
                    }
                }
                if abort_short {
                    carried.clear();
                    checked.clear();
                } else if torn.is_empty() {
                    break model;
                } else {
                    carried.retain(|a| !torn.contains(a));
                    sealed.extend(torn);
                    checked.retain(|(a, k)| carried.contains(a) && carried.contains(k));
                }
                if carried.is_empty() {
                    data = component_patterns(&molecules, &component.members, &own, sites, site_no_new, long);
                    component_sites = own.clone();
                    start = 0;
                }
            };
            out.limited += usize::from(model.at_limit);
            if let Some(c) = chain {
                // Major haplotypes left behind could not be told from another one.
                sealed.extend(
                    (0..chains[c].haps.len())
                        .filter(|a| chains[c].haps[*a].freq >= 0.05 && !carried.contains(a)),
                );
            } else if let Some(c) = continued.filter(|_| long) {
                chains[c].stopped = true;
            }
            let ids: Vec<Option<usize>> =
                model.ids.iter().map(|id| id.map(|j| carried[j])).collect();
            let intervals = frequency_intervals(
                &model,
                &data,
                0x9E37_79B9_7F4A_7C15 ^ (i as u64) << 8,
                threads,
            );
            let freq = site_weighted_pi(&model, &data);
            let index = fitted.len();
            fitted.push(Fitted {
                contig: contig.clone(),
                sites: component_sites,
                haps: model.haps,
                freq,
                ci: intervals,
                total: data.total,
            });
            match chain {
                Some(c) => {
                    absorb(
                        &mut chains[c],
                        index,
                        &fitted[index],
                        &ids,
                        &mut residual,
                        long,
                        start,
                        &sealed,
                    );
                }
                None => {
                    let f = &fitted[index];
                    chains.push(Chain {
                        contig: f.contig.clone(),
                        sites: f.sites.clone(),
                        haps: (0..f.haps.len())
                            .map(|h| ChainHap::new(f, index, h, 0, f.haps[h].clone()))
                            .collect(),
                        ended: Vec::new(),
                        stopped: false,
                        weight: f.total,
                        windows: 1,
                    });
                }
            }
        }
        i = next_start(sites, i, j, cfg.reads.max_span);
    }
    for chain in chains {
        if !long {
            if !chain.haps.is_empty() {
                out.blocks.push(Block {
                    ids: Vec::new(),
                    absorbed: Vec::new(),
                    told: Vec::new(),
                    contig: chain.contig.clone(),
                    sites: chain.sites.clone(),
                    total: chain.weight / chain.windows as f64,
                    rows: chain
                        .haps
                        .into_iter()
                        .map(|h| (h.bits, h.freq, h.lo, h.hi))
                        .collect(),
                });
            }
            // Haplotypes followed over several windows that a later window dropped keep the
            // stretch they were followed over, one block per stretch.
            let mut stretches: std::collections::BTreeMap<(usize, usize), Vec<ChainHap>> =
                std::collections::BTreeMap::new();
            for hap in chain.ended {
                stretches.entry((hap.from, hap.end())).or_default().push(hap);
            }
            for ((from, end), mut haps) in stretches {
                haps.sort_by(|a, b| b.freq.partial_cmp(&a.freq).expect("finite"));
                let total = haps.iter().map(|h| h.weight / h.windows as f64).sum::<f64>()
                    / haps.len() as f64;
                out.blocks.push(Block {
                    ids: Vec::new(),
                    absorbed: Vec::new(),
                    told: Vec::new(),
                    contig: chain.contig.clone(),
                    sites: chain.sites[from..end].to_vec(),
                    total,
                    rows: haps.into_iter().map(|h| (h.bits, h.freq, h.lo, h.hi)).collect(),
                });
            }
            continue;
        }
        // Long reads: one block per stretch that haplotypes were followed over together.
        // Haplotypes (with where each is told apart) by the stretch of chain sites they cover.
        type Stretch = (usize, usize);
        let mut groups: std::collections::BTreeMap<Stretch, Vec<(ChainHap, Stretch)>> =
            std::collections::BTreeMap::new();
        let n_ended = chain.ended.len();
        // Where each haplotype can be told from the more frequent ones: one that ended (or whose
        // chain stopped) where it could not be told apart is a copy since it last differed, and
        // one that started part-way along is a copy until it first differs. Its consensus
        // sequence covers only that stretch.
        let all: Vec<ChainHap> = chain.haps.into_iter().chain(chain.ended).collect();
        let n_alive = all.len() - n_ended;
        let told: Vec<(usize, usize)> = all
            .iter()
            .enumerate()
            .map(|(x, h)| {
                let from = if h.from > 0 {
                    told_from(h, &all)
                } else {
                    h.from
                };
                let end = if h.sealed || (chain.stopped && x < n_alive) {
                    told_until(h, &all)
                } else {
                    h.end()
                };
                (from, end.max(from + 1))
            })
            .collect();
        for (hap, told) in all.into_iter().zip(told) {
            // One seen in a single window below 5% is the least reliable output.
            if chain.windows >= 2 && hap.windows < 2 && hap.freq < 0.05 {
                out.local += 1;
                if !cfg.keep_local {
                    continue;
                }
            }
            groups
                .entry((hap.from, hap.end()))
                .or_default()
                .push((hap, told));
        }
        for ((from, end), mut haps) in groups {
            haps.sort_by(|a, b| b.0.freq.partial_cmp(&a.0.freq).expect("finite"));
            let total = haps
                .iter()
                .map(|h| h.0.weight / h.0.windows as f64)
                .sum::<f64>()
                / haps.len() as f64;
            out.blocks.push(Block {
                ids: Vec::new(),
                absorbed: Vec::new(),
                contig: chain.contig.clone(),
                sites: chain.sites[from..end].to_vec(),
                total,
                told: haps
                    .iter()
                    .map(|(_, (a, b))| (a.clamp(&from, &end) - from, b.clamp(&from, &end) - from))
                    .collect(),
                rows: haps
                    .into_iter()
                    .map(|(h, _)| (h.bits, h.freq, h.lo, h.hi))
                    .collect(),
            });
        }
    }
    for rare in chain_rare(&residual, &fitted) {
        // One seen in a single window below 5% is the least reliable output.
        if rare.windows < 2 && rare.freq < 0.05 {
            out.local += 1;
            if !cfg.keep_local {
                continue;
            }
        }
        let row = (rare.bits, rare.freq, rare.lo, rare.hi);
        if !long {
            if let Some(existing) = out
                .blocks
                .iter_mut()
                .find(|b| b.contig == rare.contig && b.sites == rare.sites)
            {
                if !existing.rows.iter().any(|r| r.0 == row.0) {
                    existing.rows.push(row);
                }
                continue;
            }
        }
        out.blocks.push(Block {
                ids: Vec::new(),
                absorbed: Vec::new(),
            told: Vec::new(),
            contig: rare.contig,
            sites: rare.sites,
            total: rare.weight / rare.windows as f64,
            rows: vec![row],
        });
    }
    Ok(out)
}

pub fn run(
    reference_path: &Path,
    bam_path: &Path,
    vcf_path: &Path,
    output: &Path,
    cfg: &ReconstructConfig,
) -> Result<ReconstructSummary> {
    cfg.reads.validate()?;
    if !cfg.error_rate.is_finite() || !(0.0..1.0).contains(&cfg.error_rate) || cfg.error_rate == 0.0
    {
        bail!("--error-rate must be greater than 0 and less than 1");
    }
    let threads = cfg.threads.max(1);
    let (order, reference) = crate::reference::read_fasta(reference_path)?;
    let primers = match &cfg.reads.primers {
        Some(path) => crate::reference::Intervals::read(path, &reference)?,
        None => crate::reference::Intervals::default(),
    };
    crate::read_identity::validate_anonymous_pairs(bam_path)?;
    let mut hap_summary = haplotype::HaplotypeSummary::default();
    let mut sites = haplotype::load_sites(vcf_path, &reference, &mut hap_summary, true)?;
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening {}", bam_path.display()))?;
    if threads > 1 {
        bam.set_threads(threads)?;
    }
    let masked = if cfg.reads.long_reads {
        mask_deleted_sites(&mut bam, &mut sites, &primers, &cfg.reads)?
    } else {
        0
    };
    // Long reads: indels with high other-allele noise (`OD/DP > 0.20`) mark hypervariable
    // multi-alignment bubbles; sites within ±15 bp remain phased on genuine haplotypes but cannot
    // spawn new haplotypes on their own (`no_new`). Collected before `small_indels` drops 1-2 bp.
    const MESSY_INDEL_OD_FRAC: f64 = 0.20;
    const MESSY_INDEL_WINDOW: i64 = 15;
    let mut messy_indels: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    if cfg.reads.long_reads {
        for s in &sites {
            if s.kind != haplotype::Kind::Snv
                && s.od_frac.is_some_and(|f| f > MESSY_INDEL_OD_FRAC)
            {
                let lo = s.pos0 - MESSY_INDEL_WINDOW;
                let hi = s.pos0 + s.reference.len().max(1) as i64 - 1 + MESSY_INDEL_WINDOW;
                messy_indels.entry(s.contig.clone()).or_default().push((lo, hi));
            }
        }
    }
    // Long reads write noisy one- and two-base indels (especially homopolymer run lengths or
    // high-error classes) inconsistently from read to read, so as phasing sites they split true
    // haplotypes into false near-copies. Sample-clean small indels are kept for phasing; noisy ones
    // stay in the consensus FASTA, which is built from the reads (`carried_read_indels`).
    let mut read_indels: Vec<Site> = Vec::new();
    let small_indels = if cfg.reads.long_reads {
        let (keep, left): (Vec<Site>, Vec<Site>) =
            std::mem::take(&mut sites).into_iter().partition(|s| {
                s.kind == haplotype::Kind::Snv || s.event.1.len() > 2 || is_clean_small_indel(s)
            });
        sites = keep;
        read_indels = left;
        read_indels.len()
    } else {
        0
    };
    let site_no_new: Vec<bool> = if cfg.reads.long_reads {
        sites
            .iter()
            .map(|s| {
                is_noisy_indel(s)
                    || messy_indels
                        .get(&s.contig)
                        .is_some_and(|spans| spans.iter().any(|&(lo, hi)| s.pos0 >= lo && s.pos0 <= hi))
            })
            .collect()
    } else {
        vec![false; sites.len()]
    };
    let mut summary = ReconstructSummary {
        masked,
        small_indels,
        sites: sites.len(),
        unsupported: hap_summary.unsupported,
        conflicting: hap_summary.multiallelic,
        kept_local: cfg.keep_local,
        ..Default::default()
    };
    let max_ref = sites
        .iter()
        .map(|s| s.reference.len() as i64)
        .max()
        .unwrap_or(1);
    let mut contig_ranges: Vec<(usize, usize)> = Vec::new();
    let mut start = 0usize;
    while start < sites.len() {
        let c = &sites[start].contig;
        let mut end = start + 1;
        while end < sites.len() && sites[end].contig == *c {
            end += 1;
        }
        contig_ranges.push((start, end));
        start = end;
    }
    let mut seen_contigs: HashSet<&str> = HashSet::with_capacity(contig_ranges.len());
    let all_distinct = contig_ranges
        .iter()
        .all(|&(s, _)| seen_contigs.insert(sites[s].contig.as_str()));
    let run_ranges = if all_distinct {
        contig_ranges
    } else if sites.is_empty() {
        Vec::new()
    } else {
        vec![(0, sites.len())]
    };
    let mut blocks: Vec<Block> = Vec::new();
    if threads > 1 && run_ranges.len() > 1 {
        let n_workers = threads.min(run_ranges.len());
        let inner_threads = (threads / n_workers).max(1);
        let next_idx = AtomicUsize::new(0);
        let worker_results: Vec<Result<Vec<(usize, ContigOutput)>>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..n_workers)
                .map(|_| {
                    s.spawn(|| -> Result<Vec<(usize, ContigOutput)>> {
                        let mut worker_bam = bam::IndexedReader::from_path(bam_path)
                            .with_context(|| format!("opening {}", bam_path.display()))?;
                        if inner_threads > 1 {
                            worker_bam.set_threads(inner_threads)?;
                        }
                        let mut out = Vec::new();
                        loop {
                            let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                            if idx >= run_ranges.len() {
                                break;
                            }
                            let res = reconstruct_contig(
                                &mut worker_bam,
                                &reference,
                                &primers,
                                &sites,
                                &site_no_new,
                                run_ranges[idx],
                                max_ref,
                                cfg,
                                inner_threads,
                            )?;
                            out.push((idx, res));
                        }
                        Ok(out)
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().expect("contig worker"))
                .collect()
        });
        let mut ordered: Vec<Option<ContigOutput>> =
            (0..run_ranges.len()).map(|_| None).collect();
        for worker_out in worker_results {
            for (idx, res) in worker_out? {
                ordered[idx] = Some(res);
            }
        }
        for res in ordered.into_iter().flatten() {
            summary.windows += res.windows;
            summary.capped += res.limited;
            summary.local += res.local;
            blocks.extend(res.blocks);
        }
    } else {
        for range in run_ranges {
            let res = reconstruct_contig(
                &mut bam,
                &reference,
                &primers,
                &sites,
                &site_no_new,
                range,
                max_ref,
                cfg,
                threads,
            )?;
            summary.windows += res.windows;
            summary.capped += res.limited;
            summary.local += res.local;
            blocks.extend(res.blocks);
        }
    }
    blocks.sort_by(|a, b| (a.sites[0], a.sites.len()).cmp(&(b.sites[0], b.sites.len())));
    summary.max_haplotypes = cfg.max_haplotypes;
    // The tables to write: at `output` as `--chimeras` says, and with `--chimeras both` a second
    // one with the mosaics split.
    let mut targets: Vec<(bool, PathBuf, Option<PathBuf>)> =
        vec![(cfg.chimeras == ChimeraMode::Split, output.to_path_buf(), cfg.fasta.clone())];
    if let Some((table, fasta)) = &cfg.also_split {
        targets.push((true, table.clone(), fasta.clone()));
    }
    let mut outs = Vec::with_capacity(targets.len());
    for (split, table, fasta) in &targets {
        let mut out = std::io::BufWriter::new(
            std::fs::File::create(table).with_context(|| format!("creating {}", table.display()))?,
        );
        writeln!(out, "{TABLE_HEADER}")?;
        outs.push(out);
        summary.tables.push(TableSummary {
            split: *split,
            table: table.clone(),
            fasta: fasta.clone(),
            ..Default::default()
        });
    }
    // Reads are assigned to the haplotypes as reconstructed (`blocks`), whichever tables are written.
    let mut written: Vec<Vec<Block>> = vec![Vec::with_capacity(blocks.len()); targets.len()];
    let mut routes: Vec<Vec<ReadRoutes>> = vec![Vec::with_capacity(blocks.len()); targets.len()];
    let mut linked = vec![false; sites.len()];
    for (n, block) in blocks.iter_mut().enumerate() {
        block
            .rows
            .sort_by(|a, b| b.1.partial_cmp(&a.1).expect("finite"));
        let members: Vec<Site> = block.sites.iter().map(|&s| sites[s].clone()).collect();
        for &s in &block.sites {
            linked[s] = true;
        }
        summary.components += 1;
        summary.widest = summary.widest.max(members[members.len() - 1].pos0 - members[0].pos0 + 1);
        for (k, (split, _, _)) in targets.iter().enumerate() {
            let mut table_block = block.clone();
            let r = write_block(&mut outs[k], n + 1, &mut table_block, &members, *split, &mut summary.tables[k])?;
            routes[k].push(r);
            written[k].push(table_block);
        }
    }
    summary.unlinked_sites = linked.iter().filter(|&&l| !l).count();
    for out in &mut outs {
        out.flush()?;
    }
    let consensus = cfg.fasta_mode == FastaMode::Consensus;
    let sets: Vec<WrittenSet> = targets
        .iter()
        .enumerate()
        .map(|(k, (split, _, fasta))| WrittenSet {
            blocks: &written[k],
            routes: &routes[k],
            fasta: fasta.as_deref().filter(|_| consensus),
            split: *split,
        })
        .collect();
    if cfg.read_assignments.is_some() || sets.iter().any(|set| set.fasta.is_some()) {
        assign_reads_and_consensus(
            &mut bam,
            &order,
            &reference,
            &primers,
            &sites,
            &read_indels,
            &blocks,
            &sets,
            cfg,
            cfg.read_assignments.as_deref(),
            &mut summary,
        )?;
    }
    if !consensus && targets.iter().any(|(_, _, fasta)| fasta.is_some()) {
        // Sites mode (the short-read default) writes no consensus, so a contig with reads but no
        // block (a pure sample) gets the consensus pass's clonal record here.
        let clonal = if order.iter().any(|c| !blocks.iter().any(|b| &b.contig == c)) {
            let run_model = if cfg.reads.long_reads {
                Some(crate::run_length::train_consensus(&mut bam, &reference, &primers, &cfg.reads)?)
            } else {
                None
            };
            clonal_consensus_records(&mut bam, &order, &reference, &primers, &read_indels, &blocks, cfg, run_model.as_ref())?
        } else {
            Vec::new()
        };
        for (k, (_, _, fasta)) in targets.iter().enumerate() {
            if let Some(path) = fasta {
                write_haplotype_fasta(&reference, &sites, &written[k], &clonal, path)?;
            }
        }
    }
    Ok(summary)
}

/// One table as written, for the read pass: its blocks and the routes of their reads, and where
/// its consensus FASTA goes.
struct WrittenSet<'a> {
    blocks: &'a [Block],
    routes: &'a [ReadRoutes],
    fasta: Option<&'a Path>,
    split: bool,
}

/// Columns of the haplotype table.
const TABLE_HEADER: &str = "block\tcontig\tfirst_pos\tlast_pos\tn_sites\tsites\thaplotype\tpattern\tmolecules\tinformative_molecules\tfrequency\tci_low\tci_high\tparent\tparent_alleles\tclade_frequency\tmosaic\tabsorbed";

/// Relates the haplotypes of block `n` (rows in decreasing frequency) to each other, returns its
/// mosaics to the haplotypes they copy when `split` (`--chimeras split`), and writes its rows to
/// the table. Returns the routes of the block's reads.
fn write_block<W: Write>(
    out: &mut W,
    n: usize,
    block: &mut Block,
    members: &[Site],
    split: bool,
    summary: &mut TableSummary,
) -> Result<ReadRoutes> {
    let label = haplotype::block_label(members);
    let (first, last) = (members[0].pos0 + 1, members[members.len() - 1].pos0 + 1);
    let written_before = summary.haplotypes;
    let mut rel = relations(&block.rows);
    let routes = if split {
        let (joins, freq, r) = split_block(block, members);
        summary.mosaics += joins;
        summary.mosaic_molecules += freq * block.total;
        rel = relations(&block.rows);
        r
    } else {
        let mut r = ReadRoutes::whole(block.rows.len());
        for (h, (rl, row)) in rel.iter().zip(&block.rows).enumerate() {
            if let Some((parents, breaks)) = &rl.join {
                summary.mosaics += 1;
                summary.mosaic_molecules += row.1 * block.total;
                r.labels[h] = mosaic_label(parents, breaks, members);
            }
        }
        r
    };
    let allele = |i: usize, to_alt: bool| {
        let s = &members[i];
        let (r, a) = (String::from_utf8_lossy(&s.reference), String::from_utf8_lossy(&s.alt));
        if to_alt { format!("{}:{r}>{a}", s.pos0 + 1) } else { format!("{}:{a}>{r}", s.pos0 + 1) }
    };
    for (rank, (bits, freq, lo, hi)) in block.rows.iter().enumerate() {
        let pattern: String = bits
            .iter()
            .map(|&b| if b == 1 { '1' } else { '0' })
            .collect();
        let r = &rel[rank];
        let (parent, changes) = match r.parent {
            None => (".".to_owned(), ".".to_owned()),
            Some(p) => {
                let from = &block.rows[p].0;
                let changes: Vec<String> = (0..bits.len())
                    .filter(|&i| (bits[i] == 1) != (from[i] == 1))
                    .map(|i| allele(i, bits[i] == 1))
                    .collect();
                (format!("H{}", block.id(p) + 1), if changes.is_empty() { ".".to_owned() } else { changes.join(",") })
            }
        };
        let mosaic = r.join.as_ref().map_or(".".to_owned(), |(parents, breaks)| {
            let ids: Vec<usize> = parents.iter().map(|&p| block.id(p)).collect();
            mosaic_label(&ids, breaks, members)
        });
        let absorbed = match block.absorbed.get(rank) {
            Some(took) if !took.is_empty() => {
                took.iter().map(|(d, f)| format!("H{}:{f:.6}", d + 1)).collect::<Vec<_>>().join(",")
            }
            _ => ".".to_owned(),
        };
        writeln!(
            out,
            "{n}\t{}\t{first}\t{last}\t{}\t{label}\tH{}\t{pattern}\t{}\t{}\t{freq:.6}\t{lo:.6}\t{hi:.6}\t{parent}\t{changes}\t{:.6}\t{mosaic}\t{absorbed}",
            block.contig,
            members.len(),
            block.id(rank) + 1,
            (freq * block.total).round() as usize,
            block.total.round() as usize,
            r.clade,
        )?;
        summary.haplotypes += 1;
    }
    let written = summary.haplotypes - written_before;
    summary.per_block = if written_before == 0 {
        (written, written)
    } else {
        (summary.per_block.0.min(written), summary.per_block.1.max(written))
    };
    Ok(routes)
}

pub fn render_summary(s: &ReconstructSummary, style: &Style) -> String {
    let n = |v: usize| thousands(v as u64);
    let mut left_out = Vec::new();
    for (count, what) in [
        (s.unsupported, "of unsupported types"),
        (s.conflicting, "overlapping indels"),
        (s.masked, "beside heavily deleted bases"),
        (s.small_indels, "one- or two-base indels"),
    ] {
        if count > 0 {
            left_out.push(format!("{} {what}", n(count)));
        }
    }
    let blocks = match s.components {
        1 => format!("1 phase block ({} bp)", n(s.widest as usize)),
        c => format!("{} phase blocks (widest {} bp)", n(c), n(s.widest as usize)),
    };
    let mut out = format!("  Alleles: {} phased in {blocks}", n(s.sites - s.unlinked_sites));
    if s.unlinked_sites > 0 {
        out += &format!(", {} unlinked", n(s.unlinked_sites));
    }
    if !left_out.is_empty() {
        out += &format!("; left out: {}", left_out.join(", "));
    }
    out += "\n";
    let count = |t: &TableSummary| {
        let mut c = n(t.haplotypes);
        if s.components > 1 {
            let (lo, hi) = t.per_block;
            let range = if lo == hi { n(lo) } else { format!("{}-{}", n(lo), n(hi)) };
            c += &format!(" ({range} per phase block)");
        }
        c
    };
    for t in &s.tables {
        let molecules = thousands(t.mosaic_molecules.round() as u64);
        if !t.split {
            out += &format!("  Haplotypes: {}", count(t));
            if t.mosaics > 0 {
                out += &format!(", {} of them mosaics of more frequent ones ({molecules} molecules)", n(t.mosaics));
            }
        } else if s.tables.len() == 1 {
            out += &format!("  Haplotypes: {}", count(t));
            if t.mosaics > 0 {
                out += &format!(", after returning {} mosaics ({molecules} molecules) to the haplotypes they copy", n(t.mosaics));
            }
        } else {
            out += &format!("  Haplotypes split: {}", count(t));
            out += &match t.mosaics {
                0 => ", no mosaics to return".to_owned(),
                m => format!(", after returning {} mosaics to the haplotypes they copy", n(m)),
            };
        }
        out += "\n";
    }
    if s.assigned_reads + s.unassigned_reads > 0 {
        out += &format!(
            "  Reads assigned: {} of {}\n",
            n(s.assigned_reads),
            n(s.assigned_reads + s.unassigned_reads)
        );
    }
    if s.local > 0 && !s.kept_local {
        out += &format!(
            "  {} {} rare haplotypes (below 5%) found in only one window left out (--keep-local)\n",
            style.info(),
            n(s.local)
        );
    }
    if s.capped > 0 {
        out += &format!(
            "  {} --max-haplotypes-per-block {} was reached in {} of {} windows; the reads of further haplotypes count towards those found\n",
            style.warn(),
            s.max_haplotypes,
            n(s.capped),
            n(s.windows)
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_routes_send_each_stretch_of_a_mosaic_to_the_genome_that_keeps_it() {
        let snv = |pos0: i64| Site {
            contig: "c".into(),
            pos0,
            reference: b"A".to_vec(),
            alt: b"G".to_vec(),
            kind: haplotype::Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let members: Vec<Site> = [100, 200, 300, 400].into_iter().map(snv).collect();
        // Kept: H1 and H2. H4 (sites 0-1 from H1, 2-3 from H3) went first; H3 (site 0 from H1,
        // 1-3 from H2) went in a later round, so H4's stretch from H3 follows H3's pieces.
        let kept = Block {
            contig: "c".into(),
            sites: (0..4).collect(),
            rows: vec![(vec![0; 4], 0.6, 0.6, 0.6), (vec![1; 4], 0.4, 0.4, 0.4)],
            total: 100.0,
            told: Vec::new(),
            ids: vec![0, 1],
            absorbed: Vec::new(),
        };
        let folded = vec![(3, vec![0, 2], vec![2]), (2, vec![0, 1], vec![1])];
        let r = split_routes(&kept, 4, &folded, &members);
        let whole = |row| vec![(i64::MIN, i64::MAX, row)];
        assert_eq!(r.routes[0], whole(0));
        assert_eq!(r.routes[1], whole(1));
        // Up to the last site before a switch, and from the first after it.
        assert_eq!(r.routes[2], vec![(i64::MIN, 101, 0), (200, i64::MAX, 1)]);
        assert_eq!(r.routes[3], vec![(i64::MIN, 201, 0), (300, i64::MAX, 1)]);
        assert_eq!(r.labels, vec![".", ".", "H1/H2:101-201", "H1/H3:201-301"]);
    }

    #[test]
    fn haplotypes_sit_below_their_nearest_genome_and_joins_are_split_back_to_their_parents() {
        let row = |bits: [u8; 8], f: f64| (bits.to_vec(), f, f, f);
        let rows = vec![
            row([0, 0, 0, 0, 0, 0, 0, 0], 0.40),
            row([1, 1, 1, 1, 1, 1, 1, 1], 0.30),
            row([0, 0, 0, 0, 1, 1, 1, 1], 0.12), // the first's 5' half, the second's 3' half
            row([1, 1, 0, 0, 0, 1, 1, 1], 0.10), // second, first, second again: two switches beat three differences
            row([0, 0, 0, 0, 0, 0, 0, 1], 0.08), // one site from the first: a near copy, not a join
        ];
        let rel = relations(&rows);
        assert_eq!(rel[1].parent, Some(0));
        assert_eq!(rel[2].join, Some((vec![0, 1], vec![4])));
        assert_eq!(rel[3].join, Some((vec![1, 0, 1], vec![2, 5])));
        assert_eq!((rel[4].parent, rel[4].join.is_none()), (Some(0), true));
        // Joins are not passed up: 0.40 + 0.30 (the second sits below the first) + 0.08.
        assert!((rel[0].clade - 0.78).abs() < 1e-9);
        let mut block = Block {
            contig: "c".into(),
            sites: (0..8).collect(),
            rows,
            total: 100.0,
            told: Vec::new(),
            ids: Vec::new(),
            absorbed: Vec::new(),
        };
        let mut folded = Vec::new();
        let (joins, freq) = split_joins(&mut block, &rel, &[100, 200, 300, 400, 500, 600, 700, 800], &mut folded);
        assert_eq!(folded, vec![(2, vec![0, 1], vec![4]), (3, vec![1, 0, 1], vec![2, 5])]);
        assert_eq!((joins, block.rows.len()), (2, 3));
        assert!((freq - 0.22).abs() < 1e-9);
        // The rows keep their names (ids) and record what each mosaic gave them.
        assert_eq!(block.ids, vec![0, 1, 4]);
        assert_eq!(block.absorbed[0].iter().map(|(d, _)| *d).collect::<Vec<_>>(), vec![2, 3]);
        assert!((block.absorbed[0][1].1 - 0.10 * 300.0 / 700.0).abs() < 1e-9);
        assert!(block.absorbed[2].is_empty());
        // Positions 100-800 (700 bp): the first join switches at 450; the second at 250 and 550.
        let first = 0.40 + 0.12 * 350.0 / 700.0 + 0.10 * 300.0 / 700.0;
        let second = 0.30 + 0.12 * 350.0 / 700.0 + 0.10 * 400.0 / 700.0;
        assert!((block.rows[0].1 - first).abs() < 1e-9 && (block.rows[1].1 - second).abs() < 1e-9);
        assert!((block.rows.iter().map(|r| r.1).sum::<f64>() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn dense_differences_count_as_several_events_and_a_smear_as_one() {
        let count = |positions: &[i64]| {
            let mut event = EventCounter::default();
            positions.iter().for_each(|&p| event.add(p));
            event.n
        };
        // Mismatches smeared over 40 bp by one misalignment: one event.
        assert_eq!(count(&[100, 104, 109, 115, 122, 131, 140]), 1);
        // 72 differences 3 bp apart over 213 bp (a distinct plasmid insert): several events.
        let dense: Vec<i64> = (0..72).map(|i| 2556 + 3 * i).collect();
        assert!(count(&dense) >= 3, "{}", count(&dense));
        // Sites more than EVENT_GAP apart are separate events.
        assert_eq!(count(&[10, 30, 50]), 3);
    }

    #[test]
    fn haplotype_continuing_a_more_frequent_one_is_told_apart_past_its_end() {
        let hap = |from: usize, bits: &[u8], freq: f64| ChainHap {
            from,
            bits: bits.to_vec(),
            freq,
            lo: freq,
            hi: freq,
            weight: 1.0,
            windows: 2,
            origin: (0, 0),
            sealed: false,
        };
        // Chain sites 0..5 and 2..8 agree where both were followed: past site 5 the later one is
        // its own (HCV: a 16% haplotype's sequence was cut to its last site).
        let early = [hap(0, &[0, 1, 0, 1, 0], 0.34)];
        assert_eq!(told_from(&hap(2, &[0, 1, 0, 1, 1, 0], 0.16), &early), 5);
        // Mirrored: 4..10 agrees with 0..6 where both were followed, so 0..4 is its own.
        let late = [hap(4, &[0, 1, 1, 0, 1, 0], 0.34)];
        assert_eq!(told_until(&hap(0, &[1, 0, 0, 1, 0, 1], 0.16), &late), 4);
        // A full copy of a more frequent haplotype is still left one site.
        assert_eq!(told_from(&hap(1, &[1, 0, 1], 0.1), &early), 3);
    }

    #[test]
    fn ordinary_private_haplotypes_do_not_inherit_ultra_rare_molecule_floor() {
        let mut cfg = cfg();
        cfg.reads.long_reads = true;
        cfg.reads.min_haplotype_molecules = 5;
        cfg.reads.min_haplotype_fraction = 0.0025;
        for (major, minor, expected) in [(393., 7., 2), (9993., 7., 1), (9988., 12., 2)] {
            let mut d = data(&[(&[0, 0, 0, 0], major), (&[1, 1, 1, 1], minor)]);
            d.pos = vec![100, 150, 200, 250];
            let model = reconstruct(&d, &cfg, &[]);
            assert_eq!(
                model.haps.len(),
                expected,
                "major={major} minor={minor}: {:?}",
                model.pi
            );
        }
    }

    fn data(rows: &[(&[u8], f64)]) -> Patterns {
        Patterns::new(
            rows[0].0.len(),
            rows.iter().map(|(r, _)| r.to_vec()).collect(),
            rows.iter().map(|(_, c)| *c).collect(),
        )
    }

    fn cfg() -> ReconstructConfig {
        ReconstructConfig {
            reads: HaplotypeConfig::default(),
            max_haplotypes: 8,
            error_rate: 0.01,
            keep_local: false,
            read_assignments: None,
            fasta: None,
            fasta_mode: FastaMode::default(),
            chimeras: ChimeraMode::default(),
            also_split: None,
            threads: 1,
        }
    }

    #[test]
    fn two_haplotypes_with_partial_molecules_and_errors_are_recovered() {
        // 80% 0000, 20% 1111; some molecules cover only part; a few single-site errors.
        let d = data(&[
            (&[0, 0, 0, 0], 700.0),
            (&[1, 1, 1, 1], 180.0),
            (&[0, 0, MISSING, MISSING], 50.0),
            (&[MISSING, MISSING, 1, 1], 20.0),
            (&[0, 1, 0, 0], 3.0),
            (&[0, 0, 0, 1], 3.0),
            (&[1, 1, 0, 1], 2.0),
        ]);
        let m = reconstruct(&d, &cfg(), &[]);
        assert_eq!(m.haps.len(), 2, "{:?}", m.haps);
        let (major, minor) = if m.pi[0] > m.pi[1] { (0, 1) } else { (1, 0) };
        assert_eq!(m.haps[major], vec![0, 0, 0, 0]);
        assert_eq!(m.haps[minor], vec![1, 1, 1, 1]);
        assert!((m.pi[minor] - 0.20).abs() < 0.03, "{}", m.pi[minor]);
    }

    #[test]
    fn a_pure_background_with_scattered_errors_stays_one_haplotype() {
        let d = data(&[
            (&[0, 0, 0], 990.0),
            (&[1, 0, 0], 4.0),
            (&[0, 1, 0], 3.0),
            (&[0, 0, 1], 3.0),
        ]);
        assert_eq!(reconstruct(&d, &cfg(), &[]).haps.len(), 1);
    }

    #[test]
    fn seeded_rare_haplotype_survives_conserved_overlap_without_tip_hijacking() {
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.min_haplotype_fraction = 0.005;

        // 4 haplotypes across 12 sites: 0..4 are the W1-W2 overlap; 4..7 are conserved
        // between h2 (25%) and h4 (3%); 7..12 distinguish h4 from h1/h2/h3.
        let h1 = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]; // 55%
        let h2 = [1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0]; // 25%
        let h3 = [0, 1, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0]; // 17%
        let h4 = [1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1]; //  3%

        let slice = |hap: &[u8; 12], from: usize, to: usize| -> Vec<u8> {
            (0..12)
                .map(|s| {
                    if (from..to).contains(&s) {
                        hap[s]
                    } else {
                        MISSING
                    }
                })
                .collect()
        };

        let mut rows: Vec<(Vec<u8>, f64)> = Vec::new();
        for (hap, n_left, n_tip, n_bridge) in [
            (&h1, 275.0, 275.0, 110.0),
            (&h2, 125.0, 125.0, 50.0),
            (&h3, 85.0, 85.0, 34.0),
            (&h4, 15.0, 15.0, 8.0),
        ] {
            // Left reads covering overlap and conserved stretch (0..8)
            rows.push((slice(hap, 0, 8), n_left));
            // Tip reads starting inside the conserved stretch (4..12): h2 and h4 are
            // identical on 4..7, so h2 tip reads outnumber h4 125 to 15.
            rows.push((slice(hap, 4, 12), n_tip));
            // Bridging reads covering distinguishing overlap sites through site 10 (1..10)
            rows.push((slice(hap, 1, 10), n_bridge));
        }
        let d = Patterns::new(
            12,
            rows.iter().map(|(r, _)| r.clone()).collect(),
            rows.iter().map(|(_, w)| *w).collect(),
        );
        let seeds = vec![
            (slice(&h1, 0, 4), 0.55),
            (slice(&h2, 0, 4), 0.25),
            (slice(&h3, 0, 4), 0.17),
            (slice(&h4, 0, 4), 0.03),
        ];
        let m = reconstruct(&d, &c, &seeds);
        assert_eq!(m.haps.len(), 4, "{:?}", m.haps);
        let found_h4 = m.haps.iter().position(|h| h == &h4);
        assert!(
            found_h4.is_some(),
            "expected exact h4 {:?}, got {:?}",
            h4,
            m.haps
        );
    }

    #[test]
    fn five_haplotypes_over_five_kb_window_with_short_long_reads_recover_three_percent() {
        // Mimics S3x Window 2 -> Window 3 geometry: 120 sites across 4800 bp (40 bp spacing),
        // 1300 bp reads (~32 sites per read), 5 haplotypes (55, 25, 12, 5, 3%), including a
        // 600 bp conserved gap between h2 (25%) and h4 (3%) right past the overlap boundary.
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.min_haplotype_fraction = 0.005;

        let n_sites = 120usize;
        let mut rng = XorShift(42);
        let mut haps = vec![vec![0u8; n_sites]; 5];
        for s in 0..n_sites {
            for hap in &mut haps {
                if rng.next() < 0.35 {
                    hap[s] = 1;
                }
            }
        }
        // Make h4 (index 4, 3%) close to h2 (index 1, 25%), differing every ~8-15 sites,
        // and explicitly sharing a 14-site (560 bp) conserved block right after site 60.
        haps[4] = haps[1].clone();
        for s in (4..60).step_by(9) {
            haps[4][s] ^= 1;
        }
        for s in [75, 84, 93, 102, 111, 117] {
            haps[4][s] ^= 1;
        }
        let freqs: [f64; 5] = [0.55, 0.25, 0.12, 0.05, 0.03];
        let total_reads = 2000usize;
        let read_sites = 33usize; // ~1320 bp at 40 bp/site
        let mut counts_map: HashMap<Vec<u8>, f64> = HashMap::new();
        for h in 0..5 {
            let n_h = (total_reads as f64 * freqs[h]).round() as usize;
            for r in 0..n_h {
                let start = (r * (n_sites - read_sites / 2)) / n_h.max(1);
                let end = (start + read_sites).min(n_sites);
                let start = start.min(n_sites - 10);
                let row: Vec<u8> = (0..n_sites)
                    .map(|s| {
                        if s >= start && s < end {
                            haps[h][s]
                        } else {
                            MISSING
                        }
                    })
                    .collect();
                *counts_map.entry(row).or_insert(0.0) += 1.0;
            }
        }
        let mut rows: Vec<(Vec<u8>, f64)> = counts_map.into_iter().collect();
        rows.sort_by(|a, b| a.0.cmp(&b.0));
        let mut d = Patterns::new(
            n_sites,
            rows.iter().map(|(r, _)| r.clone()).collect(),
            rows.iter().map(|(_, w)| *w).collect(),
        );
        d.pos = (0..n_sites).map(|s| (s * 40) as i64).collect();

        // First verify unseeded recovers all 5 exact haplotypes
        let unseeded = reconstruct(&d, &c, &[]);
        assert_eq!(
            unseeded.haps.len(),
            5,
            "unseeded lost a hap: {}",
            unseeded.haps.len()
        );
        assert!(unseeded.haps.contains(&haps[4]), "unseeded missed exact h4");

        // Now verify seeded with sites 0..60 known preserves exact h4 across sites 60..120
        let seeds: Vec<(Vec<u8>, f64)> = (0..5)
            .map(|h| {
                let sbits: Vec<u8> = (0..n_sites)
                    .map(|s| if s < 60 { haps[h][s] } else { MISSING })
                    .collect();
                (sbits, freqs[h])
            })
            .collect();
        let seeded = reconstruct(&d, &c, &seeds);
        assert_eq!(
            seeded.haps.len(),
            5,
            "seeded lost a hap: {}",
            seeded.haps.len()
        );
        assert!(seeded.haps.contains(&haps[4]), "seeded corrupted h4");
    }

    #[test]
    fn site_weighted_pi_weights_by_informed_sites_only_on_long_reads() {
        let rows = vec![vec![0, 0, 0, 0, 0, 0, 0, 0], vec![1, 1, 1, 1, 2, 2, 2, 2]];
        let d = Patterns::new(8, rows, vec![100.0, 100.0]);
        let model_short = Model {
            robust: false,
            haps: vec![vec![0; 8], vec![1; 8]],
            pi: vec![0.5, 0.5],
            eps: 0.01,
            eps_site: Vec::new(),
            learn_sites: false,
            ids: vec![None, None],
            seed_bits: Vec::new(),
            at_limit: false,
        };
        let short_w = site_weighted_pi(&model_short, &d);
        assert!((short_w[0] - 0.5).abs() < 1e-6);

        let mut model_long = model_short;
        model_long.robust = true;
        let long_w = site_weighted_pi(&model_long, &d);
        assert!((long_w[0] - 2.0 / 3.0).abs() < 1e-3, "{long_w:?}");
        assert!((long_w[1] - 1.0 / 3.0).abs() < 1e-3, "{long_w:?}");
    }

    #[test]
    fn merge_pairs_uses_dominant_haplotype_seed_on_long_reads() {
        // Major haplotype 000000 (99.99%) plus 1 noisy split read 011111 where BIC penalty
        // exceeds the likelihood gain of keeping the split; merge_pairs collapses to 000000.
        let d = data(&[(&[0, 0, 0, 0, 0, 0], 10_000.0), (&[0, 1, 1, 1, 1, 1], 1.0)]);
        let mut model = Model {
            robust: true,
            haps: vec![vec![0, 0, 0, 0, 0, 0], vec![0, 1, 1, 1, 1, 1]],
            pi: vec![0.9999, 0.0001],
            eps: 0.01,
            eps_site: Vec::new(),
            learn_sites: false,
            ids: vec![None, None],
            seed_bits: Vec::new(),
            at_limit: false,
        };
        let mut ll = total_loglik(&model, &d);
        merge_pairs(&mut model, &mut ll, &d);
        assert_eq!(model.haps.len(), 1);
        assert_eq!(model.haps[0], vec![0, 0, 0, 0, 0, 0]);
    }

    #[test]
    fn noisy_chimeric_three_window_chain_keeps_three_percent_haplotype() {
        // Simulates S3x across 3 overlapping windows (250 sites at 40 bp spacing = 10 kb),
        // 1300 bp reads (~32 sites), 1% per-base error + 5% chimeric reads, and 5 haplotypes
        // (55%, 25%, 12%, 5%, 3%) where h4 (3%) is close to h2 (25%).
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.tuning = crate::platform::PlatformTuning::new(
            crate::config::ReadKind::Long,
            crate::preflight::Platform::Nanopore,
            crate::preflight::Chemistry::Unspecified,
        );
        c.reads.min_haplotype_fraction = 0.005;

        let n_sites = 250usize;
        let mut rng = XorShift(2026);
        let mut haps = vec![vec![0u8; n_sites]; 5];
        for s in 0..n_sites {
            for hap in haps.iter_mut().take(4) {
                if rng.next() < 0.35 {
                    hap[s] = 1;
                }
            }
        }
        // h4 (3%) copies h2 (25%) and differs at ~1 site every 350 bp (plus a 580 bp gap in W2-W3)
        haps[4] = haps[1].clone();
        for s in (3..140).step_by(9) {
            haps[4][s] ^= 1;
        }
        for s in [154, 163, 172, 181, 190, 200, 210, 220, 230, 240] {
            haps[4][s] ^= 1;
        }
        let freqs: [f64; 5] = [0.55, 0.25, 0.12, 0.05, 0.03];
        let read_sites = 33usize;
        let mut raw_reads: Vec<(usize, usize, Vec<u8>)> = Vec::new();
        for h in 0..5 {
            let n_h = (3500.0 * freqs[h]).round() as usize;
            for r in 0..n_h {
                let start = (r * (n_sites - read_sites)) / n_h.max(1);
                let end = (start + read_sites).min(n_sites);
                let mut seq: Vec<u8> = (start..end)
                    .map(|s| {
                        let b = haps[h][s];
                        if rng.next() < 0.01 {
                            b ^ 1
                        } else {
                            b
                        }
                    })
                    .collect();
                // 5% chimeras spliced from another haplotype
                if rng.next() < 0.05 {
                    let other_h = (h + 1) % 4;
                    let split = seq.len() / 2;
                    for (off, slot) in seq[split..].iter_mut().enumerate() {
                        let b = haps[other_h][start + split + off];
                        *slot = if rng.next() < 0.01 { b ^ 1 } else { b };
                    }
                }
                raw_reads.push((start, end, seq));
            }
        }

        // Fit 3 overlapping windows of width 125 sites (5000 bp) with stride 63 (2500 bp):
        // W1: 0..125, W2: 63..188, W3: 125..250
        let windows = [
            (0usize, 125usize),
            (63usize, 188usize),
            (125usize, 250usize),
        ];
        let mut chain_sites: Vec<usize> = Vec::new();
        let mut chain_haps: Vec<(Vec<u8>, f64)> = Vec::new();
        for &(w_lo, w_hi) in &windows {
            let w = w_hi - w_lo;
            let mut counts_map: HashMap<Vec<u8>, f64> = HashMap::new();
            for (r_start, r_end, r_seq) in &raw_reads {
                let ov_lo = (*r_start).max(w_lo);
                let ov_hi = (*r_end).min(w_hi);
                if ov_lo >= ov_hi {
                    continue;
                }
                let mut row = vec![MISSING; w];
                for s in ov_lo..ov_hi {
                    row[s - w_lo] = r_seq[s - *r_start];
                }
                *counts_map.entry(row).or_insert(0.0) += 1.0;
            }
            let mut rows: Vec<(Vec<u8>, f64)> = counts_map.into_iter().collect();
            rows.sort_by(|a, b| a.0.cmp(&b.0));
            let mut d = Patterns::new(
                w,
                rows.iter().map(|(r, _)| r.clone()).collect(),
                rows.iter().map(|(_, cnt)| *cnt).collect(),
            );
            d.pos = (w_lo..w_hi).map(|s| (s * 40) as i64).collect();
            let seeds: Vec<(Vec<u8>, f64)> = if chain_sites.is_empty() {
                Vec::new()
            } else {
                // Mirror the `carried` logic from `run`
                let overlap: Vec<usize> = (w_lo..w_hi)
                    .filter_map(|s| chain_sites.binary_search(&s).ok())
                    .collect();
                let mut order: Vec<usize> = (0..chain_haps.len()).collect();
                order.sort_by(|&a, &b| chain_haps[b].1.partial_cmp(&chain_haps[a].1).unwrap());
                let mut kept: Vec<usize> = Vec::new();
                for a in order {
                    let apart = if chain_haps[a].1 >= 0.05 {
                        2
                    } else {
                        (overlap.len() / 2).clamp(2, 5)
                    };
                    let distinct = kept.iter().all(|&k| {
                        overlap
                            .iter()
                            .filter(|&&ci| chain_haps[a].0[ci] != chain_haps[k].0[ci])
                            .count()
                            >= apart
                    });
                    assert!(
                        distinct,
                        "lost haplotype {a} at overlap of window {w_lo}..{w_hi}"
                    );
                    kept.push(a);
                }
                kept.sort_unstable();
                kept.into_iter()
                    .map(|a| {
                        let bits: Vec<u8> = (w_lo..w_hi)
                            .map(|s| {
                                chain_sites
                                    .binary_search(&s)
                                    .map_or(MISSING, |ci| chain_haps[a].0[ci])
                            })
                            .collect();
                        (bits, chain_haps[a].1)
                    })
                    .collect()
            };
            let m = reconstruct(&d, &c, &seeds);
            assert_eq!(
                m.haps.len(),
                5,
                "window {w_lo}..{w_hi} got {} haps",
                m.haps.len()
            );
            if chain_sites.is_empty() {
                chain_sites = (w_lo..w_hi).collect();
                chain_haps = m.haps.into_iter().zip(m.pi).collect();
            } else {
                let last = *chain_sites.last().unwrap();
                let fresh: Vec<usize> = (w_lo..w_hi).filter(|&s| s > last).collect();
                for (a, ch) in chain_haps.iter_mut().enumerate() {
                    let h = m.ids.iter().position(|&id| id == Some(a)).unwrap();
                    for &s in &fresh {
                        ch.0.push(m.haps[h][s - w_lo]);
                    }
                    ch.1 = 0.5 * (ch.1 + m.pi[h]);
                }
                chain_sites.extend(fresh);
            }
        }
        assert_eq!(chain_sites.len(), n_sites);
        assert!(
            chain_haps
                .iter()
                .any(|(bits, _)| hamming(bits, &haps[4]) <= 2),
            "chained haplotypes missed h4"
        );
    }

    #[test]
    fn split_mosaic_reads_keep_their_label_and_build_each_genome_over_its_own_stretch() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_split_reads_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(300).collect();
        let alt = |b: u8| if b == b'A' { b'G' } else { b'A' };
        let at = [60usize, 120, 180, 240];
        let sites: Vec<Site> = at
            .iter()
            .map(|&p| Site {
                contig: "ctg".into(),
                pos0: p as i64,
                reference: vec![ref_seq[p]],
                alt: vec![alt(ref_seq[p])],
                kind: haplotype::Kind::Snv,
                event: (0, Vec::new()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            })
            .collect();
        // Genome H1 (reference) has 3 reads of its own, too few to call a base (depth 5); H2
        // (alternate at all four sites) has 30; the mosaic H3 (H1 up to 120, H2 from 180) has 30.
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 300);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut w = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            for (name, n, alt_at) in [("a", 3, &at[..0]), ("b", 30, &at[..]), ("m", 30, &at[2..])] {
                let mut seq = ref_seq.clone();
                for &p in alt_at {
                    seq[p] = alt(ref_seq[p]);
                }
                for i in 0..n {
                    let mut rec = Record::new();
                    let cigar = CigarString(vec![Cigar::Match(300)]);
                    rec.set(format!("{name}_{i:02}").as_bytes(), Some(&cigar), &seq, &[30u8; 300]);
                    rec.set_tid(0);
                    rec.set_pos(0);
                    rec.set_mapq(60);
                    w.write(&rec).unwrap();
                }
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
        let before = Block {
            contig: "ctg".into(),
            sites: (0..4).collect(),
            rows: vec![
                (vec![0, 0, 0, 0], 0.40, 0.40, 0.40),
                (vec![1, 1, 1, 1], 0.35, 0.35, 0.35),
                (vec![0, 0, 1, 1], 0.25, 0.25, 0.25),
            ],
            total: 100.0,
            told: Vec::new(),
            ids: Vec::new(),
            absorbed: Vec::new(),
        };
        let mut after = before.clone();
        let (joins, _, routes) = split_block(&mut after, &sites);
        assert_eq!((joins, after.rows.len()), (1, 2));
        let mut c = cfg();
        c.chimeras = ChimeraMode::Split;
        let (assign, fasta) = (dir.join("assign.tsv"), dir.join("cons.fa"));
        let mut reference = HashMap::new();
        reference.insert("ctg".to_owned(), ref_seq.clone());
        let mut bam = bam::IndexedReader::from_path(&bam_path).unwrap();
        let mut summary = ReconstructSummary::default();
        assign_reads_and_consensus(
            &mut bam,
            &[],
            &reference,
            &crate::reference::Intervals::default(),
            &sites,
            &[],
            std::slice::from_ref(&before),
            &[WrittenSet {
                blocks: std::slice::from_ref(&after),
                routes: std::slice::from_ref(&routes),
                fasta: Some(&fasta),
                split: true,
            }],
            &c,
            Some(&assign),
            &mut summary,
        )
        .unwrap();
        // Mosaic reads stay on the mosaic, under its own name, labelled with its pieces.
        let rows = std::fs::read_to_string(&assign).unwrap();
        assert!(rows.lines().any(|l| l.starts_with("m_00\tctg\t1\tH3\tb1/H3\t") && l.contains("\tH1/H2:121-181\t.\t")));
        assert!(rows.lines().any(|l| l.starts_with("a_00\tctg\t1\tH1\t") && l.contains("\t.\t.\t")));
        // Each genome is built from its own reads and the mosaic reads' stretch it gave: H1 is called
        // up to the last site before the switch and stops past it (its 3 reads alone); H2 throughout.
        let text = std::fs::read_to_string(&fasta).unwrap();
        let records: Vec<(&str, String)> = text
            .split('>')
            .skip(1)
            .map(|r| {
                let (h, s) = r.split_once('\n').unwrap();
                (h, s.replace('\n', ""))
            })
            .collect();
        assert_eq!(records.len(), 2);
        assert!(records[0].0.starts_with("b1_H1 ") && records[0].0.contains("assigned_reads=3 mosaic_reads=30 "));
        assert!(records[1].0.starts_with("b1_H2 ") && records[1].0.contains("assigned_reads=30 mosaic_reads=30 "));
        let base = |(h, s): &(&str, String), pos0: usize| {
            let first: usize = h.split("span=").nth(1).unwrap().split("..").next().unwrap().parse().unwrap();
            s.as_bytes()[pos0 + 1 - first]
        };
        assert_eq!(base(&records[0], 100), ref_seq[100]);
        let last: usize = records[0].0.split("span=").nth(1).unwrap().split_whitespace().next().unwrap()
            .split("..").nth(1).unwrap().parse().unwrap();
        assert!(last <= 150);
        assert_eq!(base(&records[1], 150), ref_seq[150]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn run_masks_deleted_neighborhood_and_writes_read_assignments() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };

        let dir = std::env::temp_dir().join(format!("minorcall_rec_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig = "ctg";
        // 300 bp reference
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(300).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">{contig}\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        // 4 SNV sites in VCF (1-based pos 31, 81, 151, 241):
        // - Site at pos0=30 (1-based 31) sits 5 bp from a 50% 1-bp deletion at pos0=35 -> MUST be masked.
        // - Sites at pos0=80, 150, 240 (1-based 81, 151, 241):
        //   * H1 (~70%): REF (0, 0, 0)
        //   * H2 (~30%): ALT at 80 and 240, REF at 150 -> (1, 0, 1)
        let alt_base = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };
        let vcf_path = dir.join("calls.vcf");
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=300>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for &p0 in &[30usize, 80, 150, 240] {
            let r = ref_seq[p0] as char;
            let a = alt_base(ref_seq[p0]) as char;
            vcf.push_str(&format!("{contig}\t{}\t.\t{r}\t{a}\t.\tPASS\t.\n", p0 + 1));
        }
        std::fs::write(&vcf_path, vcf).unwrap();

        // Build coordinate-sorted BAM + BAI
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", contig).push_tag(b"LN", 300);
        header.push_record(&sq);

        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let make_rec = |name: &str, pos0: i64, seq: &[u8], cigar: CigarString| {
                let mut rec = Record::new();
                rec.set(name.as_bytes(), Some(&cigar), seq, &vec![30u8; seq.len()]);
                rec.set_tid(0);
                rec.set_pos(pos0);
                rec.set_mapq(60);
                rec
            };

            // 70 H1 reads spanning 0..300 (with 15 of them carrying a 1D at pos0=35? Wait: put 50% deletion at 35 across H1+H2)
            for idx in 0..70usize {
                let mut seq = ref_seq.clone();
                if idx < 35 {
                    // Delete base at pos0=35 -> 35M1D264M
                    seq.remove(35);
                    let cigar =
                        CigarString(vec![Cigar::Match(35), Cigar::Del(1), Cigar::Match(264)]);
                    writer
                        .write(&make_rec(&format!("h1_{idx:02}"), 0, &seq, cigar))
                        .unwrap();
                } else {
                    let cigar = CigarString(vec![Cigar::Match(300)]);
                    writer
                        .write(&make_rec(&format!("h1_{idx:02}"), 0, &seq, cigar))
                        .unwrap();
                }
            }
            // 30 H2 reads spanning 0..300 (ALT at 80 and 240; REF at 150)
            for idx in 0..30usize {
                let mut seq = ref_seq.clone();
                seq[80] = alt_base(ref_seq[80]);
                seq[240] = alt_base(ref_seq[240]);
                if idx < 15 {
                    seq.remove(35);
                    let cigar =
                        CigarString(vec![Cigar::Match(35), Cigar::Del(1), Cigar::Match(264)]);
                    writer
                        .write(&make_rec(&format!("h2_{idx:02}"), 0, &seq, cigar))
                        .unwrap();
                } else {
                    let cigar = CigarString(vec![Cigar::Match(300)]);
                    writer
                        .write(&make_rec(&format!("h2_{idx:02}"), 0, &seq, cigar))
                        .unwrap();
                }
            }
            // 2 ambiguous reads covering only pos 120..200 (only shared site 150 where H1 == H2 == REF)
            for idx in 0..2usize {
                let seq = ref_seq[120..200].to_vec();
                let cigar = CigarString(vec![Cigar::Match(80)]);
                writer
                    .write(&make_rec(&format!("ambig_{idx}"), 120, &seq, cigar))
                    .unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("haplotypes.tsv");
        let assign_tsv = dir.join("assignments.tsv");
        let fasta_path = dir.join("haplotypes.fa");
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.max_span = 2000;
        c.reads.min_haplotype_fraction = 0.005;
        c.read_assignments = Some(assign_tsv.clone());
        c.fasta = Some(fasta_path.clone());
        c.fasta_mode = FastaMode::Sites;

        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(
            summary.masked, 1,
            "expected pos 31 near deletion at 36 to be masked"
        );
        assert_eq!(summary.sites, 3);
        assert_eq!(summary.tables[0].haplotypes, 2);
        assert_eq!(
            summary.assigned_reads, 100,
            "all 70 H1 + 30 H2 full reads assigned"
        );
        assert_eq!(
            summary.unassigned_reads, 2,
            "ambiguous reads must stay unassigned"
        );

        let table = std::fs::read_to_string(&out_tsv).unwrap();
        let rows: Vec<&str> = table.lines().skip(1).collect();
        assert_eq!(rows.len(), 2);
        assert!(rows[0].contains("\tH1\t000\t"));
        assert!(rows[1].contains("\tH2\t101\t"));

        let assign = std::fs::read_to_string(&assign_tsv).unwrap();
        let a_lines: Vec<&str> = assign.lines().collect();
        assert_eq!(
            a_lines[0],
            "read\tcontig\tblock\thaplotype\tassignment\tposterior\tmargin\tinformative_sites\tmismatches\tprimary\tmosaic\tread_group\tpos\tmolecule"
        );
        assert_eq!(a_lines.len(), 103);
        assert!(a_lines
            .iter()
            .any(|l| l.starts_with("h1_00\tctg\t1\tH1\tb1/H1\t")));
        assert!(a_lines
            .iter()
            .any(|l| l.starts_with("h2_00\tctg\t1\tH2\tb1/H2\t")));
        assert!(a_lines
            .iter()
            .any(|l| l.starts_with("ambig_0\tctg\t1\tunassigned\tunassigned\t")));

        let fasta = std::fs::read_to_string(&fasta_path).unwrap();
        let mut records: Vec<(String, String)> = Vec::new();
        for line in fasta.lines() {
            if let Some(hdr) = line.strip_prefix('>') {
                records.push((hdr.to_owned(), String::new()));
            } else if let Some(last) = records.last_mut() {
                last.1.push_str(line);
            }
        }
        assert_eq!(records.len(), 2);
        assert!(records[0].0.starts_with("b1_H1 contig=ctg span=81..241 "));
        assert!(records[1].0.starts_with("b1_H2 contig=ctg span=81..241 "));
        let expected_h1 = std::str::from_utf8(&ref_seq[80..241]).unwrap();
        let mut expected_h2_bytes = ref_seq[80..241].to_vec();
        expected_h2_bytes[0] = alt_base(ref_seq[80]);
        expected_h2_bytes[240 - 80] = alt_base(ref_seq[240]);
        let expected_h2 = std::str::from_utf8(&expected_h2_bytes).unwrap();
        assert_eq!(records[0].1, expected_h1);
        assert_eq!(records[1].1, expected_h2);

        // Now run with `--fasta-mode consensus` and no `--read-assignments`: sequences extend
        // to the full 1..300 read span, and the 50% deletion at pos0=35 becomes `N`.
        let cons_fasta = dir.join("consensus.fa");
        c.read_assignments = None;
        c.fasta = Some(cons_fasta.clone());
        c.fasta_mode = FastaMode::default();
        let cons_summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(cons_summary.assigned_reads, 100);
        assert_eq!(cons_summary.unassigned_reads, 2);
        let cons_txt = std::fs::read_to_string(&cons_fasta).unwrap();
        let mut cons_records: Vec<(String, String)> = Vec::new();
        for line in cons_txt.lines() {
            if let Some(hdr) = line.strip_prefix('>') {
                cons_records.push((hdr.to_owned(), String::new()));
            } else if let Some(last) = cons_records.last_mut() {
                last.1.push_str(line);
            }
        }
        assert_eq!(cons_records.len(), 2);
        assert!(cons_records[0]
            .0
            .contains("span=1..300 sites_span=81..241 "));
        assert!(cons_records[0].0.contains("assigned_reads=70 "));
        assert!(cons_records[0]
            .0
            .contains("n_ambig=1 uncalled_diffs=0 conflicts=0"));
        assert!(cons_records[1]
            .0
            .contains("span=1..300 sites_span=81..241 "));
        assert!(cons_records[1].0.contains("assigned_reads=30 "));
        assert!(cons_records[1]
            .0
            .contains("n_ambig=1 uncalled_diffs=0 conflicts=0"));
        let mut exp_cons_h1 = ref_seq.clone();
        exp_cons_h1[35] = b'N';
        let mut exp_cons_h2 = ref_seq.clone();
        exp_cons_h2[35] = b'N';
        exp_cons_h2[80] = alt_base(ref_seq[80]);
        exp_cons_h2[240] = alt_base(ref_seq[240]);
        assert_eq!(cons_records[0].1.as_bytes(), exp_cons_h1.as_slice());
        assert_eq!(cons_records[1].1.as_bytes(), exp_cons_h2.as_slice());

        // The nearby SNV is masked beside an unkept deletion (full ±MASK_WINDOW), and so is a
        // 1-2 bp deletion beside the heavily deleted base; a kept deletion of 3 bp or more
        // survives unless another competing indel is near it, and only masks neighbours within
        // ±MASK_CALLED_WINDOW.
        let snv = Site {
            contig: contig.into(),
            pos0: 30,
            reference: vec![ref_seq[30]],
            alt: vec![alt_base(ref_seq[30])],
            kind: haplotype::Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let snv_near = Site {
            pos0: 33,
            reference: vec![ref_seq[33]],
            alt: vec![alt_base(ref_seq[33])],
            ..snv.clone()
        };
        let del = |len: usize| Site {
            contig: contig.into(),
            pos0: 34,
            reference: ref_seq[34..35 + len].to_vec(),
            alt: vec![ref_seq[34]],
            kind: haplotype::Kind::Del,
            event: (35, ref_seq[35..35 + len].to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let ins = Site {
            contig: contig.into(),
            pos0: 42,
            reference: vec![ref_seq[42]],
            alt: vec![ref_seq[42], b'T'],
            kind: haplotype::Kind::Ins,
            event: (43, b"T".to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let mask = |mut sites: Vec<Site>| {
            let mut mask_bam = bam::IndexedReader::from_path(&bam_path).unwrap();
            let empty_primers = crate::reference::Intervals::default();
            mask_deleted_sites(&mut mask_bam, &mut sites, &empty_primers, &c.reads).unwrap();
            sites
                .iter()
                .map(|s| (s.kind, s.reference.len()))
                .collect::<Vec<_>>()
        };
        assert!(mask(vec![snv.clone(), del(1)]).is_empty());
        assert_eq!(
            mask(vec![snv.clone(), snv_near.clone(), del(3)]),
            vec![(haplotype::Kind::Snv, 1), (haplotype::Kind::Del, 4)]
        );
        assert!(mask(vec![snv.clone(), del(3), ins.clone()]).is_empty());

        // One fitted haplotype must not claim molecules with the opposite states.
        let single_sites: Vec<Site> = [80usize, 240]
            .into_iter()
            .map(|p0| Site {
                contig: contig.into(),
                pos0: p0 as i64,
                reference: vec![ref_seq[p0]],
                alt: vec![alt_base(ref_seq[p0])],
                kind: haplotype::Kind::Snv,
                event: (0, Vec::new()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            })
            .collect();
        let single_block = Block {
            ids: Vec::new(),
            absorbed: Vec::new(),
            told: Vec::new(),
            contig: contig.into(),
            sites: vec![0, 1],
            rows: vec![(vec![0, 0], 1.0, 1.0, 1.0)],
            total: 100.0,
        };
        let mut single_ref = HashMap::new();
        single_ref.insert(contig.to_owned(), ref_seq.clone());
        let single_assign = dir.join("single_assign.tsv");
        let mut single_bam = bam::IndexedReader::from_path(&bam_path).unwrap();
        let mut single_summary = ReconstructSummary::default();
        assign_reads_and_consensus(
            &mut single_bam,
            &[],
            &single_ref,
            &crate::reference::Intervals::default(),
            &single_sites,
            &[],
            std::slice::from_ref(&single_block),
            &[WrittenSet {
                blocks: std::slice::from_ref(&single_block),
                routes: &[ReadRoutes::whole(1)],
                fasta: None,
                split: false,
            }],
            &c,
            Some(&single_assign),
            &mut single_summary,
        )
        .unwrap();
        assert_eq!(single_summary.assigned_reads, 70);
        assert_eq!(single_summary.unassigned_reads, 30);
        let single_rows = std::fs::read_to_string(&single_assign).unwrap();
        assert!(single_rows.contains("h1_00\tctg\t1\tH1\tb1/H1\t0.997"));
        assert!(single_rows.contains("h2_00\tctg\t1\tunassigned\tunassigned\t"));

        // A read has a row in every block it informs; its primary row is the assigned one with
        // the most informative sites, and every block's consensus uses the reads assigned in it.
        // Block 2 cannot tell its two H1-like haplotypes apart, so H1 reads are primary in block 1.
        let blocks = vec![
            Block {
                ids: Vec::new(),
                absorbed: Vec::new(),
                told: Vec::new(),
                contig: contig.into(),
                sites: vec![0],
                rows: vec![(vec![0], 0.7, 0.7, 0.7), (vec![1], 0.3, 0.3, 0.3)],
                total: 100.0,
            },
            Block {
                ids: Vec::new(),
                absorbed: Vec::new(),
                told: Vec::new(),
                contig: contig.into(),
                sites: vec![0, 1],
                rows: vec![
                    (vec![0, 0], 0.35, 0.35, 0.35),
                    (vec![0, 0], 0.35, 0.35, 0.35),
                    (vec![1, 1], 0.3, 0.3, 0.3),
                ],
                total: 100.0,
            },
        ];
        let multi_assign = dir.join("multi_assign.tsv");
        let multi_fasta = dir.join("multi.fa");
        let mut multi_bam = bam::IndexedReader::from_path(&bam_path).unwrap();
        let mut multi_summary = ReconstructSummary::default();
        assign_reads_and_consensus(
            &mut multi_bam,
            &[],
            &single_ref,
            &crate::reference::Intervals::default(),
            &single_sites,
            &[],
            &blocks,
            &[WrittenSet {
                blocks: &blocks,
                routes: &[ReadRoutes::whole(2), ReadRoutes::whole(3)],
                fasta: Some(&multi_fasta),
                split: false,
            }],
            &c,
            Some(&multi_assign),
            &mut multi_summary,
        )
        .unwrap();
        assert_eq!(multi_summary.assigned_reads, 100);
        assert_eq!(multi_summary.unassigned_reads, 0);
        let multi_rows = std::fs::read_to_string(&multi_assign).unwrap();
        let fields: Vec<Vec<&str>> = multi_rows
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(fields.len(), 200);
        let primary: Vec<&Vec<&str>> = fields.iter().filter(|f| f[9] == "1").collect();
        assert_eq!(primary.len(), 100);
        assert!(primary
            .iter()
            .all(|f| (f[0].starts_with("h1_") && f[4] == "b1/H1")
                || (f[0].starts_with("h2_") && f[4] == "b2/H3")));
        assert!(fields
            .iter()
            .any(|f| f[0] == "h1_00" && f[2] == "2" && f[4] == "unassigned" && f[9] == "0"));
        let multi_fasta_records = read_fasta_records(&multi_fasta);
        assert_eq!(multi_fasta_records.len(), 3);
        assert!(
            multi_fasta_records[0].0.starts_with("b1_H1 ")
                && multi_fasta_records[0].0.contains("assigned_reads=70 ")
                && !multi_fasta_records[0].1.is_empty()
        );
        assert!(
            multi_fasta_records[1].0.starts_with("b1_H2 ")
                && multi_fasta_records[1].0.contains("assigned_reads=30 ")
                && !multi_fasta_records[1].1.is_empty()
        );
        assert!(
            multi_fasta_records[2].0.starts_with("b2_H3 ")
                && multi_fasta_records[2].0.contains("assigned_reads=30 ")
                && !multi_fasta_records[2].1.is_empty()
        );
        assert!(
            !multi_fasta_records
                .iter()
                .any(|(h, _)| h.starts_with("b2_H1 ") || h.starts_with("b2_H2 ")),
            "uncovered empty haplotypes b2_H1/b2_H2 must be omitted from FASTA"
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn triallelic_snv_columns_stay_mutually_exclusive() {
        let mut d = data(&[
            (&[0, 0, 0, 0], 550.0),
            (&[1, 0, 1, 0], 220.0),
            (&[1, 0, MISSING, MISSING], 30.0),
            (&[0, 1, 0, 1], 170.0),
            (&[0, 1, MISSING, MISSING], 30.0),
        ]);
        d.sibling_groups = vec![vec![0, 1]];

        for long_reads in [false, true] {
            let mut c = cfg();
            c.reads.long_reads = long_reads;
            let m = reconstruct(&d, &c, &[]);
            assert_eq!(m.haps.len(), 3, "long_reads={long_reads}: {:?}", m.haps);
            for hap in &m.haps {
                assert!(
                    !(hap[0] == 1 && hap[1] == 1),
                    "sibling columns both set to 1 in {hap:?}"
                );
            }
            assert!(m.haps.contains(&vec![0, 0, 0, 0]));
            assert!(m.haps.contains(&vec![1, 0, 1, 0]));
            assert!(m.haps.contains(&vec![0, 1, 0, 1]));
        }

        // Short-read merge_pairs (`robust = false`) must not OR conflicting sibling ALTs into [1, 1].
        let mut md = data(&[(&[1, 0, 0], 1000.0), (&[0, 1, 0], 1.0)]);
        md.sibling_groups = vec![vec![0, 1]];
        let mut model = Model {
            robust: false,
            haps: vec![vec![1, 0, 0], vec![0, 1, 0]],
            pi: vec![0.99, 0.01],
            eps: 0.01,
            eps_site: Vec::new(),
            learn_sites: false,
            ids: vec![None, None],
            seed_bits: Vec::new(),
            at_limit: false,
        };
        let mut ll = total_loglik(&model, &md);
        merge_pairs(&mut model, &mut ll, &md);
        assert_eq!(model.haps.len(), 1);
        assert_eq!(model.haps[0], vec![1, 0, 0]);

        // complete() fallback must not activate a second sibling when the first is already known.
        let completed = complete(&[1, MISSING, 0], &md, &[], &[0, 1, 0]);
        assert_eq!(completed, vec![1, 0, 0]);
    }

    #[test]
    fn consensus_fasta_calls_supported_diffs_and_masks_uncertainty() {
        // 30 bp reference of 'A', with called SNV at pos0=10 (A>C) and pos0=20 (A>G).
        let ref_seq = vec![b'A'; 30];
        let mut pileup = HapPileup::default();
        pileup.cover(0, 30);
        // Reads extend contiguously from pos0=5..25 (depth 10), with pos0=0..5 at depth 4 (<5).
        for p in 0..5 {
            pileup.counts[p] = PosCounts {
                bases: [4, 0, 0, 0],
                del: 0,
                depth: 4,
            };
        }
        for p in 5..25 {
            pileup.counts[p] = PosCounts {
                bases: [10, 0, 0, 0],
                del: 0,
                depth: 10,
            };
        }
        // Called SNV at pos0=10 is C (bit=1), reads agree 9/10.
        pileup.counts[10] = PosCounts {
            bases: [1, 9, 0, 0],
            del: 0,
            depth: 10,
        };
        // Called SNV at pos0=20 is A (bit=0), but reads show G 9/10 -> conflict=1, the reads' G is written.
        pileup.counts[20] = PosCounts {
            bases: [1, 0, 9, 0],
            del: 0,
            depth: 10,
        };
        // Uncalled SNV at pos0=6: T in 9/10 -> applied, uncalled_diffs += 1.
        pileup.counts[6] = PosCounts {
            bases: [1, 0, 0, 9],
            del: 0,
            depth: 10,
        };
        // Ambiguous split at pos0=15: 5 A / 5 G (<0.80) -> 'N', n_ambig += 1.
        pileup.counts[15] = PosCounts {
            bases: [5, 0, 5, 0],
            del: 0,
            depth: 10,
        };
        // Uncalled 1 bp deletion at pos0=18: 9/10 del -> omitted, uncalled_diffs += 1.
        pileup.counts[18] = PosCounts {
            bases: [1, 0, 0, 0],
            del: 9,
            depth: 10,
        };
        for _ in 0..9 {
            pileup.add_deletion(18, 19);
        }
        // Uncalled 2 bp insertion "TT" at pos0=22: 9/10 -> inserted, uncalled_diffs += 1.
        pileup.insertions.insert(22, vec![(b"TT".to_vec(), 9)]);

        let block_sites = vec![
            Site {
                contig: "c".into(),
                pos0: 10,
                reference: vec![b'A'],
                alt: vec![b'C'],
                kind: haplotype::Kind::Snv,
                event: (0, Vec::new()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            },
            Site {
                contig: "c".into(),
                pos0: 20,
                reference: vec![b'A'],
                alt: vec![b'G'],
                kind: haplotype::Kind::Snv,
                event: (0, Vec::new()),
                siblings: Vec::new(),
                ieq: None,
                od_frac: None,
                hrun: None,
                af: None,
            },
        ];
        let cons = build_consensus_sequence(&ref_seq, &block_sites, &[1, 0], &pileup, 5, 0.80, &[]);
        assert_eq!(cons.ext_start, 5);
        assert_eq!(cons.ext_end, 25);
        assert_eq!(cons.median_depth, 10);
        assert_eq!(cons.n_ambig, 1);
        assert_eq!(cons.uncalled_diffs, 4);
        assert_eq!(cons.conflicts, 1);
        // Expected bases over 5..25 (20 ref positions, -1 del at 18, +2 ins at 22 = 21 bases):
        // 5:A, 6:T, 7..9:AAA, 10:C, 11..14:AAAA, 15:N, 16..17:AA, (18 deleted), 19:A, 20:G, 21:A, (ins TT), 22..24:AAA
        assert_eq!(
            std::str::from_utf8(&cons.seq).unwrap(),
            "ATAAACAAAANAAAGATTAAA"
        );
    }

    #[test]
    fn consensus_does_not_concatenate_competing_insertions() {
        let reference = b"ACGTACGT";
        let mut pileup = HapPileup::default();
        pileup.cover(0, reference.len());
        for (p, &base) in reference.iter().enumerate() {
            pileup.counts[p].bases[base_slot(base).unwrap()] = 10;
            pileup.counts[p].depth = 10;
        }
        // The model holds +T, but assigned reads support +TT at the same position.
        pileup.insertions.insert(2, vec![(b"TT".to_vec(), 10)]);
        let sites = [Site {
            contig: "c".into(),
            pos0: 1,
            reference: b"C".to_vec(),
            alt: b"CT".to_vec(),
            kind: haplotype::Kind::Ins,
            event: (2, b"T".to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let active = build_consensus_sequence(reference, &sites, &[1], &pileup, 5, 0.8, &[]);
        assert_eq!(active.seq, b"ACTGTACGT");
        assert_eq!(active.conflicts, 1);
        assert_eq!(active.uncalled_diffs, 0);
        // A reference model at +T still permits a distinct, uncalled +TT allele.
        let inactive = build_consensus_sequence(reference, &sites, &[0], &pileup, 5, 0.8, &[]);
        assert_eq!(inactive.seq, b"ACTTGTACGT");
        assert_eq!(inactive.conflicts, 0);
        assert_eq!(inactive.uncalled_diffs, 1);
    }

    #[test]
    fn shifted_called_deletion_is_applied_once() {
        let ref_seq = b"CAAAAAG";
        let mut pileup = HapPileup::default();
        pileup.cover(0, ref_seq.len());
        for (p, c) in pileup.counts.iter_mut().enumerate() {
            c.depth = 10;
            c.bases = match ref_seq[p] {
                b'C' => [0, 10, 0, 0],
                b'G' => [0, 0, 10, 0],
                _ => [10, 0, 0, 0],
            };
        }
        pileup.counts[3].bases = [0; 4];
        pileup.counts[3].del = 10;
        for _ in 0..10 {
            pileup.add_deletion(3, 4);
        }
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 0,
            reference: b"CA".to_vec(),
            alt: b"C".to_vec(),
            kind: haplotype::Kind::Del,
            event: (1, b"A".to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cons = build_consensus_sequence(ref_seq, &sites, &[1], &pileup, 5, 0.8, &[]);
        assert_eq!(cons.seq, b"CAAAAG");
        assert_eq!(cons.uncalled_diffs, 0);
        assert_eq!(cons.conflicts, 0);
    }

    #[test]
    fn consensus_confirms_reference_under_moderate_deletion_noise() {
        let ref_seq = b"ACGTACGT";
        let mut pileup = HapPileup::default();
        pileup.cover(0, ref_seq.len());
        for (p, c) in pileup.counts.iter_mut().enumerate() {
            c.depth = 20;
            c.bases = match ref_seq[p] {
                b'A' => [20, 0, 0, 0],
                b'C' => [0, 20, 0, 0],
                b'G' => [0, 0, 20, 0],
                _ => [0, 0, 0, 20],
            };
        }
        // Pos 2 ('G'): 25% deletions, 75% reference G -> clear G over non-deleted reads.
        pileup.counts[2] = PosCounts {
            bases: [0, 0, 15, 0],
            del: 5,
            depth: 20,
        };
        // Pos 5 ('C'): 55% deletions (<80% del_supported), 45% C -> still masked to N.
        pileup.counts[5] = PosCounts {
            bases: [0, 9, 0, 0],
            del: 11,
            depth: 20,
        };
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 0,
            reference: b"A".to_vec(),
            alt: b"T".to_vec(),
            kind: haplotype::Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cons = build_consensus_sequence(ref_seq, &sites, &[0], &pileup, 5, 0.8, &[]);
        assert_eq!(cons.seq, b"ACGTANGT");
        assert_eq!(cons.n_ambig, 1);
        assert_eq!(cons.uncalled_diffs, 0);
    }

    #[test]
    fn invalid_error_rate_fails_before_opening_inputs() {
        for rate in [0.0, 1.0, -0.1, f64::NAN, f64::INFINITY] {
            let mut c = cfg();
            c.error_rate = rate;
            let missing = Path::new("does-not-exist");
            let err = run(missing, missing, missing, missing, &c).unwrap_err();
            assert!(err.to_string().contains("--error-rate"));
        }
    }

    #[test]
    fn primary_row_prefers_assigned_then_information_then_margin() {
        let row = |block_idx, hap, margin, informative| ReadAssignment {
            read: 0,
            block_idx,
            hap,
            posterior: 0.9,
            margin,
            informative,
            mismatches: 0,
        };
        assert!(prefer_primary(
            &row(1, Some(0), 0.5, 2),
            &row(0, None, 0.9, 9)
        ));
        assert!(!prefer_primary(
            &row(1, None, 0.9, 9),
            &row(0, Some(0), 0.5, 2)
        ));
        assert!(prefer_primary(
            &row(1, Some(0), 0.5, 3),
            &row(0, Some(1), 0.9, 2)
        ));
        assert!(prefer_primary(
            &row(1, Some(0), 0.9, 2),
            &row(0, Some(1), 0.5, 2)
        ));
        assert!(!prefer_primary(
            &row(1, Some(0), 0.5, 2),
            &row(0, Some(1), 0.5, 2)
        ));
        assert!(prefer_primary(&row(1, None, 0.5, 3), &row(0, None, 0.9, 2)));

        // Haplotypes of two blocks contradict when they differ at over 20% of shared alleles.
        let block = |sites: Vec<usize>, pattern: Vec<u8>| Block {
            ids: Vec::new(),
            absorbed: Vec::new(),
            told: Vec::new(),
            contig: "c".into(),
            sites,
            rows: vec![(pattern, 1.0, 1.0, 1.0)],
            total: 10.0,
        };
        let wide = block((0..10).collect(), vec![0; 10]);
        let mut near = vec![0u8; 11];
        near[3] = 1;
        near[7] = 1;
        near[10] = 1; // site 20, not shared
        let mut far = near.clone();
        far[5] = 1;
        let sites: Vec<usize> = (0..10).chain([20]).collect();
        assert!(!haplotypes_contradict(
            &wide,
            0,
            &block(sites.clone(), near),
            0
        ));
        assert!(haplotypes_contradict(&wide, 0, &block(sites, far), 0));
        assert!(!haplotypes_contradict(
            &wide,
            0,
            &block(vec![30], vec![1]),
            0
        ));
    }

    #[test]
    fn overlapping_snv_and_deletion_are_kept_for_reconstruct() {
        let dir = std::env::temp_dir().join(format!("minorcall_snv_del_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let vcf_path = dir.join("sites.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=c,length=10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             c\t2\t.\tGT\tG\t.\tPASS\t.\n\
             c\t3\t.\tT\tC\t.\tPASS\t.\n",
        )
        .unwrap();
        let reference = HashMap::from([("c".to_owned(), b"AGTACGTACG".to_vec())]);
        let mut s_drop = haplotype::HaplotypeSummary::default();
        let dropped = haplotype::load_sites(&vcf_path, &reference, &mut s_drop, false).unwrap();
        assert!(dropped.is_empty());
        assert_eq!(s_drop.multiallelic, 2);

        let mut s_keep = haplotype::HaplotypeSummary::default();
        let kept = haplotype::load_sites(&vcf_path, &reference, &mut s_keep, true).unwrap();
        assert_eq!(kept.len(), 2);
        assert!(kept.iter().all(|s| s.siblings.is_empty()));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn short_read_overlapping_snv_del_and_window_dedup() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_short_up_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig = "ctg";
        // 1500 bp reference with two distant 2-site windows and one overlapping SNV+deletion pair:
        // - sites at pos0=10 (SNV), 20 (Del of 3 bp across pos0 21..24), 22 (SNV inside that deletion!), 120 (SNV)
        // - distant 2-site component at pos0=1200, 1240 covered by sliding windows without chaining across 120..1200
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(1500).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">{contig}\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_base = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=1500>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        // 1-based: 11 (SNV), 21 (DEL of 3 bases ref[20..24]->ref[20]), 23 (SNV inside DEL), 121 (SNV), 1201 (SNV), 1241 (SNV)
        for p0 in [10usize, 119, 1200, 1240] {
            vcf.push_str(&format!(
                "{contig}\t{}\t.\t{}\t{}\t.\tPASS\t.\n",
                p0 + 1,
                ref_seq[p0] as char,
                alt_base(ref_seq[p0]) as char
            ));
            if p0 == 10 {
                vcf.push_str(&format!(
                    "{contig}\t21\t.\t{}\t{}\t.\tPASS\t.\n",
                    std::str::from_utf8(&ref_seq[20..24]).unwrap(),
                    ref_seq[20] as char
                ));
                vcf.push_str(&format!(
                    "{contig}\t23\t.\t{}\t{}\t.\tPASS\t.\n",
                    ref_seq[22] as char,
                    alt_base(ref_seq[22]) as char
                ));
            }
        }
        std::fs::write(&vcf_path, vcf).unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", contig).push_tag(b"LN", 1500);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let write_read =
                |w: &mut Writer, name: &str, pos0: i64, seq: &[u8], cigar: CigarString| {
                    let mut rec = Record::new();
                    rec.set(name.as_bytes(), Some(&cigar), seq, &vec![30u8; seq.len()]);
                    rec.set_tid(0);
                    rec.set_pos(pos0);
                    rec.set_mapq(60);
                    w.write(&rec).unwrap();
                };
            // Window 1 (0..200): 70 H1 (all ref), 20 H2 (del at 20 + alt at 120), 10 H3 (SNVs at 10 & 22)
            for idx in 0..70usize {
                write_read(
                    &mut writer,
                    &format!("w1_h1_{idx}"),
                    0,
                    &ref_seq[..200],
                    CigarString(vec![Cigar::Match(200)]),
                );
            }
            for idx in 0..20usize {
                let mut s = ref_seq[..200].to_vec();
                s[119] = alt_base(ref_seq[119]);
                s.drain(21..24);
                write_read(
                    &mut writer,
                    &format!("w1_h2_{idx}"),
                    0,
                    &s,
                    CigarString(vec![Cigar::Match(21), Cigar::Del(3), Cigar::Match(176)]),
                );
            }
            for idx in 0..10usize {
                let mut s = ref_seq[..200].to_vec();
                s[10] = alt_base(ref_seq[10]);
                s[22] = alt_base(ref_seq[22]);
                write_read(
                    &mut writer,
                    &format!("w1_h3_{idx}"),
                    0,
                    &s,
                    CigarString(vec![Cigar::Match(200)]),
                );
            }
            // Reads in 40..100 span only conserved stretch between H1 and H2/H3 -> fill H1 via `alike`
            for idx in 0..20usize {
                write_read(
                    &mut writer,
                    &format!("mid_shared_{idx}"),
                    40,
                    &ref_seq[40..100],
                    CigarString(vec![Cigar::Match(60)]),
                );
            }
            // Distant 2-site window (1150..1350): covered twice as sliding windows advance; must produce 1 block, not 2
            for idx in 0..40usize {
                write_read(
                    &mut writer,
                    &format!("w2_h1_{idx}"),
                    1150,
                    &ref_seq[1150..1350],
                    CigarString(vec![Cigar::Match(200)]),
                );
            }
            for idx in 0..20usize {
                let mut s = ref_seq[1150..1350].to_vec();
                s[1200 - 1150] = alt_base(ref_seq[1200]);
                s[1240 - 1150] = alt_base(ref_seq[1240]);
                write_read(
                    &mut writer,
                    &format!("w2_h2_{idx}"),
                    1150,
                    &s,
                    CigarString(vec![Cigar::Match(200)]),
                );
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let cons_fa = dir.join("cons.fa");
        let mut c = cfg();
        c.reads.long_reads = false;
        c.reads.max_span = 1000;
        c.fasta = Some(cons_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.sites, 6);
        let tsv = std::fs::read_to_string(&out_tsv).unwrap();
        let rows: Vec<&str> = tsv.lines().skip(1).collect();
        // Block 1 has 3 haplotypes (H1 0000, H2 0101, H3 1010) over 4 sites; block 2 has 2 haplotypes over 2 sites (deduplicated).
        let b1: Vec<&str> = rows.iter().copied().filter(|l| l.starts_with("1\t")).collect();
        let b2: Vec<&str> = rows.iter().copied().filter(|l| l.starts_with("2\t")).collect();
        assert_eq!(b1.len(), 3, "expected 3 block-1 haplotypes: {tsv}");
        assert_eq!(b2.len(), 2, "expected deduplicated 2-site block 2: {tsv}");
        assert!(rows.iter().all(|l| l.starts_with("1\t") || l.starts_with("2\t")), "unexpected extra block: {tsv}");
        assert!(b1.iter().any(|l| l.contains("\t0101\t")));
        assert!(b1.iter().any(|l| l.contains("\t1010\t")));

        let fa = std::fs::read_to_string(&cons_fa).unwrap();
        // H1 gets shared reads (`alike`), so pos 40..100 is non-N and consensus has no N bases;
        // H2 has the 3-bp deletion (length 197 vs 200).
        let mut seqs: Vec<String> = Vec::new();
        for l in fa.lines() {
            if l.starts_with('>') {
                seqs.push(String::new());
            } else if let Some(last) = seqs.last_mut() {
                last.push_str(l);
            }
        }
        assert_eq!(seqs.len(), 5);
        assert_eq!(seqs[0].len(), 200);
        assert!(!seqs[0].contains('N'));
        assert_eq!(seqs[1].len(), 197);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn clean_small_indel_gate_distinguishes_clean_noisy_and_third_party_sites() {
        let mk = |ieq: Option<f64>, od_frac: Option<f64>, hrun: Option<usize>| Site {
            contig: "c".into(),
            pos0: 10,
            reference: b"GAA".to_vec(),
            alt: b"G".to_vec(),
            kind: haplotype::Kind::Del,
            event: (11, b"AA".to_vec()),
            siblings: Vec::new(),
            ieq,
            od_frac,
            hrun,
            af: None,
        };
        // Clean non-homopolymer 2-bp R10-like site: passes clean gate and is not marked noisy.
        let clean = mk(Some(26.0), Some(0.08), Some(1));
        assert!(is_clean_small_indel(&clean));
        assert!(!is_noisy_indel(&clean));

        // Clean 1-bp site stays excluded from phasing (left to consensus FASTA).
        let one_bp = Site {
            reference: b"GA".to_vec(),
            event: (11, b"A".to_vec()),
            ..mk(Some(30.0), Some(0.05), Some(1))
        };
        assert!(!is_clean_small_indel(&one_bp));
        assert!(is_noisy_indel(&one_bp));

        // Homopolymer >= 3 bp stays excluded & noisy even when IEQ/OD look good.
        let hp3 = mk(Some(26.0), Some(0.08), Some(3));
        assert!(!is_clean_small_indel(&hp3));
        assert!(is_noisy_indel(&hp3));

        // High other-allele noise or low class IEQ stays excluded & noisy.
        let noisy_od = mk(Some(26.0), Some(0.20), Some(1));
        assert!(!is_clean_small_indel(&noisy_od));
        assert!(is_noisy_indel(&noisy_od));
        let noisy_ieq = mk(Some(24.0), Some(0.08), Some(1));
        assert!(!is_clean_small_indel(&noisy_ieq));
        assert!(is_noisy_indel(&noisy_ieq));

        // Third-party VCF without minorcall INFO tags falls back to conservative exclusion.
        let third_party = mk(None, None, None);
        assert!(!is_clean_small_indel(&third_party));
        assert!(is_noisy_indel(&third_party));
    }

    #[test]
    fn multithreaded_reconstruct_and_bootstrap_are_bit_identical() {
        let h1 = vec![0u8; 10];
        let h2 = vec![1, 1, 1, 1, 1, 0, 0, 0, 0, 0];
        let h3 = vec![0, 0, 0, 0, 0, 1, 1, 1, 1, 1];
        let mut rows: Vec<(Vec<u8>, f64)> = vec![
            (h1.clone(), 500.0),
            (h2.clone(), 300.0),
            (h3.clone(), 200.0),
        ];
        // Add >= 80 distinct error / partial rows so candidate scoring, bootstrap, and merge_pairs
        // all enter their parallel paths (>= 64 rows, >= 4 candidates/replicates).
        for (base, c) in [(&h1, 2.0), (&h2, 1.0), (&h3, 1.0)] {
            for a in 0..10 {
                let mut r = base.clone();
                r[a] ^= 1;
                rows.push((r, c));
            }
            for a in 0..7 {
                let mut r = base.clone();
                r[a] ^= 1;
                r[(a + 3) % 10] ^= 1;
                rows.push((r, 1.0));
            }
        }
        for start in 0..6 {
            let mut r = vec![MISSING; 10];
            for item in r.iter_mut().skip(start).take(4) {
                *item = 0;
            }
            rows.push((r, 10.0));
        }
        for s in 0..35 {
            let mut r = h1.clone();
            r[s % 10] = MISSING;
            for flip in [(s * 3 + 1) % 10, (s * 7 + 2) % 10] {
                if r[flip] != MISSING {
                    r[flip] ^= 1;
                }
            }
            rows.push((r, 1.0));
        }
        let d = Patterns::new(
            10,
            rows.iter().map(|(r, _)| r.clone()).collect(),
            rows.iter().map(|(_, c)| *c).collect(),
        );
        assert!(d.rows.len() >= 64);

        let mut c1 = cfg();
        c1.reads.long_reads = true;
        c1.threads = 1;
        let m1 = reconstruct_with_threads(&d, &c1, &[], 1);
        let m4 = reconstruct_with_threads(&d, &c1, &[], 4);
        assert_eq!(m1.haps.len(), 3, "{:?}", m1.haps);
        assert_eq!(m1.haps, m4.haps);
        assert_eq!(m1.ids, m4.ids);
        assert_eq!(
            m1.pi.iter().map(|p| p.to_bits()).collect::<Vec<_>>(),
            m4.pi.iter().map(|p| p.to_bits()).collect::<Vec<_>>()
        );

        let ci1 = frequency_intervals(&m1, &d, 0x9E37_79B9_7F4A_7C15, 1);
        let ci4 = frequency_intervals(&m4, &d, 0x9E37_79B9_7F4A_7C15, 4);
        let bits1: Vec<(u64, u64)> = ci1.iter().map(|&(l, h)| (l.to_bits(), h.to_bits())).collect();
        let bits4: Vec<(u64, u64)> = ci4.iter().map(|&(l, h)| (l.to_bits(), h.to_bits())).collect();
        assert_eq!(bits1, bits4);

        // Directly exercise `merge_pairs_with_threads` parallel path (`top.len() >= 2`).
        let mut split1 = m1.clone();
        let mut dup = h1.clone();
        dup[0] ^= 1;
        split1.haps.push(dup);
        split1.pi = vec![0.49, 0.30, 0.20, 0.01];
        split1.ids.push(None);
        let mut split4 = split1.clone();
        let mut ll1 = total_loglik(&split1, &d);
        let mut ll4 = total_loglik(&split4, &d);
        merge_pairs_with_threads(&mut split1, &mut ll1, &d, 1);
        merge_pairs_with_threads(&mut split4, &mut ll4, &d, 4);
        assert_eq!(split1.haps, split4.haps);
        assert_eq!(ll1.to_bits(), ll4.to_bits());
        assert_eq!(
            split1.pi.iter().map(|p| p.to_bits()).collect::<Vec<_>>(),
            split4.pi.iter().map(|p| p.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn multithreaded_run_matches_single_threaded_across_contigs() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_mt_run_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(400).collect();
        let ref_str = std::str::from_utf8(&ref_seq).unwrap();
        let ref_path = dir.join("ref.fa");
        std::fs::write(&ref_path, format!(">ctg1\n{ref_str}\n>ctg2\n{ref_str}\n")).unwrap();
        let alt_base = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=400>\n##contig=<ID=ctg2,length=400>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for ctg in ["ctg1", "ctg2"] {
            for p0 in [50usize, 120, 210] {
                vcf.push_str(&format!(
                    "{ctg}\t{}\t.\t{}\t{}\t.\tPASS\t.\n",
                    p0 + 1,
                    ref_seq[p0] as char,
                    alt_base(ref_seq[p0]) as char
                ));
            }
        }
        std::fs::write(&vcf_path, vcf).unwrap();

        let mut header = Header::new();
        for ctg in ["ctg1", "ctg2"] {
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", ctg).push_tag(b"LN", 400);
            header.push_record(&sq);
        }
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let write_read = |w: &mut Writer, tid: i32, name: &str, seq: &[u8]| {
                let mut rec = Record::new();
                rec.set(
                    name.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(seq.len() as u32)])),
                    seq,
                    &vec![30u8; seq.len()],
                );
                rec.set_tid(tid);
                rec.set_pos(0);
                rec.set_mapq(60);
                w.write(&rec).unwrap();
            };
            for (tid, label, n_alt) in [(0i32, "c1", 25usize), (1i32, "c2", 30usize)] {
                for idx in 0..(100 - n_alt) {
                    write_read(&mut writer, tid, &format!("{label}_h1_{idx}"), &ref_seq);
                }
                let mut alt_seq = ref_seq.clone();
                for p0 in [50usize, 120, 210] {
                    alt_seq[p0] = alt_base(ref_seq[p0]);
                }
                for idx in 0..n_alt {
                    write_read(&mut writer, tid, &format!("{label}_h2_{idx}"), &alt_seq);
                }
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let run_with = |threads: usize, tag: &str| {
            let out_tsv = dir.join(format!("{tag}.tsv"));
            let out_fa = dir.join(format!("{tag}.fa"));
            let out_assign = dir.join(format!("{tag}_assign.tsv"));
            let mut c = cfg();
            c.reads.long_reads = true;
            c.reads.max_span = 2000;
            c.fasta = Some(out_fa.clone());
            c.fasta_mode = FastaMode::Consensus;
            c.read_assignments = Some(out_assign.clone());
            c.threads = threads;
            let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
            (
                summary,
                std::fs::read(&out_tsv).unwrap(),
                std::fs::read(&out_fa).unwrap(),
                std::fs::read(&out_assign).unwrap(),
            )
        };
        let (s1, t1, f1, a1) = run_with(1, "t1");
        let (s4, t4, f4, a4) = run_with(4, "t4");
        assert_eq!(s1.sites, s4.sites);
        assert_eq!(s1.components, 2);
        assert_eq!(s1.components, s4.components);
        assert_eq!(s1.tables[0].haplotypes, s4.tables[0].haplotypes);
        assert_eq!(s1.windows, s4.windows);
        assert_eq!(s1.assigned_reads, s4.assigned_reads);
        assert_eq!(s1.unassigned_reads, s4.unassigned_reads);
        assert_eq!(t1, t4);
        assert_eq!(f1, f4);
        assert_eq!(a1, a4);
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn build_non_repeat_200bp() -> Vec<u8> {
        let mut ref_seq = Vec::with_capacity(200);
        let bases = b"ACGTCGATAGCATGCATCGACTAGCATGCTAGCATGCATG";
        while ref_seq.len() < 200 {
            for i in 0..bases.len() {
                if ref_seq.len() == 200 {
                    break;
                }
                ref_seq.push(bases[(i + ref_seq.len() / 13) % bases.len()]);
            }
        }
        // Embed SARS-CoV-2 Spike-like motif around 98..110 (SNV near 6-nt del TTTATT).
        ref_seq[98..110].copy_from_slice(b"ACGTTTATTGCA");
        ref_seq
    }

    fn alt_of(b: u8) -> u8 {
        match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        }
    }

    fn make_6bp_del_long_read_fixture(
        tag: &str,
        include_del_in_vcf: bool,
    ) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf, std::path::PathBuf, Vec<u8>) {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_6bp_{tag}_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq = build_non_repeat_200bp();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let vcf_path = dir.join("calls.vcf");
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=200>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for p0 in [40usize, 98, 150] {
            vcf.push_str(&format!(
                "ctg\t{}\t.\t{}\t{}\t.\tPASS\t.\n",
                p0 + 1,
                ref_seq[p0] as char,
                alt_of(ref_seq[p0]) as char
            ));
        }
        if include_del_in_vcf {
            // 0-based anchor 100 ('G'), deleted 101..107 ("TTTATT") -> 1-based pos 101 GTTTATT>G.
            vcf.push_str(&format!(
                "ctg\t101\t.\t{}\t{}\t.\tPASS\t.\n",
                std::str::from_utf8(&ref_seq[100..107]).unwrap(),
                ref_seq[100] as char
            ));
        }
        std::fs::write(&vcf_path, vcf).unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 200);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let write_read = |w: &mut Writer, name: &str, seq: &[u8], cigar: CigarString| {
                let mut rec = Record::new();
                rec.set(name.as_bytes(), Some(&cigar), seq, &vec![30u8; seq.len()]);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                w.write(&rec).unwrap();
            };
            let mut expected_h1 = ref_seq.clone();
            expected_h1[40] = alt_of(ref_seq[40]);
            expected_h1[98] = alt_of(ref_seq[98]);
            expected_h1[150] = alt_of(ref_seq[150]);
            expected_h1.drain(101..107);
            assert_eq!(expected_h1.len(), 194);

            // 80 H1 reads: 68 clean 6-nt del at 101..107, 6 shifted left (100..106), 6 shifted right (102..108).
            for idx in 0..80usize {
                let (del_s, cigar) = if idx < 68 {
                    (101usize, CigarString(vec![Cigar::Match(101), Cigar::Del(6), Cigar::Match(93)]))
                } else if idx < 74 {
                    (100usize, CigarString(vec![Cigar::Match(100), Cigar::Del(6), Cigar::Match(94)]))
                } else {
                    (102usize, CigarString(vec![Cigar::Match(102), Cigar::Del(6), Cigar::Match(92)]))
                };
                let mut s = ref_seq.clone();
                s[40] = alt_of(ref_seq[40]);
                s[98] = alt_of(ref_seq[98]);
                s[150] = alt_of(ref_seq[150]);
                s.drain(del_s..del_s + 6);
                write_read(&mut writer, &format!("h1_{idx}"), &s, cigar);
            }
            // 20 H2 (reference) reads.
            for idx in 0..20usize {
                write_read(
                    &mut writer,
                    &format!("h2_{idx}"),
                    &ref_seq,
                    CigarString(vec![Cigar::Match(200)]),
                );
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
        (dir, ref_path, bam_path, vcf_path, ref_seq)
    }

    fn read_fasta_records(path: &Path) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = Vec::new();
        for line in std::fs::read_to_string(path).unwrap().lines() {
            if let Some(hdr) = line.strip_prefix('>') {
                out.push((hdr.to_owned(), String::new()));
            } else if let Some((_, seq)) = out.last_mut() {
                seq.push_str(line.trim());
            }
        }
        out
    }

    #[test]
    fn long_read_consensus_preserves_exact_6bp_deletion_with_shifted_reads_and_flanking_snv() {
        let (dir, ref_path, bam_path, vcf_path, ref_seq) =
            make_6bp_del_long_read_fixture("called", true);
        let out_tsv = dir.join("hap.tsv");
        let out_fa = dir.join("cons.fa");
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.max_span = 2000;
        c.fasta = Some(out_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.tables[0].haplotypes, 2);

        let mut expected_h1 = ref_seq.clone();
        expected_h1[40] = alt_of(ref_seq[40]);
        expected_h1[98] = alt_of(ref_seq[98]);
        expected_h1[150] = alt_of(ref_seq[150]);
        expected_h1.drain(101..107);

        let fastas = read_fasta_records(&out_fa);
        assert_eq!(fastas.len(), 2);
        let (hdr1, seq1) = &fastas[0];
        assert_eq!(seq1.len(), 194, "expected exact 6-nt del (hdr: {hdr1})");
        assert_eq!(seq1.as_bytes(), expected_h1.as_slice(), "hdr: {hdr1}");
        assert!(hdr1.contains("n_ambig=0"), "{hdr1}");
        assert_eq!(fastas[1].1.as_bytes(), ref_seq.as_slice());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn long_read_consensus_applies_uncalled_6bp_deletion_without_widening() {
        let (dir, ref_path, bam_path, vcf_path, ref_seq) =
            make_6bp_del_long_read_fixture("uncalled", false);
        let out_tsv = dir.join("hap.tsv");
        let out_fa = dir.join("cons.fa");
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.max_span = 2000;
        c.fasta = Some(out_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.tables[0].haplotypes, 2);

        let mut expected_h1 = ref_seq.clone();
        expected_h1[40] = alt_of(ref_seq[40]);
        expected_h1[98] = alt_of(ref_seq[98]);
        expected_h1[150] = alt_of(ref_seq[150]);
        expected_h1.drain(101..107);

        let fastas = read_fasta_records(&out_fa);
        assert_eq!(fastas.len(), 2);
        let (hdr1, seq1) = &fastas[0];
        assert_eq!(seq1.len(), 194, "expected exact 6-nt uncalled del (hdr: {hdr1})");
        assert_eq!(seq1.as_bytes(), expected_h1.as_slice(), "hdr: {hdr1}");
        assert!(hdr1.contains("n_ambig=0"), "{hdr1}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn long_read_consensus_does_not_double_delete_non_repeat_shifted_gap() {
        let ref_seq = b"ACGTACGTCTAGCTAGGACTCCTAGCTAGCTGACTGATCGTAGCTGATCGTA";
        let mut pileup = HapPileup::default();
        pileup.cover(0, ref_seq.len());
        for (p, c) in pileup.counts.iter_mut().enumerate() {
            c.depth = 100;
            c.bases[base_slot(ref_seq[p]).unwrap()] = 100;
        }
        // All 100 reads place the 6-nt deletion shifted to [22, 28) instead of called [20, 26).
        for p in 22..28 {
            pileup.counts[p].bases = [0; 4];
            pileup.counts[p].del = 100;
        }
        for _ in 0..100 {
            pileup.add_deletion(22, 28);
        }
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 19,
            reference: ref_seq[19..26].to_vec(),
            alt: vec![ref_seq[19]],
            kind: haplotype::Kind::Del,
            event: (20, ref_seq[20..26].to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cons = build_consensus_sequence(ref_seq, &sites, &[1], &pileup, 5, 0.8, &[]);
        assert_eq!(cons.seq.len(), ref_seq.len() - 6);
        assert_eq!(cons.n_ambig, 0);
        let mut expected = ref_seq[..20].to_vec();
        expected.extend_from_slice(&ref_seq[26..]);
        assert_eq!(cons.seq, expected);
    }

    #[test]
    fn consensus_stops_with_its_reads_and_lets_reads_overrule_inferred_states() {
        let ref_seq = b"ACGTTGCAAGCTTCGATCCGTAGGCTAACGTTACGGATCC";
        let mut pileup = HapPileup::default();
        pileup.cover(0, 30);
        for (p, c) in pileup.counts.iter_mut().enumerate().take(30) {
            c.depth = 10;
            c.bases[base_slot(ref_seq[p]).unwrap()] = 10;
        }
        // All reads delete [11, 14), over a called substitution the haplotype carries at 12.
        for p in 11..14 {
            pileup.counts[p].bases = [0; 4];
            pileup.counts[p].del = 10;
        }
        for _ in 0..10 {
            pileup.add_deletion(11, 14);
        }
        // 9 of 10 reads carry an insertion the model phased as absent.
        pileup.insertions.insert(19, vec![(b"G".to_vec(), 9)]);
        let site = |pos0: i64, kind, reference: &[u8], alt: &[u8], event: (i64, &[u8])| Site {
            contig: "c".into(),
            pos0,
            reference: reference.to_vec(),
            alt: alt.to_vec(),
            kind,
            event: (event.0, event.1.to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let sites = vec![
            site(12, haplotype::Kind::Snv, b"T", b"A", (0, b"")),
            site(18, haplotype::Kind::Ins, b"C", b"CG", (19, b"G")),
            // Called beyond the haplotype's reads: the record stops where they do.
            site(35, haplotype::Kind::Snv, b"G", b"A", (0, b"")),
        ];
        let cons = build_consensus_sequence(ref_seq, &sites, &[1, 0, 0], &pileup, 5, 0.8, &[]);
        assert_eq!((cons.ext_start, cons.ext_end), (0, 30));
        let expected = [&ref_seq[..11], &ref_seq[14..19], b"G", &ref_seq[19..30]].concat();
        assert_eq!(cons.seq, expected);
        assert_eq!((cons.n_ambig, cons.uncalled_diffs, cons.conflicts), (0, 2, 2));
    }

    #[test]
    fn long_read_insertion_counts_on_mean_quality() {
        let ref_seq = b"ACGTTGCAAGCTTCGATCCGTAGGCTAACGTTACGGATCC";
        let read = [&ref_seq[..20], b"TA", &ref_seq[20..30]].concat();
        let mut qual = vec![30u8; read.len()];
        qual[20] = 2; // one low base; the insertion's mean is 16
        let mut rec = bam::Record::new();
        let cigar = bam::record::CigarString(vec![
            bam::record::Cigar::Match(20),
            bam::record::Cigar::Ins(2),
            bam::record::Cigar::Match(10),
        ]);
        rec.set(b"r1", Some(&cigar), &read, &qual);
        rec.set_pos(0);
        let mut c = cfg();
        c.reads.long_reads = true;
        let pileup = HapPileup::default();
        let primers = crate::reference::Intervals::default();
        let mut pileup = pileup;
        accumulate_read(&rec, ref_seq, "c", &c.reads, &primers, (i64::MIN, i64::MAX), &mut pileup);
        assert_eq!(pileup.insertion_count(20, b"TA"), 1);
    }

    #[test]
    fn shift_guard_keeps_distinct_nearby_cooccurring_deletion() {
        let ref_seq = b"ACGTTTAAAGTACTTGATGCAGTCGATCGATCGATCGATCGATCGATCGA";
        // Active 3-bp deletion at [4, 7) ("TTT") co-occurs with uncalled 8-bp deletion at [10, 18) ("GTACTTGA").
        let mut pileup = HapPileup::default();
        pileup.cover(0, ref_seq.len());
        for (p, c) in pileup.counts.iter_mut().enumerate() {
            c.depth = 100;
            c.bases[base_slot(ref_seq[p]).unwrap()] = 100;
        }
        for p in 4..7 {
            pileup.counts[p].bases = [0; 4];
            pileup.counts[p].del = 95;
        }
        for p in 10..18 {
            pileup.counts[p].bases = [0; 4];
            pileup.counts[p].del = 94;
        }
        for _ in 0..95 {
            pileup.add_deletion(4, 7);
        }
        for _ in 0..94 {
            pileup.add_deletion(10, 18);
        }
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 3,
            reference: ref_seq[3..7].to_vec(),
            alt: vec![ref_seq[3]],
            kind: haplotype::Kind::Del,
            event: (4, ref_seq[4..7].to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cons = build_consensus_sequence(ref_seq, &sites, &[1], &pileup, 5, 0.8, &[]);
        let expected = [&ref_seq[..4], &ref_seq[7..10], &ref_seq[18..]].concat();
        assert_eq!(cons.seq, expected);
        assert_eq!(cons.n_ambig, 0);
    }

    #[test]
    fn modal_clustered_uncalled_deletion_is_applied_across_shifted_spans() {
        let ref_seq = b"ACGTACGTCTAGCTAGGACTCCTAGCTAGCTGACTGATCGTAGCTGATCGTA";
        let mut pileup = HapPileup::default();
        pileup.cover(0, ref_seq.len());
        for (p, c) in pileup.counts.iter_mut().enumerate() {
            c.depth = 100;
            c.bases[base_slot(ref_seq[p]).unwrap()] = 100;
        }
        // Modal 6-bp deletion [20, 26) at 75% exact + shifted 7-bp/5-bp spans so per-base del >= 85%.
        for p in 20..26 {
            pileup.counts[p].bases = [0; 4];
            pileup.counts[p].del = 90;
        }
        for _ in 0..75 {
            pileup.add_deletion(20, 26);
        }
        for _ in 0..15 {
            pileup.add_deletion(19, 26);
        }
        let sites = vec![Site {
            contig: "c".into(),
            pos0: 5,
            reference: vec![ref_seq[5]],
            alt: vec![alt_of(ref_seq[5])],
            kind: haplotype::Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        }];
        let cons = build_consensus_sequence(ref_seq, &sites, &[0], &pileup, 5, 0.8, &[]);
        let expected = [&ref_seq[..20], &ref_seq[26..]].concat();
        assert_eq!(cons.seq, expected);
        assert_eq!(cons.n_ambig, 0);
    }

    #[test]
    fn carried_read_indels_supports_cross_block_contrast_and_fixed_indels() {
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let ins_site = Site {
            contig: "c".into(),
            pos0: 9,
            reference: b"T".to_vec(),
            alt: b"TA".to_vec(),
            kind: haplotype::Kind::Ins,
            event: (10, b"A".to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let fixed_site = Site {
            contig: "c".into(),
            pos0: 19,
            reference: b"T".to_vec(),
            alt: b"TG".to_vec(),
            kind: haplotype::Kind::Ins,
            event: (20, b"G".to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let mut p_block1 = HapPileup::default();
        p_block1.cover(0, ref_seq.len());
        for c in &mut p_block1.counts {
            c.depth = 20;
        }
        p_block1.insertions.insert(10, vec![(b"A".to_vec(), 12)]); // 60% -> needs cross-block contrast
        p_block1.insertions.insert(20, vec![(b"G".to_vec(), 17)]); // 85% -> fixed/consensus

        let mut p_block2_other = HapPileup::default();
        p_block2_other.cover(0, ref_seq.len());
        for c in &mut p_block2_other.counts {
            c.depth = 20;
        }
        let read_indels = [ins_site, fixed_site];
        // When passed only p_block1, fixed_site (85%) passes, ins_site (60%) lacks contrast.
        let single = carried_read_indels(ref_seq, "c", &read_indels, &[&p_block1], 0..1, 5);
        assert_eq!(single[0].len(), 1);
        assert_eq!(single[0][0].event.0, 20);
        // With p_block2_other across blocks on the same contig, both pass.
        let cross = carried_read_indels(
            ref_seq,
            "c",
            &read_indels,
            &[&p_block1, &p_block2_other],
            0..1,
            5,
        );
        assert_eq!(cross[0].len(), 2);
    }

    #[test]
    fn clonal_contig_with_zero_sites_emits_consensus_fasta() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_clonal_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(120).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=120>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .unwrap();
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 120);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            for i in 0..20 {
                let mut rec = Record::new();
                rec.set(
                    format!("r{i}").as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(120)])),
                    &ref_seq,
                    &[30u8; 120],
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        // Consensus mode (the long-read default) and sites mode (the short-read default) alike.
        for (mode, long_reads) in [(FastaMode::Consensus, true), (FastaMode::Sites, false)] {
            let out_tsv = dir.join("hap.tsv");
            let out_fa = dir.join("cons.fa");
            let mut c = cfg();
            c.reads.long_reads = long_reads;
            c.fasta = Some(out_fa.clone());
            c.fasta_mode = mode;
            let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
            assert_eq!(summary.components, 0);
            let fastas = read_fasta_records(&out_fa);
            assert_eq!(fastas.len(), 1);
            assert!(fastas[0].0.starts_with("b1_H1 contig=ctg") && fastas[0].0.contains("frequency=1.000000"));
            assert_eq!(fastas[0].1.as_bytes(), ref_seq.as_slice());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn modal_clustered_uncalled_deletion_guard_respects_cooccurrence() {
        // Unique flanking bases around [15..20) (ATGCA) and [22..26) (CTGA) prevent left-shift.
        let ref_seq = b"ACGTACGTACGTACGATGCATTCTGATTACGTACGTACGTACGTACGTACGT";
        let called_site = Site {
            contig: "c".into(),
            pos0: 14,
            reference: ref_seq[14..20].to_vec(),
            alt: vec![ref_seq[14]],
            kind: haplotype::Kind::Del,
            event: (15, ref_seq[15..20].to_vec()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let make_pileup = |called_n: u32, modal_n: u32, shifted_n: u32| {
            let mut pileup = HapPileup::default();
            pileup.cover(0, ref_seq.len());
            for (p, c) in pileup.counts.iter_mut().enumerate() {
                c.depth = 100;
                c.bases[base_slot(ref_seq[p]).unwrap()] = 100;
            }
            for p in 15..20 {
                pileup.counts[p].bases = [0; 4];
                pileup.counts[p].del = called_n;
            }
            for _ in 0..called_n {
                pileup.add_deletion(15, 20);
            }
            for p in 22..26 {
                pileup.counts[p].bases = [0; 4];
                pileup.counts[p].del = modal_n + shifted_n;
            }
            for _ in 0..modal_n {
                pileup.add_deletion(22, 26);
            }
            for _ in 0..shifted_n {
                pileup.add_deletion(21, 26);
            }
            pileup
        };

        // Alternative placement (45 + 60 <= 120): modal [22, 26) is blocked beside active [15, 20).
        let excl = make_pileup(45, 60, 25);
        let cons_excl = build_consensus_sequence(
            ref_seq,
            std::slice::from_ref(&called_site),
            &[1],
            &excl,
            5,
            0.8,
            &[],
        );
        assert_eq!(
            cons_excl.seq,
            [&ref_seq[..15], &ref_seq[20..]].concat(),
            "alternative deletion near called [15, 20) must not be double-deleted"
        );

        // Co-occurring deletion (95 + 75 > 120): modal [22, 26) is still applied alongside [15, 20).
        let coocc = make_pileup(95, 75, 15);
        let cons_coocc = build_consensus_sequence(
            ref_seq,
            std::slice::from_ref(&called_site),
            &[1],
            &coocc,
            5,
            0.8,
            &[],
        );
        assert_eq!(
            cons_coocc.seq,
            [&ref_seq[..15], &ref_seq[20..22], &ref_seq[26..]].concat(),
            "distinct co-occurring deletion beside [15, 20) must be kept"
        );
    }

    #[test]
    fn two_disjoint_blocks_shared_reads_emit_nonempty_fasta() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_two_blocks_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let contig_len = 300usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let sites_pos = [30usize, 50, 230, 250];
        let mut vcf_body = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=300>\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for &p in &sites_pos {
            vcf_body.push_str(&format!(
                "ctg\t{}\t.\t{}\t{}\t60\tPASS\tAF=0.5\n",
                p + 1,
                ref_seq[p] as char,
                alt_of(ref_seq[p]) as char,
            ));
        }
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(&vcf_path, vcf_body).unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; contig_len];
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            for i in 0..40usize {
                let mut seq = ref_seq.clone();
                if i / 10 % 2 == 1 {
                    seq[30] = alt_of(ref_seq[30]);
                    seq[50] = alt_of(ref_seq[50]);
                }
                if (i / 20) == 1 {
                    seq[230] = alt_of(ref_seq[230]);
                    seq[250] = alt_of(ref_seq[250]);
                }
                let mut rec = Record::new();
                rec.set(format!("m{i}").as_bytes(), Some(&cigar), &seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_fa = dir.join("cons.fa");
        let mut c = cfg();
        c.reads.long_reads = true;
        c.reads.max_span = 40;
        c.fasta = Some(out_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.components, 2, "expected two independent phase blocks");
        let fastas = read_fasta_records(&out_fa);
        assert_eq!(fastas.len(), 4, "expected 2 haplotypes in each of 2 blocks");
        for (hdr, seq) in &fastas {
            assert!(!seq.is_empty(), "empty consensus sequence for {hdr}");
            assert!(!hdr.contains("span=1..0"), "impossible span in {hdr}");
            assert!(!hdr.contains("median_depth=0 "), "zero depth in {hdr}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn mask_deleted_sites_ignores_deletions_in_masked_primer_end() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_mask_primer_del_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(200).collect();
        let bed_path = dir.join("primers.bed");
        std::fs::write(&bed_path, "ctg\t0\t65\tL1\n").unwrap();
        let refs = HashMap::from([("ctg".to_owned(), ref_seq.clone())]);
        let primers = crate::reference::Intervals::read(&bed_path, &refs).unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 200);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let seq = [ref_seq[..55].to_vec(), ref_seq[63..].to_vec()].concat();
            let qual = vec![30u8; seq.len()];
            let cigar = CigarString(vec![Cigar::Match(55), Cigar::Del(8), Cigar::Match(137)]);
            for i in 0..20usize {
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&cigar), &seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let site = Site {
            contig: "ctg".into(),
            pos0: 70,
            reference: vec![ref_seq[70]],
            alt: vec![b'T'],
            kind: haplotype::Kind::Snv,
            event: (0, Vec::new()),
            siblings: Vec::new(),
            ieq: None,
            od_frac: None,
            hrun: None,
            af: None,
        };
        let mut reads_cfg = cfg().reads;
        reads_cfg.long_reads = true;

        let mut with_primers = vec![site.clone()];
        let mut bam1 = bam::IndexedReader::from_path(&bam_path).unwrap();
        let dropped = mask_deleted_sites(&mut bam1, &mut with_primers, &primers, &reads_cfg).unwrap();
        assert_eq!(dropped, 0);
        assert_eq!(with_primers.len(), 1);

        let mut without_primers = vec![site];
        let mut bam2 = bam::IndexedReader::from_path(&bam_path).unwrap();
        let empty = crate::reference::Intervals::default();
        let dropped_unmasked = mask_deleted_sites(&mut bam2, &mut without_primers, &empty, &reads_cfg).unwrap();
        assert_eq!(dropped_unmasked, 1);
        assert!(without_primers.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn same_qname_in_distinct_read_groups_phases_as_distinct_molecules() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Aux, Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_rg_qname_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let contig_len = 150usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=150>\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 ctg\t41\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg\t81\t.\t{}\t{}\t60\tPASS\tAF=0.5\n",
                ref_seq[40] as char,
                alt_of(ref_seq[40]) as char,
                ref_seq[80] as char,
                alt_of(ref_seq[80]) as char,
            ),
        )
        .unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; contig_len];
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            let mut alt_seq = ref_seq.clone();
            alt_seq[40] = alt_of(ref_seq[40]);
            alt_seq[80] = alt_of(ref_seq[80]);
            for i in 0..20usize {
                for (rg, seq) in [("rg1", &ref_seq), ("rg2", &alt_seq)] {
                    let mut rec = Record::new();
                    rec.set(format!("dup_{i}").as_bytes(), Some(&cigar), seq, &qual);
                    rec.set_tid(0);
                    rec.set_pos(0);
                    rec.set_mapq(60);
                    rec.push_aux(b"RG", Aux::String(rg)).unwrap();
                    writer.write(&rec).unwrap();
                }
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_fa = dir.join("cons.fa");
        let out_assign = dir.join("assign.tsv");
        let mut c = cfg();
        c.fasta = Some(out_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        c.read_assignments = Some(out_assign.clone());
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.components, 1, "distinct read groups must not collapse");
        let fastas = read_fasta_records(&out_fa);
        assert_eq!(fastas.len(), 2);

        let assign_text = std::fs::read_to_string(&out_assign).unwrap();
        let mut seen = HashSet::new();
        let mut rgs_by_pair: HashMap<(String, String), String> = HashMap::new();
        for line in assign_text.lines().skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 14);
            let key = (
                cols[0].to_owned(),
                cols[11].to_owned(),
                cols[12].to_owned(),
                cols[1].to_owned(),
                cols[2].to_owned(),
            );
            assert!(seen.insert(key), "duplicate molecule key row: {line}");
            assert_eq!(cols[9], "1");
            rgs_by_pair.insert((cols[0].to_owned(), cols[11].to_owned()), cols[4].to_owned());
        }
        assert_eq!(seen.len(), 40);
        assert_ne!(
            rgs_by_pair[&("dup_0".to_owned(), "rg1".to_owned())],
            rgs_by_pair[&("dup_0".to_owned(), "rg2".to_owned())]
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn clonal_contig_keeps_leading_insertion_in_both_fasta_modes() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_leading_ins_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let tail: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(119).collect();
        let mut ref_seq = Vec::with_capacity(120);
        ref_seq.push(b'G');
        ref_seq.extend_from_slice(&tail);
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=ctg,length=120>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t1\t.\tG\tAG\t60\tPASS\tAF=1.0\n",
        )
        .unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 120);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        let mut read_seq = Vec::with_capacity(121);
        read_seq.push(b'A');
        read_seq.extend_from_slice(&ref_seq);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; 121];
            let cigar = CigarString(vec![Cigar::Ins(1), Cigar::Match(120)]);
            for i in 0..20usize {
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&cigar), &read_seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        for (mode, long_reads) in [(FastaMode::Consensus, true), (FastaMode::Sites, false)] {
            let out_tsv = dir.join("hap.tsv");
            let out_fa = dir.join("cons.fa");
            let mut c = cfg();
            c.reads.long_reads = long_reads;
            c.fasta = Some(out_fa.clone());
            c.fasta_mode = mode;
            run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
            let fastas = read_fasta_records(&out_fa);
            assert_eq!(fastas.len(), 1);
            assert_eq!(fastas[0].1.len(), 121);
            assert_eq!(fastas[0].1.as_bytes(), read_seq.as_slice());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn phased_haplotype_keeps_leading_insertion_via_contrast_rule() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_phased_leading_ins_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let tail: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(119).collect();
        let mut ref_seq = Vec::with_capacity(120);
        ref_seq.push(b'G');
        ref_seq.extend_from_slice(&tail);
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n\
                 ##contig=<ID=ctg,length=120>\n\
                 ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n\
                 ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                 ##INFO=<ID=OD,Number=1,Type=Integer,Description=\"Other\">\n\
                 ##INFO=<ID=IEQ,Number=1,Type=Float,Description=\"Indel error phred\">\n\
                 ##INFO=<ID=HRUN,Number=1,Type=Integer,Description=\"Homopolymer run\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 ctg\t1\t.\tG\tAG\t60\tPASS\tAF=0.6;DP=100;OD=0;IEQ=50;HRUN=1\n\
                 ctg\t41\t.\t{}\t{}\t60\tPASS\tAF=0.2\n\
                 ctg\t81\t.\t{}\t{}\t60\tPASS\tAF=0.2\n",
                ref_seq[40] as char,
                alt_of(ref_seq[40]) as char,
                ref_seq[80] as char,
                alt_of(ref_seq[80]) as char,
            ),
        )
        .unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 120);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        let mut h1_ins_seq = Vec::with_capacity(121);
        h1_ins_seq.push(b'A');
        h1_ins_seq.extend_from_slice(&ref_seq);
        let mut h2_seq = ref_seq.clone();
        h2_seq[40] = alt_of(ref_seq[40]);
        h2_seq[80] = alt_of(ref_seq[80]);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual_ins = vec![30u8; 121];
            let qual_ref = vec![30u8; 120];
            let cigar_ins = CigarString(vec![Cigar::Ins(1), Cigar::Match(120)]);
            let cigar_ref = CigarString(vec![Cigar::Match(120)]);
            for i in 0..60usize {
                let mut rec = Record::new();
                rec.set(
                    format!("h1i_{i}").as_bytes(),
                    Some(&cigar_ins),
                    &h1_ins_seq,
                    &qual_ins,
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
            for i in 0..20usize {
                let mut rec = Record::new();
                rec.set(
                    format!("h1r_{i}").as_bytes(),
                    Some(&cigar_ref),
                    &ref_seq,
                    &qual_ref,
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
            for i in 0..20usize {
                let mut rec = Record::new();
                rec.set(
                    format!("h2_{i}").as_bytes(),
                    Some(&cigar_ref),
                    &h2_seq,
                    &qual_ref,
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_fa = dir.join("cons.fa");
        let mut c = cfg();
        c.reads.long_reads = true;
        c.fasta = Some(out_fa.clone());
        c.fasta_mode = FastaMode::Consensus;
        run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        let fastas = read_fasta_records(&out_fa);
        assert_eq!(fastas.len(), 2);
        assert_eq!(fastas[0].1.as_bytes(), h1_ins_seq.as_slice());
        assert_eq!(fastas[1].1.as_bytes(), h2_seq.as_slice());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn unpaired_star_qname_molecules_export_distinct_pos_identities() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_star_qname_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 200usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n\
                 ##contig=<ID=ctg,length=200>\n\
                 ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 ctg\t71\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg\t111\t.\t{}\t{}\t60\tPASS\tAF=0.5\n",
                ref_seq[70] as char,
                alt_of(ref_seq[70]) as char,
                ref_seq[110] as char,
                alt_of(ref_seq[110]) as char,
            ),
        )
        .unwrap();

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        let mut alt_full = ref_seq.clone();
        alt_full[70] = alt_of(ref_seq[70]);
        alt_full[110] = alt_of(ref_seq[110]);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            for pos in 0..64usize {
                let len = contig_len - pos;
                let seq = if pos % 2 == 0 {
                    &ref_seq[pos..]
                } else {
                    &alt_full[pos..]
                };
                let qual = vec![30u8; len];
                let cigar = CigarString(vec![Cigar::Match(len as u32)]);
                let mut rec = Record::new();
                rec.set(b"*", Some(&cigar), seq, &qual);
                rec.set_tid(0);
                rec.set_pos(pos as i64);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_assign = dir.join("assign.tsv");
        let mut c = cfg();
        c.read_assignments = Some(out_assign.clone());
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.assigned_reads, 64);

        let assign_text = std::fs::read_to_string(&out_assign).unwrap();
        let mut seen = HashSet::new();
        let mut counts_by_hap: HashMap<String, usize> = HashMap::new();
        for line in assign_text.lines().skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 14);
            assert_eq!(cols[0], "*");
            assert_eq!(cols[11], ".");
            assert_ne!(cols[12], ".");
            assert_eq!(cols[13].len(), 32);
            assert_eq!(cols[9], "1");
            assert!(seen.insert(cols[13].to_owned()), "duplicate exported molecule key: {line}");
            *counts_by_hap.entry(cols[4].to_owned()).or_insert(0) += 1;
        }
        assert_eq!(seen.len(), 64);
        assert_eq!(counts_by_hap.get("b1/H1"), Some(&32));
        assert_eq!(counts_by_hap.get("b1/H2"), Some(&32));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_qname_same_start_preserves_haplotypes_and_fasta() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Aux, Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_star_same_start_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 200usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n\
                 ##contig=<ID=ctg,length=200>\n\
                 ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 ctg\t51\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg\t101\t.\t{}\t{}\t60\tPASS\tAF=0.5\n",
                ref_seq[50] as char,
                alt_of(ref_seq[50]) as char,
                ref_seq[100] as char,
                alt_of(ref_seq[100]) as char,
            ),
        )
        .unwrap();

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        let mut alt_seq = ref_seq.clone();
        alt_seq[50] = alt_of(ref_seq[50]);
        alt_seq[100] = alt_of(ref_seq[100]);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; contig_len];
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            for i in 0..64usize {
                let seq = if i < 32 { &ref_seq } else { &alt_seq };
                let rg = if i % 2 == 0 { "rg1" } else { "rg2" };
                let mut rec = Record::new();
                rec.set(b"*", Some(&cigar), seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                rec.push_aux(b"RG", Aux::String(rg)).unwrap();
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        for &threads in &[1usize, 4usize] {
            let out_tsv = dir.join(format!("hap_t{threads}.tsv"));
            let out_fa = dir.join(format!("cons_t{threads}.fa"));
            let mut c = cfg();
            c.threads = threads;
            c.fasta = Some(out_fa.clone());
            c.fasta_mode = FastaMode::Consensus;
            let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
            assert_eq!(summary.components, 1);
            assert_eq!(summary.assigned_reads, 64);
            let fastas = read_fasta_records(&out_fa);
            assert_eq!(fastas.len(), 2);
            assert!(fastas.iter().all(|(_, s)| s.len() == contig_len));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_qname_cross_contig_each_contig_keeps_primary_assignments() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString, Record},
            Format, Writer,
        };
        let dir = std::env::temp_dir().join(format!(
            "minorcall_star_two_ctg_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 200usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        let s = std::str::from_utf8(&ref_seq).unwrap();
        std::fs::write(&ref_path, format!(">ctg1\n{s}\n>ctg2\n{s}\n")).unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let vcf_path = dir.join("calls.vcf");
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n\
                 ##contig=<ID=ctg1,length=200>\n\
                 ##contig=<ID=ctg2,length=200>\n\
                 ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 ctg1\t71\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg1\t111\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg2\t71\t.\t{}\t{}\t60\tPASS\tAF=0.5\n\
                 ctg2\t111\t.\t{}\t{}\t60\tPASS\tAF=0.5\n",
                ref_seq[70] as char,
                alt_of(ref_seq[70]) as char,
                ref_seq[110] as char,
                alt_of(ref_seq[110]) as char,
                ref_seq[70] as char,
                alt_of(ref_seq[70]) as char,
                ref_seq[110] as char,
                alt_of(ref_seq[110]) as char,
            ),
        )
        .unwrap();

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        for name in ["ctg1", "ctg2"] {
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name).push_tag(b"LN", contig_len);
            header.push_record(&sq);
        }
        let bam_path = dir.join("reads.bam");
        let mut alt_full = ref_seq.clone();
        alt_full[70] = alt_of(ref_seq[70]);
        alt_full[110] = alt_of(ref_seq[110]);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            for tid in 0..2i32 {
                for pos in 0..64usize {
                    let len = contig_len - pos;
                    let seq = if pos % 2 == 0 {
                        &ref_seq[pos..]
                    } else {
                        &alt_full[pos..]
                    };
                    let qual = vec![30u8; len];
                    let cigar = CigarString(vec![Cigar::Match(len as u32)]);
                    let mut rec = Record::new();
                    rec.set(b"*", Some(&cigar), seq, &qual);
                    rec.set_tid(tid);
                    rec.set_pos(pos as i64);
                    rec.set_mapq(60);
                    writer.write(&rec).unwrap();
                }
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_assign = dir.join("assign.tsv");
        let mut c = cfg();
        c.read_assignments = Some(out_assign.clone());
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.components, 2);
        assert_eq!(summary.assigned_reads, 128);

        let assign_text = std::fs::read_to_string(&out_assign).unwrap();
        let mut prim_by_contig: HashMap<String, usize> = HashMap::new();
        let rows: Vec<&str> = assign_text.lines().skip(1).collect();
        assert_eq!(rows.len(), 128);
        for line in rows {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 14);
            assert_eq!(cols[9], "1", "expected primary=1 on row: {line}");
            *prim_by_contig.entry(cols[1].to_owned()).or_insert(0) += 1;
        }
        assert_eq!(prim_by_contig.get("ctg1"), Some(&64));
        assert_eq!(prim_by_contig.get("ctg2"), Some(&64));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_paired_proper_mates_merge_and_export_distinct_molecules() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString},
            Format, Record, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_anon_paired_mol_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let len = 300usize;
        let ref_seq = vec![b'A'; len];
        let ref_path = dir.join("ref.fa");
        std::fs::write(&ref_path, format!(">ctg\n{}\n", String::from_utf8_lossy(&ref_seq))).unwrap();
        let vcf_path = dir.join("sites.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=300>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t46\t.\tA\tC\t60\tPASS\tAF=0.5\n\
             ctg\t181\t.\tA\tG\t60\tPASS\tAF=0.5\n",
        )
        .unwrap();

        let bam_path = dir.join("reads.bam");
        let mut hdr = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", len);
        hdr.push_record(&sq);
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        hdr.push_record(&hd);
        {
            let mut writer = Writer::from_path(&bam_path, &hdr, Format::Bam).unwrap();
            let qual = vec![30u8; 80];
            let cigar = CigarString(vec![Cigar::Match(80)]);
            // Write coordinate-sorted R1 reads then R2 reads, all with QNAME="*".
            for i in 0..32usize {
                let r1_pos = 10 + i;
                let r2_pos = 140 + i;
                let mut seq = vec![b'A'; 80];
                if i >= 16 {
                    seq[45 - r1_pos] = b'C';
                }
                let mut r1 = Record::new();
                r1.set(b"*", Some(&cigar), &seq, &qual);
                r1.set_tid(0);
                r1.set_pos(r1_pos as i64);
                r1.set_mtid(0);
                r1.set_mpos(r2_pos as i64);
                r1.set_paired();
                r1.set_first_in_template();
                r1.set_mapq(60);
                writer.write(&r1).unwrap();
            }
            for i in 0..32usize {
                let r1_pos = 10 + i;
                let r2_pos = 140 + i;
                let mut seq = vec![b'A'; 80];
                if i >= 16 {
                    seq[180 - r2_pos] = b'G';
                }
                let mut r2 = Record::new();
                r2.set(b"*", Some(&cigar), &seq, &qual);
                r2.set_tid(0);
                r2.set_pos(r2_pos as i64);
                r2.set_mtid(0);
                r2.set_mpos(r1_pos as i64);
                r2.set_paired();
                r2.set_last_in_template();
                r2.set_mapq(60);
                writer.write(&r2).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_assign = dir.join("assign.tsv");
        let mut c = cfg();
        c.read_assignments = Some(out_assign.clone());
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.assigned_reads, 32, "32 anonymous pairs should yield 32 molecules, not 64");

        let assign_text = std::fs::read_to_string(&out_assign).unwrap();
        let mut molecules = HashSet::new();
        let rows: Vec<&str> = assign_text.lines().skip(1).collect();
        assert_eq!(rows.len(), 32);
        for line in rows {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 14);
            assert_eq!(cols[9], "1");
            assert_eq!(cols[12], ".");
            assert!(molecules.insert(cols[13].to_owned()), "duplicate molecule ID: {line}");
        }
        assert_eq!(molecules.len(), 32);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_unpaired_same_start_exports_distinct_molecules() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString},
            Format, Record, Writer,
        };
        let dir = std::env::temp_dir().join(format!("minorcall_anon_unpaired_same_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let len = 200usize;
        let ref_seq = vec![b'A'; len];
        let ref_path = dir.join("ref.fa");
        std::fs::write(&ref_path, format!(">ctg\n{}\n", String::from_utf8_lossy(&ref_seq))).unwrap();
        let vcf_path = dir.join("sites.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=200>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t41\t.\tA\tC\t60\tPASS\tAF=0.5\n\
             ctg\t81\t.\tA\tG\t60\tPASS\tAF=0.5\n",
        )
        .unwrap();

        let bam_path = dir.join("reads.bam");
        let mut hdr = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", len);
        hdr.push_record(&sq);
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        hdr.push_record(&hd);
        {
            let mut writer = Writer::from_path(&bam_path, &hdr, Format::Bam).unwrap();
            let qual = vec![30u8; len];
            let cigar = CigarString(vec![Cigar::Match(len as u32)]);
            for i in 0..64usize {
                let mut seq = ref_seq.clone();
                if i >= 32 {
                    seq[40] = b'C';
                    seq[80] = b'G';
                }
                let mut rec = Record::new();
                rec.set(b"*", Some(&cigar), &seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let out_tsv = dir.join("hap.tsv");
        let out_assign = dir.join("assign.tsv");
        let mut c = cfg();
        c.read_assignments = Some(out_assign.clone());
        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.assigned_reads, 64);

        let assign_text = std::fs::read_to_string(&out_assign).unwrap();
        let mut molecules = HashSet::new();
        for line in assign_text.lines().skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 14);
            assert!(molecules.insert(cols[13].to_owned()), "duplicate molecule ID: {line}");
        }
        assert_eq!(molecules.len(), 64);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
