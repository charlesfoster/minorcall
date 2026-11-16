//! Local haplotype reconstruction: which haplotypes, at what frequencies, explain the alleles that
//! molecules show together.
//!
//! `minorcall haplotype` counts the patterns molecules show over a block they all span. This command
//! infers the haplotypes behind them. Within a window of at most `max_span` bp, alleles are joined
//! into components by molecules that inform both (so two alleles that no single molecule spans are
//! still linked through a third that overlaps both), and each component is fitted with a mixture of
//! haplotypes: a molecule drawn from haplotype `h` shows each allele it informs as `h` has it, except
//! with probability `error_rate` (0.01 by default). Molecules that cover only part of a
//! component count for the alleles they cover. Haplotypes are added one at a time, starting from the
//! pattern the current model explains worst, and kept only while the likelihood gain pays for them and
//! each is supported by enough molecules (`min_haplotype_molecules`, `min_haplotype_fraction`).
//!
//! The molecule is the unit (a read pair for Illumina; a single read for long reads), so the same model
//! applies to any read length; the reach of a component is set by the molecules, not assumed.
//!
//! Limits: components never cross a window, so phase beyond `max_span` is not inferred; `error_rate`
//! is one value for sequencing and library error, so an error that recurs on one background can look like a rare
//! haplotype; frequency intervals are a bootstrap over molecules and ignore uncertainty in the
//! haplotypes themselves.

use crate::haplotype::{self, HaplotypeConfig, ReadCache, Site};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

const MISSING: u8 = 2;
const BOOTSTRAP: usize = 100;
/// New-haplotype candidates compared at each step.
const CANDIDATES: usize = 64;
/// Long reads: an allele within `MASK_WINDOW` bp of a position where at least `MASK_DELETED` of the reads covering it delete the base is
/// left out. Aligners place the gap of a deletion that most reads of one haplotype carry in more than one way, which writes
/// mismatches (a split of that haplotype into near-copies) on the bases around it.
const MASK_WINDOW: i64 = 10;
const MASK_DELETED: f64 = 0.25;
/// A long-read haplotype set apart from another by fewer than this many independent events (differing sites within `EVENT_GAP` bp
/// count as one: a misalignment or read end writes several mismatches at once) must reach `NEAR_COPY_FLOOR` of the molecules; below
/// the systematic error of the platform it cannot be told from an error recurring at those sites.
const NEAR_EVENTS: usize = 3;
const EVENT_GAP: i64 = 10;
const NEAR_COPY_FLOOR: f64 = 0.02;

pub struct ReconstructConfig {
    pub reads: HaplotypeConfig,
    pub max_haplotypes: usize,
    /// Chance that a molecule shows the wrong base at an allele it informs (sequencing and library error).
    pub error_rate: f64,
    /// Also write the haplotypes left out of a join (seen in one window, or too like another to carry).
    pub keep_local: bool,
    /// Optional path to write per-read haplotype assignments.
    pub read_assignments: Option<PathBuf>,
    /// Optional path to write reconstructed haplotype sequences in FASTA format.
    pub fasta: Option<PathBuf>,
}

#[derive(Debug, Default)]
pub struct ReconstructSummary {
    pub sites: usize,
    pub unsupported: usize,
    pub conflicting: usize,
    pub components: usize,
    pub haplotypes: usize,
    pub unlinked_sites: usize,
    pub widest: i64,
    pub windows: usize,
    /// Blocks made from two or more windows, from one window, and left over from joins.
    pub chained: usize,
    pub single: usize,
    pub local: usize,
    pub rare: usize,
    pub kept_local: bool,
    /// Alleles left out because reads delete or misplace the bases around them (long reads).
    pub masked: usize,
    pub assigned_reads: usize,
    pub unassigned_reads: usize,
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
    /// Reference position of each site (empty when unknown).
    pos: Vec<i64>,
    /// Groups of site indices sharing one reference position (multi-allelic SNVs); at most one
    /// column in a group may be alternate (`1`) on a haploid haplotype.
    sibling_groups: Vec<Vec<usize>>,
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
        let total = counts.iter().sum();
        Self {
            width,
            words,
            rows,
            obs,
            alt,
            seen,
            counts,
            total,
            pos: Vec::new(),
            sibling_groups: Vec::new(),
        }
    }

    fn with_counts(&self, counts: Vec<f64>) -> Self {
        let total = counts.iter().sum();
        Self {
            width: self.width,
            words: self.words,
            rows: self.rows.clone(),
            obs: self.obs.clone(),
            alt: self.alt.clone(),
            seen: self.seen.clone(),
            counts,
            total,
            pos: self.pos.clone(),
            sibling_groups: self.sibling_groups.clone(),
        }
    }
}

#[derive(Clone)]
struct Model {
    /// Long-read fitting: an outlier component, candidates ranked by the molecules they explain, carried haplotypes kept apart.
    robust: bool,
    haps: Vec<Vec<u8>>,
    pi: Vec<f64>,
    eps: f64,
    /// For each haplotype, which seeded (carried-over) haplotype it descends from, if any.
    ids: Vec<Option<usize>>,
    /// The seeds' known alleles (2 where unknown); a haplotype that descends from a seed keeps them.
    seed_bits: Vec<Vec<u8>>,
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

/// A model prepared for scoring many patterns: haplotypes as bit masks and the log weights.
struct Scorer {
    masks: Vec<Vec<u64>>,
    ln_pi: Vec<f64>,
    ln_match: f64,
    ln_miss: f64,
}

impl Scorer {
    fn new(model: &Model, words: usize) -> Self {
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
        Self {
            masks,
            ln_pi: model.pi.iter().map(|p| p.max(1e-300).ln()).collect(),
            ln_match: (1.0 - model.eps).ln(),
            ln_miss: model.eps.ln(),
        }
    }

    /// `ln pi_h + ln P(pattern i | h)` for every haplotype.
    fn terms(&self, data: &Patterns, i: usize, out: &mut [f64]) {
        let (from, to) = (i * data.words, (i + 1) * data.words);
        let (obs, alt) = (&data.obs[from..to], &data.alt[from..to]);
        for (h, mask) in self.masks.iter().enumerate() {
            let bad: u32 = (0..data.words)
                .map(|w| ((alt[w] ^ mask[w]) & obs[w]).count_ones())
                .sum();
            out[h] = self.ln_pi[h]
                + f64::from(data.seen[i] - bad) * self.ln_match
                + f64::from(bad) * self.ln_miss;
        }
    }
}

fn log_sum_exp(terms: &[f64]) -> f64 {
    let top = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    top + terms.iter().map(|t| (t - top).exp()).sum::<f64>().ln()
}

fn total_loglik(model: &Model, data: &Patterns) -> f64 {
    let scorer = Scorer::new(model, data.words);
    let mut terms = vec![0.0; model.haps.len()];
    (0..data.rows.len())
        .map(|i| {
            scorer.terms(data, i, &mut terms);
            data.counts[i] * log_sum_exp(&terms)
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

/// Expectation-maximisation from the model's current values; returns the log-likelihood.
/// With `fixed` the haplotypes stay as they are and only the weights are refitted; `eps` is never fitted.
fn fit(model: &mut Model, data: &Patterns, fixed: bool, max_iter: usize) -> f64 {
    let (k, width) = (model.haps.len(), data.width);
    let mut previous = f64::NEG_INFINITY;
    let mut loglik = previous;
    let mut terms = vec![0.0; k];
    for _ in 0..max_iter {
        let scorer = Scorer::new(model, data.words);
        let mut weight = vec![0.0; k];
        let mut votes = vec![[0.0f64; 2]; if fixed { 0 } else { k * width }];
        loglik = 0.0;
        for i in 0..data.rows.len() {
            let count = data.counts[i];
            scorer.terms(data, i, &mut terms);
            let lse = log_sum_exp(&terms);
            loglik += count * lse;
            for h in 0..k {
                let r = count * (terms[h] - lse).exp();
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
                            votes[h * width + w * 64 + bit][usize::from((alt >> bit) & 1 == 1)] +=
                                r;
                        }
                    }
                }
            }
        }
        for h in 0..k {
            model.pi[h] = (weight[h] / data.total).max(1e-12);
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
        let norm: f64 = model.pi.iter().sum();
        model.pi.iter_mut().for_each(|p| *p /= norm);
        if (loglik - previous).abs() < 1e-3 {
            break;
        }
        previous = loglik;
    }
    loglik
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
/// Independent events by which two haplotypes differ: runs of differing sites within `EVENT_GAP` bp count once.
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
    let mut last: Option<i64> = None;
    let mut n = 0;
    for s in differing() {
        if last.is_none_or(|l| pos[s] - l > EVENT_GAP) {
            n += 1;
        }
        last = Some(pos[s]);
    }
    n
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
        let active_others: Vec<&[u8]> = others
            .iter()
            .filter(|o| {
                (0..data.width).any(|s| known[s] != MISSING && o[s] != MISSING && known[s] != o[s])
            })
            .map(Vec::as_slice)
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
                let distinguishes = active_others.iter().all(|o| {
                    (0..data.width).any(|s| {
                        r[s] != MISSING && known[s] != MISSING && o[s] != MISSING && known[s] != o[s]
                    })
                });
                if !distinguishes {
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
fn merge_pairs(model: &mut Model, loglik: &mut f64, data: &Patterns) {
    let ln_n = data.total.max(2.0).ln();
    loop {
        // Rank the pairs by the likelihood of the merged model before refitting it, and refit only
        // the most promising few.
        let mut pairs: Vec<(f64, usize, usize, Model)> = Vec::new();
        for a in 0..model.haps.len() {
            for b in a + 1..model.haps.len() {
                // Two haplotypes carried from earlier windows were told apart there; a window that cannot tell them apart
                // does not make them one.
                if model.robust && model.ids[a].is_some() && model.ids[b].is_some() {
                    continue;
                }
                let apart = hamming(&model.haps[a], &model.haps[b]);
                let mut candidate = model.clone();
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
                candidate.haps[a] = merged;
                candidate.pi[a] = model.pi[a] + model.pi[b];
                candidate.ids[a] = model.ids[a].or(model.ids[b]);
                candidate.haps.remove(b);
                candidate.pi.remove(b);
                candidate.ids.remove(b);
                let rough =
                    total_loglik(&candidate, data) + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
                pairs.push((rough, a, b, candidate));
            }
        }
        pairs.sort_by(|x, y| y.0.partial_cmp(&x.0).expect("finite"));
        let mut best: Option<(f64, Model)> = None;
        for (_, a, b, mut candidate) in pairs.into_iter().take(3) {
            let apart = hamming(&model.haps[a], &model.haps[b]);
            let ll = fit(&mut candidate, data, false, 200);
            let margin = ll + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
            if closest_pair(&candidate.haps) > 0
                && margin > 0.0
                && best.as_ref().is_none_or(|(m, _)| margin > *m)
            {
                best = Some((margin, candidate));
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

/// Grows the mixture from one haplotype while a new one pays for itself.
///
/// With `seeds` (haplotypes carried over from the neighbouring window, partly known) the fit starts
/// from them, so each keeps its identity; a seed that the data does not support is dropped.
fn reconstruct(data: &Patterns, cfg: &ReconstructConfig, seeds: &[(Vec<u8>, f64)]) -> Model {
    let mut model = if seeds.is_empty() {
        Model {
            robust: cfg.reads.long_reads,
            haps: vec![majority_haplotype(data)],
            pi: vec![1.0],
            eps: cfg.error_rate,
            ids: vec![None],
            seed_bits: Vec::new(),
        }
    } else if cfg.reads.long_reads {
        let fallback = majority_haplotype(data);
        let unseeded = reconstruct(data, cfg, &[]);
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
            ids: (0..seeds.len()).map(Some).collect(),
            seed_bits: seeds.iter().map(|s| s.0.clone()).collect(),
        }
    } else {
        let fallback = majority_haplotype(data);
        let total: f64 = seeds.iter().map(|s| s.1).sum();
        Model {
            robust: cfg.reads.long_reads,
            haps: seeds
                .iter()
                .map(|(bits, _)| complete(bits, data, &[], &fallback))
                .collect(),
            pi: seeds.iter().map(|s| s.1 / total).collect(),
            eps: cfg.error_rate,
            ids: (0..seeds.len()).map(Some).collect(),
            seed_bits: seeds.iter().map(|s| s.0.clone()).collect(),
        }
    };
    let mut loglik = fit(&mut model, data, false, 200);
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
        loglik = fit(&mut model, data, false, 200);
    }
    let ln_n = data.total.max(2.0).ln();
    while model.haps.len() < cfg.max_haplotypes {
        // Candidates: the patterns the model explains worst. A chimeric or mismapped molecule is explained worst of all but is
        // alone, so each candidate is ranked by how many molecules it would explain better than the model does.
        let scorer = Scorer::new(&model, data.words);
        let mut terms = vec![0.0; model.haps.len()];
        let mut lse = vec![0.0; data.rows.len()];
        let mut deficits: Vec<(usize, f64)> = Vec::new();
        for idx in 0..data.rows.len() {
            scorer.terms(data, idx, &mut terms);
            lse[idx] = log_sum_exp(&terms);
            if lse[idx] < 0.0 {
                deficits.push((idx, -data.counts[idx] * lse[idx]));
            }
        }
        deficits.sort_by(|a, b| b.1.partial_cmp(&a.1).expect("finite"));
        let mut best: Option<(Vec<u8>, f64, f64)> = None; // haplotype, molecules it explains better, log-likelihood gain
        for &(idx, _) in deficits
            .iter()
            .take(if cfg.reads.long_reads { CANDIDATES } else { 1 })
        {
            let row = &data.rows[idx];
            let nearest = model
                .haps
                .iter()
                .min_by_key(|h| mismatches(row, h).1)
                .expect("one haplotype at least");
            let hap = complete(
                row,
                data,
                if cfg.reads.long_reads {
                    &model.haps
                } else {
                    &[]
                },
                nearest,
            );
            let mask = hap_mask(&hap, data.words);
            let ln_share = (data.counts[idx] / data.total).clamp(0.01, 0.5).ln();
            let (mut better, mut gain) = (0.0, 0.0);
            for i in 0..data.rows.len() {
                let (from, to) = (i * data.words, (i + 1) * data.words);
                let bad: u32 = (0..data.words)
                    .map(|w| ((data.alt[from + w] ^ mask[w]) & data.obs[from..to][w]).count_ones())
                    .sum();
                let own = ln_share
                    + f64::from(data.seen[i] - bad) * scorer.ln_match
                    + f64::from(bad) * scorer.ln_miss;
                if own > lse[i] {
                    better += data.counts[i];
                    gain += data.counts[i] * (own - lse[i]);
                }
            }
            if best.as_ref().map_or(true, |b| gain > b.2) {
                best = Some((hap, better, gain));
            }
        }
        let Some((hap, better, _)) = best else {
            break;
        };
        let better = if cfg.reads.long_reads {
            better
        } else {
            data.counts[deficits[0].0]
        };
        let share = (better / data.total).clamp(0.01, 0.5);
        let mut candidate = model.clone();
        candidate.pi.iter_mut().for_each(|p| *p *= 1.0 - share);
        candidate.haps.push(hap);
        candidate.pi.push(share);
        candidate.ids.push(None);
        let candidate_loglik = fit(&mut candidate, data, false, 200);
        let distinct = closest_pair(&candidate.haps);
        let supported = candidate.pi.iter().all(|&p| {
            p * data.total >= cfg.reads.min_haplotype_molecules as f64
                && p >= cfg.reads.min_haplotype_fraction
        });
        // A haplotype costs its weight and the alleles that set it apart from its nearest relative.
        let price = 0.5 * (1 + distinct) as f64 * ln_n;
        let near_copy = cfg.reads.long_reads && {
            let new = candidate.haps.last().expect("the new haplotype");
            let apart = candidate.haps[..candidate.haps.len() - 1]
                .iter()
                .map(|h| events(new, h, &data.pos))
                .min()
                .unwrap_or(usize::MAX);
            apart < NEAR_EVENTS && candidate.pi.last().is_some_and(|&p| p < NEAR_COPY_FLOOR)
        };
        if distinct == 0 || near_copy || !supported || candidate_loglik - loglik <= price {
            break;
        }
        model = candidate;
        loglik = candidate_loglik;
    }
    merge_pairs(&mut model, &mut loglik, data);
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
    if !model.robust || model.haps.len() <= 1 || data.total <= 0.0 {
        return model.pi.clone();
    }
    let k = model.haps.len();
    let scorer = Scorer::new(model, data.words);
    let mut terms = vec![0.0; k];
    let mut weight = vec![0.0; k];
    for i in 0..data.rows.len() {
        let count = data.counts[i];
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
fn frequency_intervals(model: &Model, data: &Patterns, seed: u64) -> Vec<(f64, f64)> {
    let mut rng = XorShift(seed | 1);
    let mut draws: Vec<Vec<f64>> = vec![Vec::with_capacity(BOOTSTRAP); model.haps.len()];
    for _ in 0..BOOTSTRAP {
        let counts: Vec<f64> = data.counts.iter().map(|&c| rng.poisson(c)).collect();
        let total: f64 = counts.iter().sum();
        if total < 1.0 {
            continue;
        }
        let sample = data.with_counts(counts);
        let mut replicate = model.clone();
        fit(&mut replicate, &sample, true, 60);
        let pi = site_weighted_pi(&replicate, &sample);
        for (h, p) in pi.iter().enumerate() {
            draws[h].push(*p);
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

struct ChainHap {
    bits: Vec<u8>,
    freq: f64,
    lo: f64,
    hi: f64,
    /// The window component and haplotype that contributed it last.
    origin: (usize, usize),
}

/// Haplotypes joined across overlapping windows.
struct Chain {
    contig: String,
    sites: Vec<usize>,
    haps: Vec<ChainHap>,
    weight: f64,
    windows: usize,
}

/// The chain, if any, that a window component continues: it must share at least three alleles, hold
/// every one of the component's alleles up to the chain's end, and reach beyond it.
fn continues(chains: &[Chain], sites: &[usize], contig: &str) -> Option<usize> {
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
        if shared >= 3 && inside_only && best.is_none_or(|(_, n)| shared > n) {
            best = Some((c, shared));
        }
    }
    best.map(|b| b.0)
}

/// Adds the alleles a fitted window component reaches beyond a chain to the haplotypes that descend
/// from the chain's. Chain haplotypes the window dropped or merged, and haplotypes new to the window,
/// go to `residual` as the window component's own.
fn absorb(
    chain: &mut Chain,
    index: usize,
    f: &Fitted,
    ids: &[Option<usize>],
    residual: &mut Vec<(usize, usize)>,
) {
    let last = *chain.sites.last().expect("a chain has sites");
    let fresh: Vec<usize> = (0..f.sites.len())
        .filter(|&fi| f.sites[fi] > last)
        .collect();
    let w = chain.weight + f.total;
    let mut kept: Vec<ChainHap> = Vec::new();
    for (a, mut hap) in std::mem::take(&mut chain.haps).into_iter().enumerate() {
        match ids.iter().position(|&id| id == Some(a)) {
            Some(h) => {
                hap.bits.extend(fresh.iter().map(|&fi| f.haps[h][fi]));
                hap.freq = (hap.freq * chain.weight + f.freq[h] * f.total) / w;
                hap.lo = (hap.lo * chain.weight + f.ci[h].0 * f.total) / w;
                hap.hi = (hap.hi * chain.weight + f.ci[h].1 * f.total) / w;
                hap.origin = (index, h);
                kept.push(hap);
            }
            None => residual.push(hap.origin),
        }
    }
    for (h, id) in ids.iter().enumerate() {
        if id.is_none() {
            residual.push((index, h));
        }
    }
    chain.haps = kept;
    chain.sites.extend(fresh.iter().map(|&fi| f.sites[fi]));
    chain.weight = w;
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

struct Block {
    contig: String,
    sites: Vec<usize>,
    /// Pattern, frequency, interval.
    rows: Vec<(Vec<u8>, f64, f64, f64)>,
    total: f64,
}

const COALESCE_GAP: usize = 100;
const ASSIGN_MIN_POSTERIOR: f64 = 0.80;
const ASSIGN_MIN_MARGIN: f64 = 0.20;

/// Mask long-read sites within `MASK_WINDOW` bp of any reference position where at least
/// `MASK_DELETED` of covering reads delete the base (requiring at least 10 covering reads).
fn mask_deleted_sites(
    bam: &mut bam::IndexedReader,
    sites: &mut Vec<Site>,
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
        let mut deleted_pos = Vec::new();
        for (lo, hi) in coalesced {
            bam.fetch((tid, lo as i64, (hi + 1) as i64))?;
            let mut counts = vec![(0u32, 0u32); hi - lo + 1];
            for result in bam.records() {
                let record = result?;
                let flags = record.flags();
                if flags & 0x904 != 0
                    || record.mapq() < reads.min_mapq
                    || (reads.exclude_duplicates && flags & 0x400 != 0)
                {
                    continue;
                }
                let mut pos = record.pos().max(0) as usize;
                for op in record.cigar().iter() {
                    match *op {
                        Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                            let op_len = n as usize;
                            let start = pos.max(lo);
                            let end = (pos + op_len).min(hi + 1);
                            if start < end {
                                for c in &mut counts[start - lo..end - lo] {
                                    c.1 += 1;
                                }
                            }
                            pos += op_len;
                            if pos > hi {
                                break;
                            }
                        }
                        Cigar::Del(n) => {
                            let op_len = n as usize;
                            let start = pos.max(lo);
                            let end = (pos + op_len).min(hi + 1);
                            if start < end {
                                for c in &mut counts[start - lo..end - lo] {
                                    c.0 += 1;
                                    c.1 += 1;
                                }
                            }
                            pos += op_len;
                            if pos > hi {
                                break;
                            }
                        }
                        Cigar::RefSkip(n) => {
                            pos += n as usize;
                            if pos > hi {
                                break;
                            }
                        }
                        _ => {}
                    }
                }
            }
            for (offset, (d, n)) in counts.into_iter().enumerate() {
                if n >= 10 && (d as f32 / n as f32) >= MASK_DELETED as f32 {
                    deleted_pos.push(lo + offset);
                }
            }
        }
        if !deleted_pos.is_empty() {
            masked_by_tid.insert(tid, deleted_pos);
        }
    }
    let before = sites.len();
    sites.retain(|s| {
        let Some(tid) = header.tid(s.contig.as_bytes()) else {
            return true;
        };
        let Some(deleted) = masked_by_tid.get(&tid) else {
            return true;
        };
        let contig_len = header.target_len(tid).unwrap_or(0) as usize;
        if contig_len == 0 {
            return true;
        }
        let lo = (s.pos0 - MASK_WINDOW).max(0) as usize;
        let hi = ((s.pos0 + MASK_WINDOW).max(0) as usize).min(contig_len - 1);
        if lo > hi {
            return true;
        }
        let idx = deleted.partition_point(|&p| p < lo);
        !(idx < deleted.len() && deleted[idx] <= hi)
    });
    Ok(before - sites.len())
}

/// Scores every molecule overlapping each reconstructed block against its haplotypes and writes
/// confident assignments (posterior >= 0.80, margin >= 0.20, and strictly better likelihood than
/// the runner-up) or `unassigned`.
fn write_read_assignments(
    bam: &mut bam::IndexedReader,
    reference: &HashMap<String, Vec<u8>>,
    primers: &crate::reference::Intervals,
    sites: &[Site],
    blocks: &[Block],
    cfg: &ReconstructConfig,
    path: &Path,
    summary: &mut ReconstructSummary,
) -> Result<()> {
    let header = bam.header().clone();
    let eps = cfg.error_rate.clamp(1e-12, 1.0 - 1e-12);
    let ln_match = (1.0 - eps).ln();
    let ln_miss = eps.ln();
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("creating {}", path.display()))?,
    );
    writeln!(
        out,
        "read\tcontig\tblock\thaplotype\tassignment\tposterior\tmargin\tinformative_sites\tmismatches"
    )?;
    let mut cached_contig: Option<(String, Vec<u8>)> = None;
    for (block_idx, block) in blocks.iter().enumerate() {
        let b_num = block_idx + 1;
        let Some(tid) = header.tid(block.contig.as_bytes()) else {
            bail!("VCF contig {} is absent from the BAM", block.contig);
        };
        let seq = match &cached_contig {
            Some((name, seq)) if name == &block.contig => seq,
            _ => {
                let upper = reference[&block.contig].to_ascii_uppercase();
                cached_contig = Some((block.contig.clone(), upper));
                &cached_contig.as_ref().expect("just set").1
            }
        };
        let block_sites: Vec<Site> = block.sites.iter().map(|&s| sites[s].clone()).collect();
        let lo = block_sites[0].pos0.max(0);
        let hi = block_sites
            .iter()
            .map(|s| s.pos0 + s.reference.len() as i64 + 1)
            .max()
            .unwrap_or(lo + 1);
        bam.fetch((tid, lo, hi))?;
        let mut molecules: Vec<(String, Vec<u8>)> = Vec::new();
        let mut by_name: HashMap<String, usize> = HashMap::new();
        let mut states = vec![haplotype::NA; block_sites.len()];
        for result in bam.records() {
            let rec = result?;
            if crate::bam_io::is_unusable(&rec, cfg.reads.min_mapq, cfg.reads.exclude_duplicates) {
                continue;
            }
            states.fill(haplotype::NA);
            haplotype::read_states(&rec, &block_sites, seq, &cfg.reads, primers, &mut states);
            if states
                .iter()
                .all(|&s| s != haplotype::REF && s != haplotype::ALT)
            {
                continue;
            }
            let name = String::from_utf8_lossy(rec.qname()).into_owned();
            let entry = if let Some(&idx) = by_name.get(&name) {
                &mut molecules[idx].1
            } else {
                let idx = molecules.len();
                by_name.insert(name.clone(), idx);
                molecules.push((name, vec![haplotype::NA; block_sites.len()]));
                &mut molecules[idx].1
            };
            for (slot, &s) in entry.iter_mut().zip(&states) {
                *slot = match (*slot, s) {
                    (x, haplotype::NA) => x,
                    (haplotype::NA, y) => y,
                    (x, y) if x == y => x,
                    _ => haplotype::CONFLICT,
                };
            }
        }
        let k = block.rows.len();
        let mut ln_lik = vec![0.0; k];
        let mut terms = vec![0.0; k];
        let mut mismatches = vec![0usize; k];
        for (read_name, mol_states) in molecules {
            let informative = mol_states
                .iter()
                .filter(|&&s| s == haplotype::REF || s == haplotype::ALT)
                .count();
            if informative == 0 {
                continue;
            }
            for (h, (bits, freq, _, _)) in block.rows.iter().enumerate() {
                let mut mm = 0usize;
                for (&ms, &hb) in mol_states.iter().zip(bits) {
                    let allele = match ms {
                        haplotype::REF => 0,
                        haplotype::ALT => 1,
                        _ => continue,
                    };
                    if allele != hb {
                        mm += 1;
                    }
                }
                mismatches[h] = mm;
                let matches = informative - mm;
                let ll = matches as f64 * ln_match + mm as f64 * ln_miss;
                ln_lik[h] = ll;
                terms[h] = freq.max(1e-300).ln() + ll;
            }
            let lse = log_sum_exp(&terms);
            let mut order: Vec<usize> = (0..k).collect();
            order.sort_by(|&a, &b| terms[b].partial_cmp(&terms[a]).expect("finite"));
            let h1 = order[0];
            let p1 = (terms[h1] - lse).exp();
            let (margin, like_better) = if k > 1 {
                let h2 = order[1];
                let p2 = (terms[h2] - lse).exp();
                (p1 - p2, ln_lik[h1] > ln_lik[h2] + 1e-12)
            } else {
                (1.0, true)
            };
            if like_better && p1 >= ASSIGN_MIN_POSTERIOR && margin >= ASSIGN_MIN_MARGIN {
                summary.assigned_reads += 1;
                writeln!(
                    out,
                    "{read_name}\t{}\t{b_num}\tH{}\tb{b_num}/H{}\t{p1:.6}\t{margin:.6}\t{informative}\t{}",
                    block.contig,
                    h1 + 1,
                    h1 + 1,
                    mismatches[h1],
                )?;
            } else {
                summary.unassigned_reads += 1;
                writeln!(
                    out,
                    "{read_name}\t{}\t{b_num}\tunassigned\tunassigned\t{p1:.6}\t{margin:.6}\t{informative}\t{}",
                    block.contig,
                    mismatches[h1],
                )?;
            }
        }
    }
    out.flush()?;
    Ok(())
}

/// Writes reconstructed haplotype sequences over each block's genomic span in FASTA format.
fn write_haplotype_fasta(
    reference: &HashMap<String, Vec<u8>>,
    sites: &[Site],
    blocks: &[Block],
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
            bail!("VCF contig {} is absent from the reference FASTA", block.contig);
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
            let rank_num = rank + 1;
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
                    let start = p + 1 - start0;
                    let end = (p + s.reference.len() - start0).min(seq.len());
                    if start < end {
                        edits.push((start, end, Vec::new()));
                    }
                } else if s.reference.len() == 1 && s.alt.len() > 1 {
                    let at = p + 1 - start0;
                    if at <= seq.len() {
                        edits.push((at, at, s.alt[1..].to_ascii_uppercase()));
                    }
                }
            }
            edits.sort_by_key(|e| (e.0, e.1));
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
            writeln!(
                out,
                ">b{block_num}_H{rank_num} contig={} span={first}..{last} frequency={freq:.6} ci={lo:.6}..{hi:.6} molecules={mol} informative_molecules={inf} n_sites={n_sites}",
                block.contig
            )?;
            for chunk in seq.chunks(80) {
                out.write_all(chunk)?;
                writeln!(out)?;
            }
        }
    }
    out.flush()?;
    Ok(())
}

pub fn run(
    reference_path: &Path,
    bam_path: &Path,
    vcf_path: &Path,
    output: &Path,
    cfg: &ReconstructConfig,
) -> Result<ReconstructSummary> {
    let (_, reference) = crate::reference::read_fasta(reference_path)?;
    let primers = match &cfg.reads.primers {
        Some(path) => crate::reference::Intervals::read(path, &reference)?,
        None => crate::reference::Intervals::default(),
    };
    let mut hap_summary = haplotype::HaplotypeSummary::default();
    let mut sites = haplotype::load_sites(vcf_path, &reference, &mut hap_summary, true)?;
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening {}", bam_path.display()))?;
    let header = bam.header().clone();
    let masked = if cfg.reads.long_reads {
        mask_deleted_sites(&mut bam, &mut sites, &cfg.reads)?
    } else {
        0
    };
    let mut summary = ReconstructSummary {
        masked,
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
    let mut cache: Option<ReadCache> = None;
    let mut fitted: Vec<Fitted> = Vec::new();
    let mut chains: Vec<Chain> = Vec::new();
    let mut residual: Vec<(usize, usize)> = Vec::new();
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
                &mut bam, tid, &reference, &sites, i, &cfg.reads, &primers, max_ref,
            )?);
        }
        let cache_ref = cache.as_ref().expect("cache built above");
        let (j, lo, hi) = haplotype::window_bounds(&sites, i, cfg.reads.max_span);
        summary.windows += 1;
        let mut distinct: HashMap<Vec<u8>, usize> = HashMap::new();
        for state in haplotype::window_molecules(cache_ref, i, j, lo, hi).into_values() {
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
        for component in components(&molecules, j + 1 - i, cfg.reads.min_molecules) {
            if component.members.len() < 2 {
                continue;
            }
            // The component's own patterns: molecules that inform at least one of its alleles.
            let mut merged: HashMap<Vec<u8>, usize> = HashMap::new();
            for (row, count) in &molecules {
                let sub: Vec<u8> = component.members.iter().map(|&s| row[s]).collect();
                if sub.iter().any(|&s| s != MISSING) {
                    *merged.entry(sub).or_insert(0) += count;
                }
            }
            let mut rows: Vec<(Vec<u8>, usize)> = merged.into_iter().collect();
            rows.sort();
            let counts = rows.iter().map(|(_, c)| *c as f64).collect();
            let mut data = Patterns::new(
                component.members.len(),
                rows.into_iter().map(|(r, _)| r).collect(),
                counts,
            );
            let component_sites: Vec<usize> = component.members.iter().map(|&s| i + s).collect();
            data.pos = component_sites.iter().map(|&s| sites[s].pos0).collect();
            let mut sib_k = 0usize;
            while sib_k < component_sites.len() {
                let pos0 = sites[component_sites[sib_k]].pos0;
                let mut sib_end = sib_k + 1;
                while sib_end < component_sites.len() && sites[component_sites[sib_end]].pos0 == pos0 {
                    sib_end += 1;
                }
                if sib_end - sib_k >= 2 {
                    let group: Vec<usize> = (sib_k..sib_end)
                        .filter(|&s| !sites[component_sites[s]].siblings.is_empty())
                        .collect();
                    if group.len() >= 2 {
                        data.sibling_groups.push(group);
                    }
                }
                sib_k = sib_end;
            }
            let chain = continues(&chains, &component_sites, &contig);
            if let Some(c) = chain {
                if component_sites
                    .iter()
                    .all(|s| chains[c].sites.binary_search(s).is_ok())
                {
                    continue; // nothing beyond the chain
                }
            }
            // A haplotype's identity is carried forward only if the window can tell it from the
            // others: of two that agree over the overlap, the rarer is left to be found again.
            let carried: Vec<usize> = chain.map_or_else(Vec::new, |c| {
                let overlap: Vec<usize> = component_sites
                    .iter()
                    .filter_map(|s| chains[c].sites.binary_search(s).ok())
                    .collect();
                let haps = &chains[c].haps;
                let mut order: Vec<usize> = (0..haps.len()).collect();
                order.sort_by(|&a, &b| haps[b].freq.partial_cmp(&haps[a].freq).expect("finite"));
                let mut kept: Vec<usize> = Vec::new();
                for a in order {
                    // A rare haplotype must stand further apart: near-copies of a major one are
                    // usually its errors or recombinants, and carrying them swaps identities.
                    let apart = if haps[a].freq >= 0.05 {
                        2
                    } else {
                        (overlap.len() / 2).clamp(2, 5)
                    };
                    let distinct = kept.iter().all(|&k| {
                        overlap
                            .iter()
                            .filter(|&&ci| haps[a].bits[ci] != haps[k].bits[ci])
                            .count()
                            >= apart
                    });
                    if haps[a].freq >= 0.05 && !distinct {
                        // Two major haplotypes the window cannot tell apart: no join is safe.
                        return Vec::new();
                    }
                    if haps[a].freq >= cfg.reads.min_haplotype_fraction && distinct {
                        kept.push(a);
                    }
                }
                kept.sort_unstable();
                kept
            });
            let chain = chain.filter(|_| !carried.is_empty());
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
                                    .map_or(MISSING, |ci| chains[c].haps[a].bits[ci])
                            })
                            .collect();
                        (bits, chains[c].haps[a].freq)
                    })
                    .collect()
            });
            let model = reconstruct(&data, cfg, &seeds);
            let ids: Vec<Option<usize>> =
                model.ids.iter().map(|id| id.map(|j| carried[j])).collect();
            let intervals =
                frequency_intervals(&model, &data, 0x9E37_79B9_7F4A_7C15 ^ (i as u64) << 8);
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
                    absorb(&mut chains[c], index, &fitted[index], &ids, &mut residual);
                }
                None => {
                    let f = &fitted[index];
                    chains.push(Chain {
                        contig: f.contig.clone(),
                        sites: f.sites.clone(),
                        haps: (0..f.haps.len())
                            .map(|h| ChainHap {
                                bits: f.haps[h].clone(),
                                freq: f.freq[h],
                                lo: f.ci[h].0,
                                hi: f.ci[h].1,
                                origin: (index, h),
                            })
                            .collect(),
                        weight: f.total,
                        windows: 1,
                    });
                }
            }
        }
        i = next_start(&sites, i, j, cfg.reads.max_span);
    }
    let mut blocks: Vec<Block> = Vec::new();
    for chain in chains {
        if chain.windows >= 2 {
            summary.chained += 1;
        } else {
            summary.single += 1;
        }
        blocks.push(Block {
            contig: chain.contig,
            sites: chain.sites,
            total: chain.weight / chain.windows as f64,
            rows: chain
                .haps
                .into_iter()
                .map(|h| (h.bits, h.freq, h.lo, h.hi))
                .collect(),
        });
    }
    for rare in chain_rare(&residual, &fitted) {
        // One seen in a single window below 5% is the least reliable output.
        if rare.windows < 2 && rare.freq < 0.05 {
            summary.local += 1;
            if !cfg.keep_local {
                continue;
            }
        } else if rare.windows >= 2 {
            summary.rare += 1;
        } else {
            summary.single += 1;
        }
        blocks.push(Block {
            contig: rare.contig,
            sites: rare.sites,
            total: rare.weight / rare.windows as f64,
            rows: vec![(rare.bits, rare.freq, rare.lo, rare.hi)],
        });
    }
    blocks.sort_by(|a, b| (a.sites[0], a.sites.len()).cmp(&(b.sites[0], b.sites.len())));
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(output).with_context(|| format!("creating {}", output.display()))?,
    );
    writeln!(
        out,
        "block\tcontig\tfirst_pos\tlast_pos\tn_sites\tsites\thaplotype\tpattern\tmolecules\tinformative_molecules\tfrequency\tci_low\tci_high"
    )?;
    let mut linked = vec![false; sites.len()];
    for (n, block) in blocks.iter_mut().enumerate() {
        block
            .rows
            .sort_by(|a, b| b.1.partial_cmp(&a.1).expect("finite"));
        let members: Vec<Site> = block.sites.iter().map(|&s| sites[s].clone()).collect();
        let label = haplotype::block_label(&members);
        let (first, last) = (members[0].pos0 + 1, members[members.len() - 1].pos0 + 1);
        summary.widest = summary.widest.max(last - first + 1);
        for &s in &block.sites {
            linked[s] = true;
        }
        summary.components += 1;
        for (rank, (bits, freq, lo, hi)) in block.rows.iter().enumerate() {
            let pattern: String = bits
                .iter()
                .map(|&b| if b == 1 { '1' } else { '0' })
                .collect();
            writeln!(
                out,
                "{}\t{}\t{first}\t{last}\t{}\t{label}\tH{}\t{pattern}\t{}\t{}\t{freq:.6}\t{lo:.6}\t{hi:.6}",
                n + 1,
                block.contig,
                members.len(),
                rank + 1,
                (freq * block.total).round() as usize,
                block.total.round() as usize,
            )?;
            summary.haplotypes += 1;
        }
    }
    summary.unlinked_sites = linked.iter().filter(|&&l| !l).count();
    out.flush()?;
    if let Some(assign_path) = &cfg.read_assignments {
        write_read_assignments(
            &mut bam,
            &reference,
            &primers,
            &sites,
            &blocks,
            cfg,
            assign_path,
            &mut summary,
        )?;
    }
    if let Some(fasta_path) = &cfg.fasta {
        write_haplotype_fasta(&reference, &sites, &blocks, fasta_path)?;
    }
    Ok(summary)
}

pub fn render_summary(s: &ReconstructSummary) -> String {
    let mut notes = Vec::new();
    if s.unsupported > 0 {
        notes.push(format!("{} unsupported types", s.unsupported));
    }
    if s.conflicting > 0 {
        notes.push(format!("{} overlapping indels skipped", s.conflicting));
    }
    if s.masked > 0 {
        notes.push(format!("{} beside heavily deleted bases left out", s.masked));
    }
    let excluded = if notes.is_empty() {
        String::new()
    } else {
        format!(" ({})", notes.join(", "))
    };
    let reads_line = if s.assigned_reads + s.unassigned_reads > 0 {
        format!(
            "  Reads assigned: {} ({} unassigned)\n",
            s.assigned_reads, s.unassigned_reads
        )
    } else {
        String::new()
    };
    format!(
        "  Alleles read: {}{excluded}; {} linked into {} blocks (widest {} bp), {} unlinked\n  Blocks: {} joined from several windows, {} from one window, {} of rare haplotypes followed across windows; {} rare haplotypes below 5% seen in one window only{}\n  Haplotypes reconstructed: {}\n{reads_line}  i Joins stop where two major haplotypes agree over a stretch longer than a fragment; haplotypes rarer\n    than the error rate of the alleles they combine cannot be told from errors (--error-rate).\n",
        s.sites,
        s.sites - s.unlinked_sites,
        s.components,
        s.widest,
        s.unlinked_sites,
        s.chained,
        s.single,
        s.rare,
        s.local,
        if s.local > 0 && !s.kept_local { " (--keep-local writes them)" } else { "" },
        s.haplotypes
    )
}

#[cfg(test)]
mod tests {
    use super::*;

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
                .map(|s| if (from..to).contains(&s) { hap[s] } else { MISSING })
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
            for h in 0..5 {
                if rng.next() < 0.35 {
                    haps[h][s] = 1;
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
                    .map(|s| if s >= start && s < end { haps[h][s] } else { MISSING })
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
        assert_eq!(unseeded.haps.len(), 5, "unseeded lost a hap: {}", unseeded.haps.len());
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
        assert_eq!(seeded.haps.len(), 5, "seeded lost a hap: {}", seeded.haps.len());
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
            ids: vec![None, None],
            seed_bits: Vec::new(),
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
        let d = data(&[
            (&[0, 0, 0, 0, 0, 0], 10_000.0),
            (&[0, 1, 1, 1, 1, 1], 1.0),
        ]);
        let mut model = Model {
            robust: true,
            haps: vec![vec![0, 0, 0, 0, 0, 0], vec![0, 1, 1, 1, 1, 1]],
            pi: vec![0.9999, 0.0001],
            eps: 0.01,
            ids: vec![None, None],
            seed_bits: Vec::new(),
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
        c.reads.min_haplotype_fraction = 0.005;

        let n_sites = 250usize;
        let mut rng = XorShift(2026);
        let mut haps = vec![vec![0u8; n_sites]; 5];
        for s in 0..n_sites {
            for h in 0..4 {
                if rng.next() < 0.35 {
                    haps[h][s] = 1;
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
                        if rng.next() < 0.01 { b ^ 1 } else { b }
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
        let windows = [(0usize, 125usize), (63usize, 188usize), (125usize, 250usize)];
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
                    assert!(distinct, "lost haplotype {a} at overlap of window {w_lo}..{w_hi}");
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
            assert_eq!(m.haps.len(), 5, "window {w_lo}..{w_hi} got {} haps", m.haps.len());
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
            chain_haps.iter().any(|(bits, _)| hamming(bits, &haps[4]) <= 2),
            "chained haplotypes missed h4"
        );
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
                    let cigar = CigarString(vec![Cigar::Match(35), Cigar::Del(1), Cigar::Match(264)]);
                    writer.write(&make_rec(&format!("h1_{idx:02}"), 0, &seq, cigar)).unwrap();
                } else {
                    let cigar = CigarString(vec![Cigar::Match(300)]);
                    writer.write(&make_rec(&format!("h1_{idx:02}"), 0, &seq, cigar)).unwrap();
                }
            }
            // 30 H2 reads spanning 0..300 (ALT at 80 and 240; REF at 150)
            for idx in 0..30usize {
                let mut seq = ref_seq.clone();
                seq[80] = alt_base(ref_seq[80]);
                seq[240] = alt_base(ref_seq[240]);
                if idx < 15 {
                    seq.remove(35);
                    let cigar = CigarString(vec![Cigar::Match(35), Cigar::Del(1), Cigar::Match(264)]);
                    writer.write(&make_rec(&format!("h2_{idx:02}"), 0, &seq, cigar)).unwrap();
                } else {
                    let cigar = CigarString(vec![Cigar::Match(300)]);
                    writer.write(&make_rec(&format!("h2_{idx:02}"), 0, &seq, cigar)).unwrap();
                }
            }
            // 2 ambiguous reads covering only pos 120..200 (only shared site 150 where H1 == H2 == REF)
            for idx in 0..2usize {
                let seq = ref_seq[120..200].to_vec();
                let cigar = CigarString(vec![Cigar::Match(80)]);
                writer.write(&make_rec(&format!("ambig_{idx}"), 120, &seq, cigar)).unwrap();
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

        let summary = run(&ref_path, &bam_path, &vcf_path, &out_tsv, &c).unwrap();
        assert_eq!(summary.masked, 1, "expected pos 31 near deletion at 36 to be masked");
        assert_eq!(summary.sites, 3);
        assert_eq!(summary.haplotypes, 2);
        assert_eq!(summary.assigned_reads, 100, "all 70 H1 + 30 H2 full reads assigned");
        assert_eq!(summary.unassigned_reads, 2, "ambiguous reads must stay unassigned");

        let table = std::fs::read_to_string(&out_tsv).unwrap();
        let rows: Vec<&str> = table.lines().skip(1).collect();
        assert_eq!(rows.len(), 2);
        assert!(rows[0].contains("\tH1\t000\t"));
        assert!(rows[1].contains("\tH2\t101\t"));

        let assign = std::fs::read_to_string(&assign_tsv).unwrap();
        let a_lines: Vec<&str> = assign.lines().collect();
        assert_eq!(
            a_lines[0],
            "read\tcontig\tblock\thaplotype\tassignment\tposterior\tmargin\tinformative_sites\tmismatches"
        );
        assert_eq!(a_lines.len(), 103);
        assert!(a_lines.iter().any(|l| l.starts_with("h1_00\tctg\t1\tH1\tb1/H1\t")));
        assert!(a_lines.iter().any(|l| l.starts_with("h2_00\tctg\t1\tH2\tb1/H2\t")));
        assert!(a_lines.iter().any(|l| l.starts_with("ambig_0\tctg\t1\tunassigned\tunassigned\t")));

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
            ids: vec![None, None],
            seed_bits: Vec::new(),
        };
        let mut ll = total_loglik(&model, &md);
        merge_pairs(&mut model, &mut ll, &md);
        assert_eq!(model.haps.len(), 1);
        assert_eq!(model.haps[0], vec![1, 0, 0]);

        // complete() fallback must not activate a second sibling when the first is already known.
        let completed = complete(&[1, MISSING, 0], &md, &[], &[0, 1, 0]);
        assert_eq!(completed, vec![1, 0, 0]);
    }
}
