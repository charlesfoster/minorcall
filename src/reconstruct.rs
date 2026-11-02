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
use std::path::Path;

const MISSING: u8 = 2;
const BOOTSTRAP: usize = 100;

pub struct ReconstructConfig {
    pub reads: HaplotypeConfig,
    pub max_haplotypes: usize,
    /// Chance that a molecule shows the wrong base at an allele it informs (sequencing and library error).
    pub error_rate: f64,
}

#[derive(Debug, Default)]
pub struct ReconstructSummary {
    pub sites: usize,
    pub components: usize,
    pub haplotypes: usize,
    pub unlinked_sites: usize,
    pub widest: i64,
    pub windows: usize,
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
        Self { width, words, rows, obs, alt, seen, counts, total }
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
        }
    }
}

#[derive(Clone)]
struct Model {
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
            let bad: u32 = (0..data.words).map(|w| ((alt[w] ^ mask[w]) & obs[w]).count_ones()).sum();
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
                        let (mut seen, alt) = (data.obs[i * data.words + w], data.alt[i * data.words + w]);
                        while seen != 0 {
                            let bit = seen.trailing_zeros() as usize;
                            seen &= seen - 1;
                            votes[h * width + w * 64 + bit][usize::from((alt >> bit) & 1 == 1)] += r;
                        }
                    }
                }
            }
        }
        for h in 0..k {
            model.pi[h] = (weight[h] / data.total).max(1e-12);
            if !fixed {
                let locked = model.ids[h].map(|j| model.seed_bits[j].clone());
                for (s, (bit, &[w0, w1])) in model.haps[h].iter_mut().zip(&votes[h * width..(h + 1) * width]).enumerate() {
                    match locked.as_ref().map(|l| l[s]) {
                        Some(known) if known != MISSING => *bit = known,
                        _ if w1 > w0 => *bit = 1,
                        _ if w0 > w1 => *bit = 0,
                        _ => {}
                    }
                }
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
    (0..data.width)
        .map(|s| {
            let (mut w0, mut w1) = (0.0, 0.0);
            for (row, &c) in data.rows.iter().zip(&data.counts) {
                match row[s] {
                    0 => w0 += c,
                    1 => w1 += c,
                    _ => {}
                }
            }
            u8::from(w1 > w0)
        })
        .collect()
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// Smallest pairwise difference among the haplotypes (0 if two are identical).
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
fn complete(row: &[u8], data: &Patterns, fallback: &[u8]) -> Vec<u8> {
    let mut known: Vec<u8> = row.to_vec();
    loop {
        let informed = known.iter().filter(|&&s| s != MISSING).count();
        let need = informed.min(3);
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
                for (s, &x) in r.iter().enumerate() {
                    if x != MISSING && known[s] == MISSING {
                        votes[s][usize::from(x)] += count;
                    }
                }
            }
        }
        let mut grew = false;
        for (s, v) in votes.iter().enumerate() {
            if known[s] == MISSING && v[0] + v[1] > 0.0 {
                known[s] = u8::from(v[1] > v[0]);
                grew = true;
            }
        }
        if !grew {
            break;
        }
    }
    known.iter().zip(fallback).map(|(&k, &f)| if k == MISSING { f } else { k }).collect()
}

/// Merges two haplotypes into one (alternate wherever either has it) while the loss in likelihood is
/// less than what keeping them apart is worth: a split of one real haplotype, which happens when few
/// molecules span both halves, fits worse than the whole.
fn merge_pairs(model: &mut Model, loglik: &mut f64, data: &Patterns) {
    let ln_n = data.total.max(2.0).ln();
    loop {
        // Rank the pairs by the likelihood of the merged model before refitting it, and refit only
        // the most promising few.
        let mut pairs: Vec<(f64, usize, usize, Model)> = Vec::new();
        for a in 0..model.haps.len() {
            for b in a + 1..model.haps.len() {
                let apart = hamming(&model.haps[a], &model.haps[b]);
                let mut candidate = model.clone();
                let merged: Vec<u8> = model.haps[a].iter().zip(&model.haps[b]).map(|(x, y)| x | y).collect();
                candidate.haps[a] = merged;
                candidate.pi[a] = model.pi[a] + model.pi[b];
                candidate.ids[a] = model.ids[a].or(model.ids[b]);
                candidate.haps.remove(b);
                candidate.pi.remove(b);
                candidate.ids.remove(b);
                let rough = total_loglik(&candidate, data) + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
                pairs.push((rough, a, b, candidate));
            }
        }
        pairs.sort_by(|x, y| y.0.partial_cmp(&x.0).expect("finite"));
        let mut best: Option<(f64, Model)> = None;
        for (_, a, b, mut candidate) in pairs.into_iter().take(3) {
            let apart = hamming(&model.haps[a], &model.haps[b]);
            let ll = fit(&mut candidate, data, false, 200);
            let margin = ll + 0.5 * (1 + apart) as f64 * ln_n - *loglik;
            if closest_pair(&candidate.haps) > 0 && margin > 0.0 && best.as_ref().is_none_or(|(m, _)| margin > *m) {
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
        Model { haps: vec![majority_haplotype(data)], pi: vec![1.0], eps: cfg.error_rate, ids: vec![None], seed_bits: Vec::new() }
    } else {
        let fallback = majority_haplotype(data);
        let total: f64 = seeds.iter().map(|s| s.1).sum();
        Model {
            haps: seeds.iter().map(|(bits, _)| complete(bits, data, &fallback)).collect(),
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
        // The pattern the model explains worst, in total.
        let mut worst = (0usize, 0.0f64);
        let scorer = Scorer::new(&model, data.words);
        let mut terms = vec![0.0; model.haps.len()];
        for idx in 0..data.rows.len() {
            scorer.terms(data, idx, &mut terms);
            let deficit = -data.counts[idx] * log_sum_exp(&terms);
            if deficit > worst.1 {
                worst = (idx, deficit);
            }
        }
        let row = &data.rows[worst.0];
        let nearest = model
            .haps
            .iter()
            .min_by_key(|h| mismatches(row, h).1)
            .expect("one haplotype at least");
        let hap = complete(row, data, nearest);
        let share = (data.counts[worst.0] / data.total).clamp(0.01, 0.5);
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
        if distinct == 0 || !supported || candidate_loglik - loglik <= price {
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
        for (h, p) in replicate.pi.iter().enumerate() {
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
fn components(molecules: &[(Vec<u8>, usize)], width: usize, min_molecules: usize) -> Vec<Component> {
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
    let mut out: Vec<Component> = groups.into_values().map(|members| Component { members }).collect();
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
        let shared = sites.iter().filter(|s| chain.sites.binary_search(s).is_ok()).count();
        let inside_only = sites.iter().all(|&s| s > last || chain.sites.binary_search(&s).is_ok());
        if shared >= 3 && inside_only && best.is_none_or(|(_, n)| shared > n) {
            best = Some((c, shared));
        }
    }
    best.map(|b| b.0)
}

/// Adds the alleles a fitted window component reaches beyond a chain to the haplotypes that descend
/// from the chain's. Chain haplotypes the window dropped or merged, and haplotypes new to the window,
/// go to `residual` as the window component's own.
fn absorb(chain: &mut Chain, index: usize, f: &Fitted, ids: &[Option<usize>], residual: &mut Vec<(usize, usize)>) {
    let last = *chain.sites.last().expect("a chain has sites");
    let fresh: Vec<usize> = (0..f.sites.len()).filter(|&fi| f.sites[fi] > last).collect();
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

/// A rare haplotype seen in some windows of a chain, written out against the chain haplotype it resembles.
struct Attached {
    parent: usize,
    bits: Vec<u8>,
    seen: Vec<bool>,
    freq: f64,
    lo: f64,
    hi: f64,
    weight: f64,
    /// The window haplotypes it was made of.
    members: Vec<(usize, usize)>,
}

/// Haplotypes the window fits found but the chain did not carry (a sub-lineage of a major haplotype,
/// or a rare one) are attached to the chain haplotype they differ least from over their own window,
/// and take its alleles elsewhere; the alleles they were actually seen at are recorded, the rest are
/// inferred. Ones with no close relative in the chain are returned for reporting on their own.
fn attach(
    chain: &mut Chain,
    candidates: &[(usize, usize)],
    fitted: &[Fitted],
) -> (Vec<Attached>, Vec<(usize, usize)>) {
    let mut attached: Vec<Attached> = Vec::new();
    let mut alone: Vec<(usize, usize)> = Vec::new();
    let base: Vec<(Vec<u8>, f64)> = chain.haps.iter().map(|h| (h.bits.clone(), h.freq)).collect();
    let mut ordered = candidates.to_vec();
    ordered.sort_by(|a, b| a.0.cmp(&b.0).then(fitted[b.0].freq[b.1].partial_cmp(&fitted[a.0].freq[a.1]).expect("finite")));
    for (index, h) in ordered {
        let f = &fitted[index];
        let at: Vec<usize> = f.sites.iter().filter_map(|s| chain.sites.binary_search(s).ok()).collect();
        if at.len() != f.sites.len() {
            alone.push((index, h));
            continue;
        }
        let distance = |p: usize| at.iter().zip(&f.haps[h]).filter(|&(&ci, &b)| base[p].0[ci] != b).count();
        let parent = (0..base.len())
            .min_by(|&a, &b| distance(a).cmp(&distance(b)).then(base[b].1.partial_cmp(&base[a].1).expect("finite")))
            .expect("a chain has haplotypes");
        let d = distance(parent);
        if d == 0 {
            continue; // the same as a carried haplotype over this window
        }
        if d > (at.len() * 3 / 10).max(3) {
            alone.push((index, h));
            continue;
        }
        let existing = attached.iter_mut().find(|a| {
            a.parent == parent
                && at.iter().filter(|&&ci| a.seen[ci]).count() >= 3
                && at.iter().zip(&f.haps[h]).all(|(&ci, &b)| !a.seen[ci] || a.bits[ci] == b)
        });
        match existing {
            Some(a) => {
                for (&ci, &b) in at.iter().zip(&f.haps[h]) {
                    a.bits[ci] = b;
                    a.seen[ci] = true;
                }
                let w = a.weight + f.total;
                a.freq = (a.freq * a.weight + f.freq[h] * f.total) / w;
                a.lo = (a.lo * a.weight + f.ci[h].0 * f.total) / w;
                a.hi = (a.hi * a.weight + f.ci[h].1 * f.total) / w;
                a.weight = w;
                a.members.push((index, h));
            }
            None => {
                let mut bits = base[parent].0.clone();
                let mut seen = vec![false; bits.len()];
                for (&ci, &b) in at.iter().zip(&f.haps[h]) {
                    bits[ci] = b;
                    seen[ci] = true;
                }
                attached.push(Attached { parent, bits, seen, freq: f.freq[h], lo: f.ci[h].0, hi: f.ci[h].1, weight: f.total, members: vec![(index, h)] });
            }
        }
    }
    // Only a haplotype seen in two or more windows, at 3% or more, is written into the chain; one
    // seen once is as likely an error or a recombinant of the window.
    let (kept, dropped): (Vec<Attached>, Vec<Attached>) =
        attached.into_iter().partition(|a| a.members.len() >= 2 && a.freq >= 0.03);
    alone.extend(dropped.into_iter().flat_map(|a| a.members));
    let attached = kept;
    (attached, alone)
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
    /// Pattern, frequency, interval, and how many alleles were inferred from a relative.
    rows: Vec<(Vec<u8>, f64, f64, f64, usize)>,
    total: f64,
}

pub fn run(
    reference_path: &Path,
    bam_path: &Path,
    vcf_path: &Path,
    output: &Path,
    cfg: &ReconstructConfig,
) -> Result<ReconstructSummary> {
    let (_, reference) = crate::reference::read_fasta(reference_path)?;
    let mut hap_summary = haplotype::HaplotypeSummary::default();
    let sites = haplotype::load_sites(vcf_path, &reference, &mut hap_summary, true)?;
    let mut summary = ReconstructSummary { sites: sites.len(), ..Default::default() };
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening {}", bam_path.display()))?;
    let header = bam.header().clone();
    let max_ref = sites.iter().map(|s| s.reference.len() as i64).max().unwrap_or(1);
    let mut cache: Option<ReadCache> = None;
    let mut fitted: Vec<Fitted> = Vec::new();
    let mut chains: Vec<Chain> = Vec::new();
    let mut residual: Vec<(usize, usize)> = Vec::new();
    let mut chain_of: Vec<usize> = Vec::new();
    let mut i = 0usize;
    while i < sites.len() {
        let contig = sites[i].contig.clone();
        if cache.as_ref().is_none_or(|c| i >= c.to || c.contig != contig) {
            let Some(tid) = header.tid(contig.as_bytes()) else {
                bail!("VCF contig {contig} is absent from the BAM");
            };
            cache = Some(ReadCache::build(&mut bam, tid, &reference, &sites, i, &cfg.reads, max_ref)?);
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
            let data = Patterns::new(component.members.len(), rows.into_iter().map(|(r, _)| r).collect(), counts);
            let component_sites: Vec<usize> = component.members.iter().map(|&s| i + s).collect();
            let chain = continues(&chains, &component_sites, &contig);
            if let Some(c) = chain {
                if component_sites.iter().all(|s| chains[c].sites.binary_search(s).is_ok()) {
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
                    let apart = if haps[a].freq >= 0.05 { 2 } else { (overlap.len() / 2).clamp(2, 5) };
                    let distinct = kept
                        .iter()
                        .all(|&k| overlap.iter().filter(|&&ci| haps[a].bits[ci] != haps[k].bits[ci]).count() >= apart);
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
                            .map(|s| chains[c].sites.binary_search(s).map_or(MISSING, |ci| chains[c].haps[a].bits[ci]))
                            .collect();
                        (bits, chains[c].haps[a].freq)
                    })
                    .collect()
            });
            let model = reconstruct(&data, cfg, &seeds);
            let ids: Vec<Option<usize>> = model.ids.iter().map(|id| id.map(|j| carried[j])).collect();
            let intervals = frequency_intervals(&model, &data, 0x9E37_79B9_7F4A_7C15 ^ (i as u64) << 8);
            let index = fitted.len();
            fitted.push(Fitted {
                contig: contig.clone(),
                sites: component_sites,
                haps: model.haps,
                freq: model.pi,
                ci: intervals,
                total: data.total,
            });
            match chain {
                Some(c) => {
                    chain_of.push(c);
                    absorb(&mut chains[c], index, &fitted[index], &ids, &mut residual);
                }
                None => {
                    chain_of.push(chains.len());
                    let f = &fitted[index];
                    chains.push(Chain {
                        contig: f.contig.clone(),
                        sites: f.sites.clone(),
                        haps: (0..f.haps.len())
                            .map(|h| ChainHap { bits: f.haps[h].clone(), freq: f.freq[h], lo: f.ci[h].0, hi: f.ci[h].1, origin: (index, h) })
                            .collect(),
                        weight: f.total,
                        windows: 1,
                    });
                }
            }
        }
        i = next_start(&sites, i, j, cfg.reads.max_span);
    }
    let mut by_chain: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for (index, h) in residual {
        by_chain.entry(chain_of[index]).or_default().push((index, h));
    }
    let mut blocks: Vec<Block> = Vec::new();
    let mut leftover: HashMap<usize, Vec<usize>> = HashMap::new();
    for (c, mut chain) in chains.into_iter().enumerate() {
        let (attached, alone) = attach(&mut chain, &by_chain.remove(&c).unwrap_or_default(), &fitted);
        for (index, h) in alone {
            leftover.entry(index).or_default().push(h);
        }
        let mut rows: Vec<(Vec<u8>, f64, f64, f64, usize)> =
            chain.haps.into_iter().map(|h| (h.bits, h.freq, h.lo, h.hi, 0)).collect();
        rows.extend(attached.into_iter().map(|a| {
            let inferred = a.seen.iter().filter(|&&s| !s).count();
            (a.bits, a.freq, a.lo, a.hi, inferred)
        }));
        blocks.push(Block { contig: chain.contig, sites: chain.sites, total: chain.weight / chain.windows as f64, rows });
    }
    for (index, haps) in leftover {
        let f = &fitted[index];
        blocks.push(Block {
            contig: f.contig.clone(),
            sites: f.sites.clone(),
            total: f.total,
            rows: haps.iter().map(|&h| (f.haps[h].clone(), f.freq[h], f.ci[h].0, f.ci[h].1, 0)).collect(),
        });
    }
    blocks.sort_by(|a, b| (a.sites[0], a.sites.len()).cmp(&(b.sites[0], b.sites.len())));
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(output).with_context(|| format!("creating {}", output.display()))?,
    );
    writeln!(
        out,
        "block\tcontig\tfirst_pos\tlast_pos\tn_sites\tsites\thaplotype\tpattern\tmolecules\tinformative_molecules\tfrequency\tci_low\tci_high\tinferred_sites"
    )?;
    let mut linked = vec![false; sites.len()];
    for (n, block) in blocks.iter_mut().enumerate() {
        block.rows.sort_by(|a, b| b.1.partial_cmp(&a.1).expect("finite"));
        let members: Vec<Site> = block.sites.iter().map(|&s| sites[s].clone()).collect();
        let label = haplotype::block_label(&members);
        let (first, last) = (members[0].pos0 + 1, members[members.len() - 1].pos0 + 1);
        summary.widest = summary.widest.max(last - first + 1);
        for &s in &block.sites {
            linked[s] = true;
        }
        summary.components += 1;
        for (rank, (bits, freq, lo, hi, inferred)) in block.rows.iter().enumerate() {
            let pattern: String = bits.iter().map(|&b| if b == 1 { '1' } else { '0' }).collect();
            writeln!(
                out,
                "{}\t{}\t{first}\t{last}\t{}\t{label}\tH{}\t{pattern}\t{}\t{}\t{freq:.6}\t{lo:.6}\t{hi:.6}\t{inferred}",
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
    Ok(summary)
}

pub fn render_summary(s: &ReconstructSummary) -> String {
    format!(
        "  Alleles read: {}; {} linked into {} components (widest {} bp), {} unlinked\n  Haplotypes reconstructed: {}\n  i Local only: components never cross a window. Haplotypes rarer than the error rate of the alleles\n    they combine cannot be told from errors; the error rate is one fixed value (--error-rate).\n",
        s.sites,
        s.sites - s.unlinked_sites,
        s.components,
        s.widest,
        s.unlinked_sites,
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
        ReconstructConfig { reads: HaplotypeConfig::default(), max_haplotypes: 8, error_rate: 0.01 }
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
}
