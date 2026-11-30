//! Cross-fitted short-indel nulls from the caller's own exact-allele decisions.
//! Each physical reference site contributes one unit per error class, however
//! many alternative strings that class offers. Read uncertainty is an offset.

mod sample;
pub(crate) use sample::positions;

use crate::error_model::{ln_count_tail, FOLDS};
use crate::indel_model::{dispersion_class, CELLS, DISPERSION_CLASSES};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

type Rates = [[Option<Rate>; CELLS]; 2];
type Dispersion = [[f64; DISPERSION_CLASSES]; 2];
const MIN_RATE: f64 = 1e-6;
pub(crate) const MIN_SITES: usize = 100;

#[derive(Clone, Copy, Debug, Serialize)]
pub(crate) struct Observation {
    pub tid: u32,
    pub pos: usize,
    pub fold: usize,
    pub kind: usize,
    pub cell: usize,
    pub count: usize,
    pub offset: f64,
    pub exposure: f64,
    pub excluded: bool,
}

impl Observation {
    fn site(&self) -> (u32, usize) {
        (self.tid, self.pos)
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(crate) struct Rate {
    pub mean: f64,
    pub upper: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct CellSummary {
    pub fold: usize,
    pub kind: usize,
    pub cell: usize,
    pub mean: f64,
    pub upper: f64,
    pub dispersion: f64,
    pub variance_sites: usize,
    pub supports_clean_gate: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct Summary {
    pub method: &'static str,
    pub sampler: &'static str,
    pub sampled_sites: usize,
    pub sampled_coordinates: Vec<(u32, usize)>,
    pub clean_context_policy: &'static str,
    pub hypotheses: usize,
    pub excluded_hypotheses: usize,
    pub training_sites: usize,
    pub cells: Vec<CellSummary>,
}

pub(crate) struct Model {
    rates: Vec<Rates>,
    phi: Vec<Dispersion>,
    sites: Vec<[[usize; DISPERSION_CLASSES]; 2]>,
    pub summary: Summary,
}

impl Model {
    pub fn rate(&self, fold: usize, kind: usize, cell: usize) -> Option<f64> {
        self.rates[fold][kind][cell].map(|r| r.upper)
    }

    pub fn phi(&self, fold: usize, kind: usize, cell: usize) -> Option<f64> {
        self.rate(fold, kind, cell)
            .map(|_| self.phi[fold][kind][dispersion_class(cell)])
    }

    pub fn supported(&self, fold: usize, kind: usize, cell: usize) -> bool {
        self.rate(fold, kind, cell).is_some()
            && self.sites[fold][kind][dispersion_class(cell)] >= MIN_SITES
    }

    pub fn sites(&self, fold: usize, kind: usize, cell: usize) -> Option<usize> {
        self.rate(fold, kind, cell)
            .map(|_| self.sites[fold][kind][dispersion_class(cell)])
    }
}

struct Data<'a> {
    rows: &'a [Observation],
    weights: Vec<f64>,
}

impl<'a> Data<'a> {
    fn new(rows: &'a [Observation]) -> Self {
        let mut counts = BTreeMap::new();
        for r in rows {
            *counts.entry((r.site(), r.kind, r.cell)).or_insert(0usize) += 1;
        }
        let weights = rows
            .iter()
            .map(|r| 1.0 / counts[&(r.site(), r.kind, r.cell)] as f64)
            .collect();
        Self { rows, weights }
    }

    fn rate(&self, indices: &[usize], parent: f64) -> Rate {
        if indices.is_empty() {
            return Rate {
                mean: parent,
                upper: (parent + 2.0 * (parent / 200.0).sqrt()).min(1.0),
            };
        }
        let sites: BTreeSet<_> = indices.iter().map(|&i| self.rows[i].site()).collect();
        let exposure: f64 = indices
            .iter()
            .map(|&i| self.weights[i] * self.rows[i].exposure)
            .sum();
        let prior = (20.0 * exposure / sites.len() as f64).max(200.0);
        let derivative = |rate: f64| {
            indices
                .iter()
                .map(|&i| {
                    let r = &self.rows[i];
                    self.weights[i]
                        * r.exposure
                        * (r.count as f64 / (r.offset + r.exposure * rate).max(1e-300) - 1.0)
                })
                .sum::<f64>()
                + parent * prior / rate
                - prior
        };
        let mean = if derivative(MIN_RATE) <= 0.0 {
            MIN_RATE
        } else if derivative(1.0) >= 0.0 {
            1.0
        } else {
            let (mut lo, mut hi) = (MIN_RATE, 1.0);
            for _ in 0..46 {
                let mid = (lo + hi) / 2.0;
                if derivative(mid) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            (lo + hi) / 2.0
        };
        Rate {
            mean,
            upper: (mean + 2.0 * (mean / (exposure + prior)).sqrt()).clamp(MIN_RATE, 1.0),
        }
    }

    fn means(&self, withheld: &[usize]) -> Rates {
        let mut table = [[None; CELLS]; 2];
        for (kind, row) in table.iter_mut().enumerate() {
            let training: Vec<_> = (0..self.rows.len())
                .filter(|&i| {
                    let r = &self.rows[i];
                    r.kind == kind && !r.excluded && !withheld.contains(&r.fold)
                })
                .collect();
            if training.is_empty() {
                continue;
            }
            let fit = |test: &dyn Fn(usize) -> bool, parent| {
                self.rate(
                    &training
                        .iter()
                        .copied()
                        .filter(|&i| test(self.rows[i].cell))
                        .collect::<Vec<_>>(),
                    parent,
                )
            };
            let slip = fit(&|c| c < 36, 0.01).mean;
            let rest = fit(&|c| c >= 45 || c == 36, 0.01).mean;
            let run_rates: [f64; 9] =
                std::array::from_fn(|run| fit(&|c| c < 36 && c % 9 == run, slip).mean);
            for (cell, entry) in row.iter_mut().enumerate() {
                if !self.rows.iter().any(|r| r.kind == kind && r.cell == cell) {
                    continue;
                }
                let present = training.iter().any(|&i| self.rows[i].cell == cell);
                // Match the frozen prototype's sparse-cell backoff. A cell not
                // observed anywhere is absent, preserving BOTH old parameters.
                let parent = if cell < 36 {
                    run_rates[cell % 9]
                } else if present && (37..45).contains(&cell) {
                    let (lo, hi) = [(0, 3), (3, 5), (5, 7), (7, 9)][(cell - 37) / 2];
                    fit(&|c| c < 36 && (lo..hi).contains(&(c % 9)), slip).mean
                } else {
                    rest
                };
                *entry = Some(fit(&|c| c == cell, parent));
            }
        }
        table
    }
}

/// Fractional site weights prevent alternate-string multiplicity from adding
/// independent evidence. The likelihood and censoring match the prototype;
/// summing log(r+i) avoids subtracting nearly equal log-gamma values.
fn dispersion(stats: &[(usize, f64, f64)]) -> f64 {
    let stats: Vec<_> = stats.iter().copied().filter(|r| r.1 >= 1e-3).collect();
    if !stats.iter().any(|&(k, mu, _)| k >= 2 && k as f64 > mu) {
        return 0.0;
    }
    let likelihood = |log_phi: f64| {
        let phi = log_phi.exp();
        let r = 1.0 / phi;
        stats
            .iter()
            .map(|&(k, mu, weight)| {
                let cap = 3 + (8.0 * mu).ceil() as usize;
                let lp = if k >= cap {
                    (ln_count_tail(cap, mu, phi).exp() + 0.003).ln()
                } else {
                    r * (r / (r + mu)).ln()
                        + (0..k)
                            .map(|i| ((r + i as f64) / (i + 1) as f64).ln())
                            .sum::<f64>()
                        + k as f64 * (mu / (r + mu)).ln()
                };
                weight * lp
            })
            .sum::<f64>()
    };
    let grid: Vec<_> = (0..25)
        .map(|i| (-3.0 + i as f64 * 0.175) * std::f64::consts::LN_10)
        .collect();
    let best = (0..25)
        .max_by(|&a, &b| likelihood(grid[a]).total_cmp(&likelihood(grid[b])))
        .unwrap();
    if best == 0 {
        return 0.0;
    }
    let (mut lo, mut hi) = (grid[best - 1], grid[(best + 1).min(24)]);
    for _ in 0..32 {
        let a = hi - 0.618_033_988_75 * (hi - lo);
        let b = lo + 0.618_033_988_75 * (hi - lo);
        if likelihood(a) < likelihood(b) {
            lo = a;
        } else {
            hi = b;
        }
    }
    ((lo + hi) / 2.0).exp()
}

pub(crate) fn fit(rows: &[Observation], sampled_sites: usize) -> Model {
    let data = Data::new(rows);
    let mut rates: Vec<_> = (0..FOLDS).map(|f| data.means(&[f])).collect();
    let mut nested = BTreeMap::new();
    for a in 0..FOLDS {
        for b in a + 1..FOLDS {
            nested.insert((a, b), data.means(&[a, b]));
        }
    }
    let mut phi = vec![[[0.0; DISPERSION_CLASSES]; 2]; FOLDS];
    let mut sites = vec![[[0usize; DISPERSION_CLASSES]; 2]; FOLDS];
    for heldout in 0..FOLDS {
        let residuals: Vec<_> = rows
            .iter()
            .filter(|r| !r.excluded && r.fold != heldout)
            .filter_map(|r| {
                let table = &nested[&(heldout.min(r.fold), heldout.max(r.fold))];
                Some((r, r.offset + r.exposure * table[r.kind][r.cell]?.mean))
            })
            .collect();
        let fit_subset = |kind, class: Option<usize>| {
            let subset: Vec<_> = residuals
                .iter()
                .filter(|(r, _)| {
                    r.kind == kind && class.is_none_or(|c| dispersion_class(r.cell) == c)
                })
                .collect();
            let mut counts = BTreeMap::new();
            for (r, _) in &subset {
                *counts.entry(r.site()).or_insert(0usize) += 1;
            }
            let stats: Vec<_> = subset
                .iter()
                .map(|(r, mu)| (r.count, *mu, 1.0 / counts[&r.site()] as f64))
                .collect();
            (counts.len(), stats)
        };
        for kind in 0..2 {
            let (n, stats) = fit_subset(kind, None);
            if n < MIN_SITES {
                // No independently fitted variance: retain the original mean
                // AND variance, rather than silently substituting Poisson noise.
                rates[heldout][kind] = [None; CELLS];
                continue;
            }
            let pooled = if n >= MIN_SITES {
                dispersion(&stats)
            } else {
                0.0
            };
            for class in 0..DISPERSION_CLASSES {
                let (n, stats) = fit_subset(kind, Some(class));
                sites[heldout][kind][class] = n;
                let value = if n >= MIN_SITES {
                    dispersion(&stats)
                } else {
                    pooled
                };
                phi[heldout][kind][class] = if matches!(class, 3 | 5) {
                    value.min(1.0)
                } else {
                    value
                };
            }
        }
    }
    let mut cells = Vec::new();
    for (fold, table) in rates.iter().enumerate() {
        for (kind, row) in table.iter().enumerate() {
            for (cell, &rate) in row.iter().enumerate() {
                if let Some(rate) = rate {
                    let class = dispersion_class(cell);
                    cells.push(CellSummary {
                        fold,
                        kind,
                        cell,
                        mean: rate.mean,
                        upper: rate.upper,
                        dispersion: phi[fold][kind][class],
                        variance_sites: sites[fold][kind][class],
                        supports_clean_gate: sites[fold][kind][class] >= MIN_SITES,
                    });
                }
            }
        }
    }
    let summary = Summary { method: "classified_exact_allele_crossfit_v1", sampler: "sha256(null-20261130:pos), budget=256, end_margin=40",
        sampled_sites, sampled_coordinates: Vec::new(),
        clean_context_policy: "supported variance >=100 sites; no common substitution in event span or 2bp flank; existing HP and other-allele guards",
        hypotheses: rows.len(), excluded_hypotheses: rows.iter().filter(|r| r.excluded).count(),
        training_sites: rows.iter().filter(|r| !r.excluded).map(Observation::site).collect::<BTreeSet<_>>().len(), cells };
    Model {
        rates,
        phi,
        sites,
        summary,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn background() -> Vec<Observation> {
        (0..150)
            .map(|i| Observation {
                tid: (i % 2) as u32,
                pos: i / 2,
                fold: i % FOLDS,
                kind: 0,
                cell: 36,
                count: usize::from(i % 7 == 0) * 3,
                offset: 0.001,
                exposure: 999.999,
                excluded: false,
            })
            .collect()
    }

    #[test]
    fn withheld_counts_cannot_change_their_mean_or_variance() {
        let mut rows = background();
        let before = fit(&rows, rows.len());
        for r in &mut rows {
            if r.fold == 0 {
                r.count = 30;
            }
        }
        let after = fit(&rows, rows.len());
        assert_eq!(before.rate(0, 0, 36), after.rate(0, 0, 36));
        assert_eq!(before.phi(0, 0, 36), after.phi(0, 0, 36));
        assert!(before.supported(0, 0, 36));
        assert_eq!(before.summary.training_sites, 150); // same positions on different contigs
    }

    #[test]
    fn alternate_multiplicity_adds_no_sites_and_missing_cells_keep_both_fallbacks() {
        let rows = background();
        let before = fit(&rows, rows.len());
        let duplicated = [rows.clone(), rows.clone(), rows.clone()].concat();
        let after = fit(&duplicated, rows.len());
        assert!((before.rate(0, 0, 36).unwrap() - after.rate(0, 0, 36).unwrap()).abs() < 1e-10);
        assert!((before.phi(0, 0, 36).unwrap() - after.phi(0, 0, 36).unwrap()).abs() < 1e-4);
        assert_eq!(after.summary.training_sites, before.summary.training_sites);
        assert_eq!(after.rate(0, 1, 45), None);
        assert_eq!(after.phi(0, 1, 45), None);
        assert!(!fit(&rows[..20], 20).supported(0, 0, 36));
        let only_one_fold: Vec<_> = rows
            .iter()
            .copied()
            .map(|r| Observation { fold: 0, ..r })
            .collect();
        assert_eq!(fit(&only_one_fold, 150).rate(0, 0, 36), None);
    }
}
