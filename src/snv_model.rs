//! Sample-calibrated substitution error rates.
//!
//! Nominal base qualities are only as good as the instrument's calibration.
//! This learns, from the sample itself, how often a base of nominal quality `q`
//! over reference base `r` is read as each other base `a`, using sites that do
//! not look like real variants. The calibrated rate replaces the nominal one in
//! the allele test: a rate per alternate base (not the full error probability
//! for every alternate), and the sample's own noise level when qualities are
//! over- or under-confident. Sparse cells fall back to the nominal rate.
//!
//! Residual true variants below the exclusion threshold only inflate the
//! estimated rates, which errs towards fewer calls.

use super::phred_error;
use serde::Serialize;

/// Quality values above this share the last row.
pub(crate) const MAX_Q: usize = 64;
/// Sites shallower than this are not used for training.
pub(crate) const MIN_SITE_DEPTH: usize = 20;
/// A (quality, reference) cell needs this many observations to override nominal.
const MIN_CELL_OBSERVATIONS: u64 = 1_000;
/// A site is treated as a likely variant, and excluded, when some alternate base
/// has at least this many reads and this fraction of the depth.
pub(crate) const VARIANT_SITE_COUNT: usize = 3;
pub(crate) const VARIANT_SITE_FRACTION: f64 = 0.02;
/// Quality rows with this many observations are listed in the audit.
const REPORT_MIN_OBSERVATIONS: u64 = 10_000;

pub(crate) fn base_index(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    }
}

#[derive(Clone)]
pub(crate) struct Counts {
    /// observations[q][reference base]
    pub(crate) observations: Vec<[u64; 4]>,
    /// errors[q][reference base][observed base]
    pub(crate) errors: Vec<[[u64; 4]; 4]>,
    pub(crate) sites: u64,
    pub(crate) excluded_sites: u64,
}

impl Counts {
    pub(crate) fn new() -> Self {
        Self {
            observations: vec![[0; 4]; MAX_Q + 1],
            errors: vec![[[0; 4]; 4]; MAX_Q + 1],
            sites: 0,
            excluded_sites: 0,
        }
    }

    pub(crate) fn merge(&mut self, other: &Counts) {
        for q in 0..=MAX_Q {
            for r in 0..4 {
                self.observations[q][r] += other.observations[q][r];
                for a in 0..4 {
                    self.errors[q][r][a] += other.errors[q][r][a];
                }
            }
        }
        self.sites += other.sites;
        self.excluded_sites += other.excluded_sites;
    }
}

/// Error rate of reading base `alt` for reference `r` at quality `q`.
#[derive(Clone, Debug)]
pub struct SnvErrorModel {
    rates: Vec<[[Option<f64>; 4]; 4]>,
}

impl SnvErrorModel {
    /// Every rate falls back to the nominal quality.
    pub fn nominal() -> Self {
        Self {
            rates: vec![[[None; 4]; 4]; MAX_Q + 1],
        }
    }

    /// Probability that a base of nominal quality `q` over reference index
    /// `reference` is read as `alt` through sequencing error alone.
    pub fn rate(&self, q: u8, reference: usize, alt: usize) -> f64 {
        self.rates[(q as usize).min(MAX_Q)][reference][alt].unwrap_or_else(|| phred_error(q))
    }
}

/// One row of the quality table in the audit.
#[derive(Clone, Debug, Serialize)]
pub struct QualityRow {
    pub quality: u8,
    pub observations: u64,
    pub observed_error: f64,
    pub nominal_error: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct SnvCalibrationSummary {
    pub training_sites: u64,
    pub excluded_variant_like_sites: u64,
    pub observations: u64,
    pub mismatches: u64,
    /// Mismatches divided by those expected from nominal qualities. About one
    /// means qualities are well calibrated; above one they are overconfident.
    pub observed_over_nominal: f64,
    /// (quality, reference) cells whose rate came from the data.
    pub calibrated_cells: u32,
    pub quality_rows: Vec<QualityRow>,
}

pub(crate) fn estimate(counts: &Counts) -> (SnvErrorModel, SnvCalibrationSummary) {
    let mut model = SnvErrorModel::nominal();
    let (mut observations, mut mismatches, mut expected) = (0u64, 0u64, 0f64);
    let mut calibrated = 0u32;
    let mut rows = Vec::new();
    for q in 0..=MAX_Q {
        let (mut row_n, mut row_e) = (0u64, 0u64);
        for r in 0..4 {
            let n = counts.observations[q][r];
            let e: u64 = counts.errors[q][r].iter().sum();
            observations += n;
            mismatches += e;
            expected += n as f64 * phred_error(q as u8);
            row_n += n;
            row_e += e;
            if n < MIN_CELL_OBSERVATIONS {
                continue;
            }
            // Upper bound of the total error rate: Beta posterior with a
            // Jeffreys prior, mean + 2 sd. With no observed errors this is
            // about 2/n, close to the rule of three.
            let alpha = e as f64 + 0.5;
            let beta = (n - e) as f64 + 0.5;
            let s = alpha + beta;
            let mean = alpha / s;
            let sd = (alpha * beta / (s * s * (s + 1.0))).sqrt();
            let total = (mean + 2.0 * sd).min(1.0);
            // Split across alternates by the smoothed observed proportions.
            for a in (0..4).filter(|&a| a != r) {
                let share = (counts.errors[q][r][a] as f64 + 1.0) / (e as f64 + 3.0);
                model.rates[q][r][a] = Some(total * share);
            }
            calibrated += 1;
        }
        if row_n >= REPORT_MIN_OBSERVATIONS {
            rows.push(QualityRow {
                quality: q as u8,
                observations: row_n,
                observed_error: row_e as f64 / row_n as f64,
                nominal_error: phred_error(q as u8),
            });
        }
    }
    let summary = SnvCalibrationSummary {
        training_sites: counts.sites,
        excluded_variant_like_sites: counts.excluded_sites,
        observations,
        mismatches,
        observed_over_nominal: if expected > 0.0 {
            mismatches as f64 / expected
        } else {
            f64::NAN
        },
        calibrated_cells: calibrated,
        quality_rows: rows,
    };
    (model, summary)
}

/// Learn the sample's substitution error rates.
#[cfg(test)]
mod tests {
    use super::*;

    fn counts_with(q: usize, reference: usize, n: u64, errors: [u64; 4]) -> Counts {
        let mut c = Counts::new();
        c.observations[q][reference] = n;
        c.errors[q][reference] = errors;
        c
    }

    #[test]
    fn calibrated_rate_tracks_observed_errors_not_nominal_quality() {
        // Q40 bases (nominal 1e-4) that are really wrong 1e-3 of the time.
        let counts = counts_with(40, 0, 1_000_000, [0, 400, 300, 300]);
        let (model, summary) = estimate(&counts);
        let total: f64 = (1..4).map(|a| model.rate(40, 0, a)).sum();
        assert!((1.0e-3..1.2e-3).contains(&total), "{total}");
        // The rate is per alternate base, split by what was observed.
        assert!(model.rate(40, 0, 1) > model.rate(40, 0, 2));
        assert!((summary.observed_over_nominal - 10.0).abs() < 0.5);
    }

    #[test]
    fn well_calibrated_data_gives_a_third_of_nominal_per_alternate() {
        let counts = counts_with(30, 2, 3_000_000, [1_000, 1_000, 0, 1_000]);
        let (model, summary) = estimate(&counts);
        let nominal = phred_error(30);
        for a in [0, 1, 3] {
            let r = model.rate(30, 2, a);
            assert!(r > 0.3 * nominal && r < 0.45 * nominal, "{r} vs {nominal}");
        }
        assert!((summary.observed_over_nominal - 1.0).abs() < 0.1);
    }

    #[test]
    fn zero_observed_errors_still_give_a_nonzero_upper_bound() {
        let counts = counts_with(41, 1, 100_000, [0; 4]);
        let (model, _) = estimate(&counts);
        let total: f64 = (0..4)
            .filter(|&a| a != 1)
            .map(|a| model.rate(41, 1, a))
            .sum();
        assert!(total > 1.0e-5 && total < 5.0e-5, "{total}");
    }

    #[test]
    fn sparse_cells_fall_back_to_nominal() {
        let counts = counts_with(25, 3, MIN_CELL_OBSERVATIONS - 1, [0; 4]);
        let (model, summary) = estimate(&counts);
        assert_eq!(model.rate(25, 3, 0), phred_error(25));
        assert_eq!(summary.calibrated_cells, 0);
        assert_eq!(SnvErrorModel::nominal().rate(37, 0, 1), phred_error(37));
        // Qualities above the table share its last row.
        assert_eq!(model.rate(90, 0, 1), phred_error(90));
    }
}
