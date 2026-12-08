//! What the depth, the sample's own error rate and the filters allow the SNV test to find.
//!
//! A substitution can only PASS if enough alternate molecules support it, and "enough" depends
//! on three things: the error test (how many alternate molecules sequencing error alone could
//! produce at this depth), `--min-alt-count`, and a `--min-af` floor. The error-test part uses
//! the sample's mean mismatch rate from the calibration pass, split over the three possible
//! alternate bases, as the mean of the null count, widened by the fitted site-to-site variation
//! of the error rate, and the same corrected threshold as the call (alpha over the number of
//! SNV tests). It is an approximation: it ignores the differences in quality and context that
//! the call itself uses, and it models sequencing error only, so PCR and reverse-transcription
//! errors are not in it.

use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Clone, Debug, Serialize)]
pub struct Sensitivity {
    pub median_depth: u32,
    /// Fraction of callable bases below `--min-depth`, uncovered bases included.
    pub below_min_depth: f64,
    pub min_depth: usize,
    pub min_alt_count: usize,
    pub min_af_floor: f64,
    /// Mean probability that a molecule shows one specific wrong base, from the calibration.
    pub per_alt_error_rate: f64,
    /// Alternate molecules the error test needs at the median depth, and that as a fraction.
    pub error_test_molecules: u32,
    pub error_test_limit: f64,
    pub min_alt_count_limit: f64,
    pub effective_limit: f64,
    /// What sets the effective limit: `error test`, `--min-alt-count` or `--min-af`.
    pub binding: &'static str,
    /// Fraction of callable bases where a true allele at 1% (or 5%) has at least an 80% chance of
    /// enough alternate molecules to pass the error test and the filters.
    pub detectable_1pct: f64,
    pub detectable_5pct: f64,
    /// As `detectable_1pct`, for a 2% allele.
    pub detectable_2pct: f64,
    /// The smallest allele fraction with an 80% chance of enough alternate molecules at a sampled
    /// site, each with its own expected error rate and the sample's site-to-site variation: the
    /// median over the sampled sites and alleles, and the 90th percentile (the harder tenth).
    /// Both 0 when no site was sampled.
    pub site_limit_median: f64,
    pub site_limit_p90: f64,
}

pub struct Inputs<'a> {
    pub depth_counts: &'a BTreeMap<u32, u64>,
    pub callable_bases: u64,
    pub mismatches: u64,
    pub observations: u64,
    pub tests: u64,
    pub alpha: f64,
    pub min_depth: usize,
    pub min_alt_count: usize,
    pub min_af: f64,
    /// Site-to-site variation of the error rate (`None` = none).
    pub site_mixing: Option<&'a crate::error_model::SiteMixing>,
    /// Sampled sites and alleles by [`limit_bin`] of their smallest detectable fraction.
    pub site_limits: &'a BTreeMap<i32, u64>,
}

/// Every how many positions the limit is worked out for the three possible alternate bases.
pub(crate) const LIMIT_SAMPLE_STRIDE: u64 = 8;
const LIMIT_BIN_WIDTH: f64 = 1.05;

/// Log bin of an allele fraction, 5% wide.
pub(crate) fn limit_bin(fraction: f64) -> i32 {
    (fraction.max(1e-9).ln() / LIMIT_BIN_WIDTH.ln()).round() as i32
}

fn bin_fraction(bin: i32) -> f64 {
    LIMIT_BIN_WIDTH.powi(bin)
}

/// The smallest allele fraction a true allele can have to be seen on at least `needed` of `depth`
/// molecules with probability [`POWER`].
pub(crate) fn detectable_fraction(depth: u32, needed: u32) -> f64 {
    if needed > depth {
        return 1.0;
    }
    if needed > 200 {
        // The normal approximation of the binomial is close here.
        let k = f64::from(needed);
        return ((k + 0.84 * k.sqrt()) / f64::from(depth)).min(1.0);
    }
    let (mut low, mut high) = (0.0f64, 1.0f64 - 1e-9);
    for _ in 0..24 {
        let mid = 0.5 * (low + high);
        if chance_of_at_least(depth, mid, needed) >= POWER {
            high = mid;
        } else {
            low = mid;
        }
    }
    high
}

/// The fraction below which `quantile` of the sampled sites and alleles lie.
fn limit_quantile(limits: &BTreeMap<i32, u64>, quantile: f64) -> f64 {
    let total: u64 = limits.values().sum();
    let mut seen = 0u64;
    for (&bin, &n) in limits {
        seen += n;
        if seen as f64 >= quantile * total as f64 {
            return bin_fraction(bin);
        }
    }
    0.0
}

/// Fewest alternate molecules whose upper-tail probability under `lambda` expected errors is
/// below `threshold`.
/// Chance that a variant present in fraction `p` of `n` molecules is seen on at least `k` of them.
pub(crate) fn chance_of_at_least(n: u32, p: f64, k: u32) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n {
        return 0.0;
    }
    let ln_odds = (p / (1.0 - p)).ln();
    let mut ln_pmf = f64::from(n) * (1.0 - p).ln();
    let mut below = 0.0;
    for i in 0..k {
        below += ln_pmf.exp();
        ln_pmf += (f64::from(n - i) / f64::from(i + 1)).ln() + ln_odds;
    }
    (1.0 - below).clamp(0.0, 1.0)
}

/// A true allele counts as detectable at a depth when it has at least this chance of enough molecules.
const POWER: f64 = 0.8;

/// The smallest count of an allele whose chance under errors alone is below `threshold`, at a site of
/// `depth` molecules with expected error count `fixed + scaled`, of which `scaled` varies from site
/// to site by `mixing`.
pub(crate) fn molecules_needed(
    fixed: f64,
    scaled: f64,
    threshold: f64,
    mixing: Option<&crate::error_model::SiteMixing>,
    depth: f64,
) -> u32 {
    let lambda = fixed + scaled;
    if lambda <= 0.0 {
        return 1;
    }
    if let Some(mixing) = mixing.filter(|m| !m.is_empty() && scaled > 0.0) {
        // The null count is a mixture of Poissons: the first count whose tail is below the
        // threshold, by doubling and bisection.
        let below = |k: u32| mixing.ln_tail(k as usize, fixed, scaled, depth) < threshold.ln();
        let mut hi = 1u32;
        while !below(hi) && hi < 1 << 24 {
            hi *= 2;
        }
        let mut lo = hi / 2;
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if below(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        return hi;
    }
    let top = (lambda + 12.0 * lambda.sqrt() + 60.0).ceil() as usize;
    let ln_lambda = lambda.ln();
    let mut log_pmf = Vec::with_capacity(top + 1);
    let mut current = -lambda;
    log_pmf.push(current);
    for i in 1..=top {
        current += ln_lambda - (i as f64).ln();
        log_pmf.push(current);
    }
    let mut tail = 0.0;
    for i in (1..=top).rev() {
        tail += log_pmf[i].exp();
        if tail >= threshold {
            return (i + 1) as u32;
        }
    }
    1
}

pub fn assess(input: &Inputs<'_>) -> Option<Sensitivity> {
    let covered: u64 = input.depth_counts.values().sum();
    if covered == 0 || input.observations == 0 || input.tests == 0 || input.callable_bases == 0 {
        return None;
    }
    let per_alt = input.mismatches as f64 / input.observations as f64 / 3.0;
    let threshold = input.alpha / input.tests as f64;
    // Depths are grouped into 2% bins so the tail is computed a few hundred times, not once per depth.
    let mut by_bin: BTreeMap<i32, (f64, u64)> = BTreeMap::new();
    for (&depth, &n) in input.depth_counts {
        let bin = ((depth.max(1) as f64).ln() / 1.02f64.ln()).floor() as i32;
        let entry = by_bin.entry(bin).or_insert((0.0, 0));
        entry.0 += depth as f64 * n as f64;
        entry.1 += n;
    }
    let needed_by_bin: BTreeMap<i32, u32> = by_bin
        .iter()
        .map(|(&bin, &(sum, n))| {
            (
                bin,
                molecules_needed(
                    0.0,
                    sum / n as f64 * per_alt,
                    threshold,
                    input.site_mixing,
                    sum / n as f64,
                ),
            )
        })
        .collect();
    let needed = |depth: u32| {
        let bin = ((depth.max(1) as f64).ln() / 1.02f64.ln()).floor() as i32;
        needed_by_bin.get(&bin).copied().unwrap_or(1)
    };
    let min_alt = input.min_alt_count as u32;
    let can_pass = |fraction: f64| -> f64 {
        if fraction < input.min_af {
            return 0.0;
        }
        let ok: u64 = input
            .depth_counts
            .iter()
            .filter(|(&depth, _)| {
                depth as usize >= input.min_depth
                    && chance_of_at_least(depth, fraction, needed(depth).max(min_alt)) >= POWER
            })
            .map(|(_, &n)| n)
            .sum();
        (ok as f64 / input.callable_bases as f64).min(1.0)
    };
    let at_min_depth: u64 = input
        .depth_counts
        .iter()
        .filter(|(&depth, _)| depth as usize >= input.min_depth)
        .map(|(_, &n)| n)
        .sum();
    let (median_target, min_for_median) = if at_min_depth > 0 {
        (at_min_depth, input.min_depth)
    } else {
        (covered, 0)
    };
    let mut seen = 0u64;
    let mut median_depth = 0u32;
    for (&depth, &n) in input.depth_counts {
        if (depth as usize) < min_for_median {
            continue;
        }
        seen += n;
        if seen * 2 >= median_target {
            median_depth = depth;
            break;
        }
    }
    let sampled: u64 = input.site_limits.values().sum();
    let covered_share = (at_min_depth as f64 / input.callable_bases as f64).min(1.0);
    // Share of callable bases where a true allele of this fraction can pass: the share of sampled
    // sites and alleles that allow it, of the bases deep enough to be called.
    let site_share = |fraction: f64| -> f64 {
        if sampled == 0 {
            return can_pass(fraction);
        }
        if fraction < input.min_af {
            return 0.0;
        }
        let ok: u64 = input
            .site_limits
            .iter()
            .filter(|(&bin, _)| bin_fraction(bin) <= fraction * 1.025)
            .map(|(_, &n)| n)
            .sum();
        ok as f64 / sampled as f64 * covered_share
    };
    let (site_limit_median, site_limit_p90) = if sampled > 0 {
        (
            limit_quantile(input.site_limits, 0.5),
            limit_quantile(input.site_limits, 0.9),
        )
    } else {
        (0.0, 0.0)
    };
    let k = needed(median_depth);
    let depth = f64::from(median_depth.max(1));
    let error_test_limit = f64::from(k) / depth;
    let min_alt_count_limit = f64::from(min_alt) / depth;
    // With sampled sites the error-test part is their median; without, the mean-rate figure.
    let error_part = if sampled > 0 {
        site_limit_median
    } else {
        error_test_limit
    };
    let (effective_limit, binding) = if input.min_af > error_part.max(min_alt_count_limit) {
        (input.min_af, "--min-af")
    } else if min_alt_count_limit > error_part {
        (min_alt_count_limit, "--min-alt-count")
    } else {
        (error_part, "error test")
    };
    Some(Sensitivity {
        median_depth,
        below_min_depth: 1.0 - (at_min_depth as f64 / input.callable_bases as f64).min(1.0),
        min_depth: input.min_depth,
        min_alt_count: input.min_alt_count,
        min_af_floor: input.min_af,
        per_alt_error_rate: per_alt,
        error_test_molecules: k,
        error_test_limit,
        min_alt_count_limit,
        effective_limit,
        binding,
        detectable_1pct: site_share(0.01),
        detectable_5pct: site_share(0.05),
        detectable_2pct: site_share(0.02),
        site_limit_median,
        site_limit_p90,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn molecules_needed_follows_depth_and_error_rate() {
        // A sample with 0.119% mismatches, 89,709 tests and alpha 0.05 (a real 1,600x passage).
        let per_alt = 57_545.0 / 48_246_110.0 / 3.0;
        let threshold = 0.05 / 89_709.0;
        assert_eq!(molecules_needed(0.0, 100.0 * per_alt, threshold, None, 0.0), 4);
        assert_eq!(molecules_needed(0.0, 1000.0 * per_alt, threshold, None, 0.0), 7);
        assert_eq!(molecules_needed(0.0, 1622.0 * per_alt, threshold, None, 0.0), 8);
        assert_eq!(molecules_needed(0.0, 50_000.0 * per_alt, threshold, None, 0.0), 46);
        assert_eq!(molecules_needed(0.0, 0.0, threshold, None, 0.0), 1);
    }

    #[test]
    fn a_raised_alt_count_binds_at_low_depth() {
        let counts: BTreeMap<u32, u64> = [(100, 1000)].into_iter().collect();
        let input = Inputs {
            depth_counts: &counts,
            callable_bases: 1000,
            mismatches: 1190,
            observations: 1_000_000,
            tests: 3000,
            alpha: 0.05,
            min_depth: 10,
            min_alt_count: 10,
            min_af: 0.0,
            site_mixing: None,
            site_limits: &BTreeMap::new(),
        };
        let s = assess(&input).unwrap();
        assert_eq!(s.binding, "--min-alt-count");
        assert!((s.effective_limit - 0.10).abs() < 1e-9);
        assert_eq!(s.detectable_5pct, 0.0);
        assert_eq!(s.detectable_1pct, 0.0);
        // The expected count only just reaches the requirement here, so the chance is about one half.
        assert!((chance_of_at_least(100, 0.10, 10) - 0.5).abs() < 0.1);
    }

    #[test]
    fn sparse_panel_median_depth_ignores_sub_threshold_sites() {
        let counts: BTreeMap<u32, u64> = [(1, 10_000), (500, 500)].into_iter().collect();
        let input = Inputs {
            depth_counts: &counts,
            callable_bases: 100_000,
            mismatches: 100,
            observations: 250_000,
            tests: 1500,
            alpha: 0.05,
            min_depth: 20,
            min_alt_count: 2,
            min_af: 0.0,
            site_mixing: None,
            site_limits: &BTreeMap::new(),
        };
        let s = assess(&input).unwrap();
        assert_eq!(s.median_depth, 500);
        assert!(s.effective_limit < 0.2, "{}", s.effective_limit);
    }
}
