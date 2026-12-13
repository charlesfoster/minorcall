//! Exact Poisson-binomial tails and strand contingency tests.

/// Error probability of a Phred quality, from a table so the pileup loops do not
/// call `powf` per base.
pub(crate) fn phred_error(q: u8) -> f64 {
    static TABLE: std::sync::OnceLock<[f64; 256]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| std::array::from_fn(|q| 10f64.powf(-(q as f64) / 10.0)))[q as usize]
}

/// `P(X >= k)` for independent Bernoulli errors with heterogeneous probabilities.
/// State `k` absorbs all larger counts, avoiding subtraction from one for tiny tails.
pub fn poisson_binomial_tail(probabilities: &[f64], k: usize) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > probabilities.len() {
        return 0.0;
    }
    let mut dp = vec![0.0; k + 1];
    dp[0] = 1.0;
    for (i, &p) in probabilities.iter().enumerate() {
        let top = k.min(i + 1);
        for j in (1..=top).rev() {
            if j == k {
                dp[j] += dp[j - 1] * p;
            } else {
                dp[j] = dp[j] * (1.0 - p) + dp[j - 1] * p;
            }
        }
        dp[0] *= 1.0 - p;
    }
    dp[k].clamp(0.0, 1.0)
}

/// Natural log of the Chernoff upper bound on `P(X >= k)`; zero (no bound) when
/// `k` does not exceed the mean.
pub fn chernoff_ln_upper(probabilities: &[f64], k: usize) -> f64 {
    if k == 0 {
        return 0.0;
    }
    let mean: f64 = probabilities.iter().sum();
    if k as f64 <= mean {
        return 0.0;
    }
    let derivative = |t: f64| -> f64 {
        let et = t.exp();
        probabilities
            .iter()
            .map(|&p| p * et / (1.0 - p + p * et))
            .sum()
    };
    let mut lo = 0.0;
    let mut hi = 100.0;
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if derivative(mid) < k as f64 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = (lo + hi) / 2.0;
    let et = t.exp();
    -t * k as f64
        + probabilities
            .iter()
            .map(|&p| (p * (et - 1.0)).ln_1p())
            .sum::<f64>()
}

/// Conservative Chernoff upper bound used when an exact depth-by-count DP
/// would exceed the declared work budget. A bound above alpha is unresolved.
pub fn chernoff_upper(probabilities: &[f64], k: usize) -> f64 {
    if k == 0 {
        return 1.0;
    }
    let ln = chernoff_ln_upper(probabilities, k);
    if ln == 0.0 {
        return 1.0;
    }
    ln.exp().clamp(0.0, 1.0)
}

/// Linear-space tails below this are recomputed in log space.
const LINEAR_TAIL_MIN: f64 = 1e-250;

/// `ln P(X >= k)` without underflow. `linear` is the already computed
/// [`poisson_binomial_tail`] for the same arguments; it is used (as `ln`) while
/// it is comfortably representable, and only smaller tails pay for the tilted
/// recomputation.
pub fn ln_poisson_binomial_tail(probabilities: &[f64], k: usize, linear: f64) -> f64 {
    if k == 0 {
        return 0.0;
    }
    if k > probabilities.len() {
        return f64::NEG_INFINITY;
    }
    if linear > LINEAR_TAIL_MIN {
        return linear.ln().min(0.0);
    }
    ln_tail_tilted(probabilities, k)
}

/// Exponentially tilted exact tail. With `q_i = p_i e^t / (1 - p_i + p_i e^t)`
/// and `t` chosen so the tilted mean is `k`,
/// `P(X >= k) = exp(K(t) - t k) * sum_{j >= k} P_q(X = j) e^{-t (j - k)}`,
/// where `K(t) = sum ln(1 - p_i + p_i e^t)`. The tilted pmf is centred on `k`,
/// so a plain linear-space DP over states `0..=k+W` is free of underflow where
/// it matters, and the weights `e^{-t (j-k)}` make `W ~ 40 / t` states enough
/// for double precision. Cost is `O(n (k + W))`, like the linear DP.
fn ln_tail_tilted(probabilities: &[f64], k: usize) -> f64 {
    let n = probabilities.len();
    let terms = || probabilities.iter().copied().filter(|&p| p > 0.0);
    if k == n {
        return terms().map(f64::ln).sum::<f64>().min(0.0);
    }
    // Tilted success probabilities as a function of u = e^{-t}.
    let mean_at = |t: f64| -> f64 {
        let u = (-t).exp();
        terms().map(|p| p / (p + (1.0 - p) * u)).sum()
    };
    let target = k as f64;
    let (mut lo, mut hi) = (0.0f64, 700.0f64);
    for _ in 0..100 {
        let mid = (lo + hi) / 2.0;
        if mean_at(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = (lo + hi) / 2.0;
    let u = (-t).exp();
    let q: Vec<f64> = probabilities
        .iter()
        .map(|&p| {
            if p > 0.0 {
                p / (p + (1.0 - p) * u)
            } else {
                0.0
            }
        })
        .collect();
    let cumulant: f64 = terms().map(|p| t + (p + (1.0 - p) * u).ln()).sum();
    let width = if t > 0.0 {
        ((40.0 / t).ceil() as usize + 10).min(n - k)
    } else {
        n - k
    };
    let top = k + width;
    let mut dp = vec![0.0f64; top + 1];
    dp[0] = 1.0;
    for (i, &qi) in q.iter().enumerate() {
        let reach = top.min(i + 1);
        for j in (1..=reach).rev() {
            dp[j] = dp[j] * (1.0 - qi) + dp[j - 1] * qi;
        }
        dp[0] *= 1.0 - qi;
    }
    let weighted: f64 = (k..=top).map(|j| dp[j] * (-t * (j - k) as f64).exp()).sum();
    (cumulant - t * target + weighted.ln()).min(0.0)
}

/// Hypergeometric masses relative to their mode. Adjacent-cell ratios avoid subtraction of
/// almost equal log-factorials and retain equally likely tables in the two-sided test.
struct Hypergeometric {
    n: u128,
    row: u128,
    col: u128,
    mode: u128,
}

impl Hypergeometric {
    // Scaling leaves space below the smallest representable normalized p-value. Even summing
    // 4 * usize::MAX omitted weights below 1e-280 contributes less than 1e-360 after division.
    const PEAK: f64 = 1e100;

    fn new(a: usize, b: usize, c: usize, d: usize) -> Self {
        let row = a as u128 + b as u128;
        let col = a as u128 + c as u128;
        let n = row + c as u128 + d as u128;
        let mode = (row + 1)
            .checked_mul(col + 1)
            .map_or_else(
                || (((row + 1) as f64 * (col + 1) as f64) / (n + 2) as f64) as u128,
                |product| product / (n + 2),
            )
            .clamp(row.saturating_sub(n - col), row.min(col));
        Self { n, row, col, mode }
    }

    /// Walk from the mode towards one end of the support, excluding the mode itself.
    fn side(&self, right: bool) -> impl Iterator<Item = (u128, f64)> + '_ {
        let (mut x, mut weight) = (self.mode, Self::PEAK);
        let end = if right {
            self.row.min(self.col)
        } else {
            self.row.saturating_sub(self.n - self.col)
        };
        std::iter::from_fn(move || {
            if x == end || weight < 1e-280 {
                return None;
            }
            let b = self.row - x;
            let c = self.col - x;
            let d = self.n - self.row - c;
            let ratio = if right {
                let r = (b as f64 * c as f64) / ((x + 1) as f64 * (d + 1) as f64);
                x += 1;
                r
            } else {
                let r = (x as f64 * d as f64) / ((b + 1) as f64 * (c + 1) as f64);
                x -= 1;
                r
            };
            weight *= ratio;
            Some((x, weight))
        })
    }

    fn probability(&self, selected: impl Fn(u128, f64) -> bool) -> f64 {
        let mut total = Self::PEAK;
        let mut tail = if selected(self.mode, Self::PEAK) {
            Self::PEAK
        } else {
            0.0
        };
        for (x, weight) in self.side(false).chain(self.side(true)) {
            total += weight;
            if selected(x, weight) {
                tail += weight;
            }
        }
        tail / total
    }
}

/// Two-sided Fisher exact test with fixed margins and probability ordering.
pub fn fisher_two_sided(a: usize, b: usize, c: usize, d: usize) -> f64 {
    let dist = Hypergeometric::new(a, b, c, d);
    let observed = a as u128;
    if observed == dist.mode {
        return 1.0;
    }
    let Some((_, weight)) = dist
        .side(observed > dist.mode)
        .find(|&(x, _)| x == observed)
    else {
        return 0.0;
    };
    // The relative tolerance includes symmetric ties after floating-point recurrence.
    dist.probability(|_, w| w <= weight * (1.0 + 1e-10))
}

/// Exact stratified form of [`fisher_two_sided`] for tables `[ref_fw, ref_rv,
/// alt_fw, alt_rv]`: with every stratum's margins fixed, the total alternate
/// forward count is a sum of independent hypergeometric counts; the p-value is
/// the probability of every total no more likely than the observed one.
pub fn stratified_exact(tables: &[[usize; 4]]) -> f64 {
    let n_max = tables.iter().map(|t| t.iter().sum()).max().unwrap_or(0);
    let mut lf = vec![0.0; n_max + 1];
    for i in 2..=n_max {
        lf[i] = lf[i - 1] + (i as f64).ln();
    }
    let choose = |a: usize, b: usize| lf[a] - lf[b] - lf[a - b];
    let (mut dist, mut offset, mut observed) = (vec![1.0f64], 0usize, 0usize);
    for t in tables {
        let n: usize = t.iter().sum();
        let fw = t[0] + t[2];
        let alt = t[2] + t[3];
        let (lo, hi) = (alt.saturating_sub(n - fw), alt.min(fw));
        let logs: Vec<f64> = (lo..=hi)
            .map(|x| choose(fw, x) + choose(n - fw, alt - x) - choose(n, alt))
            .collect();
        let top = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let pmf: Vec<f64> = logs.iter().map(|l| (l - top).exp()).collect();
        let total: f64 = pmf.iter().sum();
        let mut next = vec![0.0; dist.len() + pmf.len() - 1];
        for (i, &a) in dist.iter().enumerate() {
            for (j, &b) in pmf.iter().enumerate() {
                next[i + j] += a * b / total;
            }
        }
        dist = next;
        offset += lo;
        observed += t[2];
    }
    let at = dist[observed - offset];
    dist.iter()
        .filter(|&&q| q <= at * (1.0 + 1e-7))
        .sum::<f64>()
        .clamp(1e-300, 1.0)
}

/// Two-sided Cochran-Mantel-Haenszel test (with continuity correction) of the
/// alternate forward count over strata `[ref_fw, ref_rv, alt_fw, alt_rv]`.
pub fn mantel_haenszel(tables: &[[usize; 4]]) -> f64 {
    let (mut observed, mut expected, mut variance) = (0.0, 0.0, 0.0);
    for t in tables {
        let n = t.iter().sum::<usize>() as f64;
        let fw = (t[0] + t[2]) as f64;
        let alt = (t[2] + t[3]) as f64;
        observed += t[2] as f64;
        expected += alt * fw / n;
        if n > 1.0 {
            variance += alt * (n - alt) * fw * (n - fw) / (n * n * (n - 1.0));
        }
    }
    if variance <= 0.0 {
        return 1.0;
    }
    let deviation = ((observed - expected).abs() - 0.5).max(0.0);
    erfc(deviation / (2.0 * variance).sqrt()).clamp(1e-300, 1.0)
}

/// Complementary error function (Numerical Recipes' Chebyshev fit, relative
/// error below 1.2e-7 everywhere).
pub(crate) fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = -1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87 + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    let r = t * (-z * z + poly).exp();
    if x >= 0.0 {
        r
    } else {
        2.0 - r
    }
}

/// Two-sided exact binomial test of `k` successes in `n` trials with success probability `p`:
/// the probability of every outcome no more likely than `k`.
pub fn binomial_two_sided(k: usize, n: usize, p: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    let mut lf = vec![0.0; n + 1];
    for i in 2..=n {
        lf[i] = lf[i - 1] + (i as f64).ln();
    }
    let logp =
        |x: usize| lf[n] - lf[x] - lf[n - x] + x as f64 * p.ln() + (n - x) as f64 * (1.0 - p).ln();
    let observed = logp(k);
    (0..=n)
        .map(logp)
        .filter(|&lp| lp <= observed + 1e-10)
        .map(f64::exp)
        .sum::<f64>()
        .min(1.0)
}

/// One-sided Fisher exact test: the probability, with all margins fixed, of
/// at least `a` in the first cell of the 2x2 table `[[a, b], [c, d]]`.
pub fn fisher_upper(a: usize, b: usize, c: usize, d: usize) -> f64 {
    let dist = Hypergeometric::new(a, b, c, d);
    dist.probability(|x, _| x >= a as u128)
}

/// Wilson 95% score interval for `k` successes in `n` trials.
pub(crate) fn wilson(k: usize, n: usize) -> (f64, f64) {
    if n == 0 {
        return (0.0, 1.0);
    }
    let z = 1.96f64;
    let (k, n) = (k as f64, n as f64);
    let p = k / n;
    let denom = 1.0 + z * z / n;
    let centre = (p + z * z / (2.0 * n)) / denom;
    let half = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt() / denom;
    ((centre - half).max(0.0), (centre + half).min(1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_tail_matches_binomial() {
        let p = vec![0.1; 3];
        assert!((poisson_binomial_tail(&p, 2) - 0.028).abs() < 1e-12);
        assert!((poisson_binomial_tail(&p, 1) - 0.271).abs() < 1e-12);
    }
    #[test]
    fn bound_is_conservative() {
        let p = vec![0.01; 100];
        for k in 1..20 {
            assert!(chernoff_upper(&p, k) + 1e-12 >= poisson_binomial_tail(&p, k));
        }
    }
    fn ln_factorials(n: usize) -> Vec<f64> {
        let mut lf = vec![0.0; n + 1];
        for i in 2..=n {
            lf[i] = lf[i - 1] + (i as f64).ln();
        }
        lf
    }
    /// `ln P(X >= k)` for `Binomial(n, p)` by log-sum-exp over the pmf.
    fn ln_binomial_tail(n: usize, p: f64, k: usize) -> f64 {
        let lf = ln_factorials(n);
        let terms: Vec<f64> = (k..=n)
            .map(|j| lf[n] - lf[j] - lf[n - j] + j as f64 * p.ln() + (n - j) as f64 * (-p).ln_1p())
            .collect();
        let m = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        m + terms.iter().map(|x| (x - m).exp()).sum::<f64>().ln()
    }
    fn ln(probabilities: &[f64], k: usize) -> f64 {
        ln_poisson_binomial_tail(probabilities, k, poisson_binomial_tail(probabilities, k))
    }
    #[test]
    fn log_tail_matches_binomial_far_below_underflow() {
        // (n, p, k) with tails from about 1e-5 down to about 1e-1000.
        for &(n, p, k) in &[
            (100usize, 0.1f64, 30usize),
            (300, 0.01, 60),
            (1000, 1e-3, 150),
            (1000, 1e-3, 300),
            (2000, 1e-2, 400),
            (500, 1e-4, 250),
            (400, 0.05, 200),
            (2000, 1e-3, 450),
            (2000, 1e-3, 600),
        ] {
            let probs = vec![p; n];
            let want = ln_binomial_tail(n, p, k);
            let got = ln(&probs, k);
            assert!(
                (got - want).abs() <= 1e-9 * want.abs().max(1.0),
                "n={n} p={p} k={k}: {got} vs {want}"
            );
        }
        // The cases above must really reach the regime where the linear tail is zero.
        let deep = vec![1e-3; 1000];
        assert_eq!(poisson_binomial_tail(&deep, 300), 0.0);
        let l10 = ln(&deep, 300) / std::f64::consts::LN_10;
        assert!(l10 < -600.0 && l10 > -1500.0, "{l10}");
    }
    #[test]
    fn log_tail_covers_the_hundreds_and_thousand_digit_range() {
        let probs = vec![1e-3; 1000];
        for (k, lo, hi) in [(100usize, -250.0, -150.0), (200, -420.0, -350.0)] {
            let l10 = ln(&probs, k) / std::f64::consts::LN_10;
            assert!(l10 > lo && l10 < hi, "k={k}: {l10}");
        }
        // About 1e-1000 and beyond.
        let l10 = ln(&vec![1e-3; 2000], 600) / std::f64::consts::LN_10;
        assert!(l10 < -1000.0 && l10.is_finite(), "{l10}");
    }
    #[test]
    fn log_tail_matches_closed_forms_with_unequal_probabilities() {
        // All must succeed: the product of the probabilities.
        let probs = [1e-100, 1e-120, 1e-150, 1e-90];
        let want: f64 = probs.iter().map(|p: &f64| p.ln()).sum();
        assert!((ln(&probs, 4) - want).abs() < 1e-9 * want.abs());
        // At most one failure allowed: prod(p) * (1 + sum (1-p)/p).
        let probs = [1e-80, 2e-80, 5e-81, 1e-79, 3e-80];
        let prod: f64 = probs.iter().map(|p: &f64| p.ln()).sum();
        let odds: f64 = probs.iter().map(|p| (1.0 - p) / p).sum();
        let want = prod + (1.0 + odds).ln();
        assert!((ln(&probs, 4) - want).abs() < 1e-9 * want.abs());
        // Tilted and linear paths agree where both are representable.
        let probs: Vec<f64> = (0..200).map(|i| 1e-3 * (1.0 + (i % 7) as f64)).collect();
        for k in [20usize, 30, 40] {
            let linear = poisson_binomial_tail(&probs, k);
            assert!(linear > 1e-250);
            let tilted = ln_tail_tilted(&probs, k);
            assert!(
                (tilted - linear.ln()).abs() < 1e-9 * linear.ln().abs(),
                "{k}"
            );
        }
    }
    #[test]
    fn log_tail_is_monotone_and_bounded_by_chernoff() {
        let probs: Vec<f64> = (0..800).map(|i| 1e-4 * (1.0 + (i % 5) as f64)).collect();
        let mut previous = 0.0;
        for k in 1..400 {
            let v = ln(&probs, k);
            assert!(v <= previous + 1e-12, "k={k}: {v} > {previous}");
            assert!(v <= chernoff_ln_upper(&probs, k) + 1e-9, "k={k}");
            previous = v;
        }
        assert!(previous < -1000.0);
        assert_eq!(ln(&probs, 0), 0.0);
        assert_eq!(ln(&probs, 801), f64::NEG_INFINITY);
    }
    #[test]
    fn strand_test_is_symmetric() {
        assert!((fisher_two_sided(10, 10, 5, 5) - 1.0).abs() < 1e-12);
        assert!(fisher_two_sided(20, 20, 20, 0) < 0.001);
    }
    #[test]
    fn stratified_strand_tests_ignore_imbalance_shared_within_strata() {
        let one = [[30, 40, 2, 12]];
        assert!((stratified_exact(&one) - fisher_two_sided(30, 40, 2, 12)).abs() < 1e-9);
        // Each stratum one-sided, the reference too: pooled, the alternate looks biased.
        let strata = [[300, 10, 1, 0], [300, 290, 3, 3], [10, 300, 0, 15]];
        assert!(fisher_two_sided(610, 600, 4, 18) < 0.01);
        assert!(stratified_exact(&strata) > 0.5);
        let big = [
            [3000, 100, 10, 0],
            [3000, 2900, 300, 300],
            [100, 3000, 0, 150],
        ];
        assert!(fisher_two_sided(6100, 6000, 310, 450) < 1e-5);
        assert!(mantel_haenszel(&big) > 0.3);
        let biased = [[3000, 2900, 50, 500], [300, 290, 5, 50]];
        assert!(mantel_haenszel(&biased) < 1e-20);
        assert!((erfc(0.0) - 1.0).abs() < 1e-7 && (erfc(1.0) - 0.157_299_2).abs() < 1e-6);
    }
    #[test]
    fn fisher_includes_tied_tails_independently_of_orientation_and_depth() {
        // R fisher.test, including the table that changes a default STRAND_BIAS decision.
        for (a, b, c, d, expected) in [
            (49_973, 16, 49_987, 2, 0.001311041955173),
            (1_999_800_011, 99_988, 99_988, 13, 0.00201799317068),
        ] {
            for (w, x, y, z) in [(a, b, c, d), (c, d, a, b), (b, a, d, c), (a, c, b, d)] {
                assert!((fisher_two_sided(w, x, y, z) - expected).abs() < 1e-13);
            }
        }
        assert!((fisher_upper(13, 99_988, 99_988, 1_999_800_011) - 0.00201799317068).abs() < 1e-13);
    }

    #[test]
    fn fisher_matches_naive_and_handles_extreme_depth_in_constant_space() {
        let naive = |rf: usize, rr: usize, af: usize, ar: usize| -> f64 {
            let n = rf + rr + af + ar;
            let fw = rf + af;
            let alt = af + ar;
            let lf = ln_factorials(n);
            let choose = |a: usize, b: usize| lf[a] - lf[b] - lf[a - b];
            let logp = |x: usize| choose(fw, x) + choose(n - fw, alt - x) - choose(n, alt);
            let obs = logp(af);
            (alt.saturating_sub(n - fw)..=alt.min(fw))
                .map(logp)
                .filter(|&lp| lp <= obs + 1e-10)
                .map(f64::exp)
                .sum::<f64>()
                .min(1.0)
        };
        for &(rf, rr, af, ar) in &[
            (10usize, 10usize, 5usize, 5usize),
            (30, 40, 2, 12),
            (500, 490, 25, 45),
            (1000, 1000, 0, 10),
        ] {
            let got = fisher_two_sided(rf, rr, af, ar);
            let want = naive(rf, rr, af, ar);
            assert!(
                (got - want).abs() <= 1e-11,
                "({rf},{rr},{af},{ar}): {got} vs {want}"
            );
        }
        // Extreme depths (~3B total) previously tried to allocate ~24 GB; must complete in O(1) space.
        let balanced = fisher_two_sided(1_499_999_000, 1_000, 1_499_999_000, 1_000);
        assert!((balanced - 1.0).abs() < 1e-9, "balanced={balanced}");
        let skewed = fisher_two_sided(1_000_000_000, 500_000_000, 999_999_000, 500_001_000);
        assert!(skewed > 0.0 && skewed <= 1.0, "skewed={skewed}");
    }
}
