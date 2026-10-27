//! Exact Poisson-binomial tails and strand contingency tests.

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

/// Conservative Chernoff upper bound used when an exact depth-by-count DP
/// would exceed the declared work budget. A bound above alpha is unresolved.
pub fn chernoff_upper(probabilities: &[f64], k: usize) -> f64 {
    if k == 0 {
        return 1.0;
    }
    let mean: f64 = probabilities.iter().sum();
    if k as f64 <= mean {
        return 1.0;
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
    let log_bound = -t * k as f64
        + probabilities
            .iter()
            .map(|&p| (p * (et - 1.0)).ln_1p())
            .sum::<f64>();
    log_bound.exp().clamp(0.0, 1.0)
}

/// Two-sided Fisher exact test with the usual probability-ordering definition.
pub fn fisher_two_sided(ref_fw: usize, ref_rv: usize, alt_fw: usize, alt_rv: usize) -> f64 {
    let n = ref_fw + ref_rv + alt_fw + alt_rv;
    if n == 0 {
        return 1.0;
    }
    let fw = ref_fw + alt_fw;
    let alt = alt_fw + alt_rv;
    let min_x = alt.saturating_sub(n - fw);
    let max_x = alt.min(fw);
    let mut lf = vec![0.0; n + 1];
    for i in 2..=n {
        lf[i] = lf[i - 1] + (i as f64).ln();
    }
    let choose = |a: usize, b: usize| -> f64 { lf[a] - lf[b] - lf[a - b] };
    let logp = |x: usize| -> f64 { choose(fw, x) + choose(n - fw, alt - x) - choose(n, alt) };
    let observed = logp(alt_fw);
    let mut sum = 0.0;
    for x in min_x..=max_x {
        let lp = logp(x);
        if lp <= observed + 1e-10 {
            sum += lp.exp();
        }
    }
    sum.min(1.0)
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
    #[test]
    fn strand_test_is_symmetric() {
        assert!((fisher_two_sided(10, 10, 5, 5) - 1.0).abs() < 1e-12);
        assert!(fisher_two_sided(20, 20, 20, 0) < 0.001);
    }
}
