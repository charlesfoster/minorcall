//! The allele-count tail test and filter bookkeeping shared by SNV and indel calling.

use crate::config::CallerConfig;
use crate::stats;
use crate::summary::CallSummary;

/// The haploid genotype to write for an allele, if genotypes were asked for.
pub(crate) fn genotype(cfg: &CallerConfig, count: usize, depth: usize) -> Option<&'static str> {
    let min_af = cfg.genotype_min_af?;
    Some(if count as f64 / depth as f64 >= min_af {
        "1"
    } else {
        "0"
    })
}

/// FORMAT keys and the leading sample text for a record: a haploid `GT` comes first when present.
pub(crate) fn format_keys(genotype: Option<&'static str>) -> (&'static str, String) {
    match genotype {
        Some(g) => ("GT:DP:AD:OD:AF", format!("{g}:")),
        None => ("DP:AD:OD:AF", String::new()),
    }
}

/// The floored tail, its method, and the natural log of the unfloored tail
/// (the Chernoff bound's log for `CHERNOFF_UPPER`).
pub(crate) fn candidate_test(probs: &[f64], count: usize) -> (f64, &'static str, f64) {
    if probs.len().saturating_mul(count) <= 20_000_000 {
        let exact = stats::poisson_binomial_tail(probs, count);
        (
            exact.max(1e-30),
            "EXACT",
            stats::ln_poisson_binomial_tail(probs, count, exact),
        )
    } else {
        (
            stats::chernoff_upper(probs, count).max(1e-30),
            "CHERNOFF_UPPER",
            stats::chernoff_ln_upper(probs, count),
        )
    }
}

/// `-log10` of a tail from its natural log, never below that of the reported
/// (floored, possibly widened) `p`, and never negative zero.
pub(crate) fn lperr_from_ln(ln_p: f64, reported_p: f64) -> f64 {
    let v = (-ln_p / std::f64::consts::LN_10).max(-reported_p.log10());
    if v > 0.0 {
        v
    } else {
        0.0
    }
}

/// True when a candidate's statistical tests all passed, so it is worth the
/// extra artefact assessment.
pub(crate) fn is_significant(filters: &[&str]) -> bool {
    !filters.iter().any(|f| {
        matches!(
            *f,
            "LOW_DEPTH" | "LOW_ALT" | "ERROR_TEST" | "STAT_UNRESOLVED"
        )
    })
}

/// Count artefact-filter hits, and those where it is the allele's only filter.
pub(crate) fn tally_artifact_filters(summary: &mut CallSummary, filters: &[&'static str]) {
    for &f in filters {
        if matches!(f, "STRAND_BIAS" | "READ_END") {
            *summary.artifact_filtered.entry(f.to_owned()).or_default() += 1;
            if filters.len() == 1 {
                *summary
                    .artifact_sole_filter
                    .entry(f.to_owned())
                    .or_default() += 1;
            }
        }
    }
}

/// Filters from the depth, count, error and strand tests, the same for SNVs and
/// indels. `corrected` is the Bonferroni-corrected tail.
pub(crate) fn statistical_filters(
    cfg: &CallerConfig,
    depth: usize,
    count: usize,
    method: &str,
    corrected: f64,
    strand_p: f64,
    sor: f64,
) -> Vec<&'static str> {
    let mut filters = Vec::new();
    if depth < cfg.min_depth {
        filters.push("LOW_DEPTH");
    }
    if count < cfg.min_alt_count {
        filters.push("LOW_ALT");
    }
    if method == "CHERNOFF_UPPER" && corrected > cfg.alpha {
        filters.push("STAT_UNRESOLVED");
    } else if corrected > cfg.alpha {
        filters.push("ERROR_TEST");
    }
    if cfg.artifact.strand_flag(strand_p, sor, cfg.strand_alpha) {
        filters.push("STRAND_BIAS");
    }
    filters
}

/// Long reads: systematic pore errors lean strongly to one strand relative to
/// the reads covering the site, whereas an arbitrary low-count cutoff filters
/// genuinely two-stranded minor alleles (`7:9`, `16:8`, `17:8`) when a site is
/// only mildly strand-skewed.
pub(crate) const LONG_STRAND_ALPHA: f64 = 0.05;
pub(crate) const LONG_STRAND_MIN_SHARE: f64 = 0.5;
pub(crate) const LONG_STRAND_SKEW_SOR: f64 = 2.0;

/// Whether a long-read allele shows a one-strand skew strong enough to be a
/// systematic pore error rather than sampling fluctuation.
pub(crate) fn long_strand_bias(
    count: usize,
    forward: usize,
    depth: usize,
    site_forward_count: usize,
    sor: f64,
) -> bool {
    if depth == 0 || count == 0 {
        return false;
    }
    let reverse = count.saturating_sub(forward);
    let site_forward = site_forward_count as f64 / depth as f64;
    let expected = count as f64 * site_forward;
    let large = (forward as f64) < LONG_STRAND_MIN_SHARE * expected
        || (reverse as f64) < LONG_STRAND_MIN_SHARE * (count as f64 - expected);
    (sor > LONG_STRAND_SKEW_SOR || large)
        && stats::binomial_two_sided(forward, count, site_forward) < LONG_STRAND_ALPHA
}

/// The strand odds ratio and, for statistically significant alleles, the
/// artefact assessment from `assess`, as INFO text.
pub(crate) fn artifact_info(
    summary: &mut CallSummary,
    sor: f64,
    filters: &[&str],
    assess: impl FnOnce() -> String,
) -> String {
    let mut info = format!("SOR={sor:.3}");
    if is_significant(filters) {
        info.push(';');
        info.push_str(&assess());
        summary.artifact_assessed_alleles += 1;
    }
    info
}

/// The FILTER column and the AS_FILTER value for an allele's sorted filters.
pub(crate) fn filter_fields(filters: &[&str]) -> (String, String) {
    if filters.is_empty() {
        ("PASS".to_owned(), "PASS".to_owned())
    } else {
        let filter = filters.join(";");
        let per_allele = filter.replace(';', "&");
        (filter, per_allele)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_strand_bias_flags_one_strand_errors_and_spares_balanced_minor_alleles() {
        // Low-count strictly one-stranded (6:0, SOR=3.91) and biased moderate-count (9:30,
        // SOR=2.36) calls are still caught without a count < 30 cutoff.
        assert!(long_strand_bias(6, 6, 120, 58, 3.91));
        assert!(long_strand_bias(39, 9, 400, 192, 2.36));
        assert!(long_strand_bias(39, 9, 400, 175, 2.36));

        // Two-stranded minor alleles at slightly skewed sites are not filtered.
        assert!(!long_strand_bias(16, 7, 100, 75, 0.50));
        assert!(!long_strand_bias(25, 17, 125, 45, 1.72));
        assert!(!long_strand_bias(24, 16, 120, 48, 1.29));
    }
}
