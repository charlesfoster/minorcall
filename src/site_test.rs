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
