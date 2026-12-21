//! The allele-count tail test and filter bookkeeping shared by SNV and indel calling.

use crate::config::CallerConfig;
use crate::platform::PlatformTuning;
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
/// only mildly strand-skewed. The thresholds are `PlatformTuning::strand_alpha`,
/// `strand_min_share` and `strand_skew_sor`.
/// Whether a long-read allele shows a one-strand skew strong enough to be a
/// systematic pore error rather than sampling fluctuation.
///
/// `other_p` is the stratified Fisher p-value against the other molecules when the allele is a
/// minor allele (preventing biased minor alleles from diluting the site's expected strand split),
/// or `1.0` when the allele is in the majority.
pub(crate) fn long_strand_bias(
    strand: &crate::artifact::StrandResult,
    other_p: f64,
    sor_max: f64,
    tuning: &PlatformTuning,
) -> bool {
    let count = strand.informative_alt;
    let forward = strand.informative_alt_fw;
    if count == 0 {
        return false;
    }
    let one_strand_extreme = (forward == 0 || forward == count)
        && count >= 5
        && strand.sor > sor_max
        && (strand.site_balance < tuning.strand_min_share
            || stats::binomial_two_sided(forward, count, strand.expected_fw) < tuning.strand_alpha
            || other_p < tuning.strand_alpha);
    one_strand_extreme
        || ((strand.sor > tuning.strand_skew_sor || strand.site_balance < tuning.strand_min_share)
            && (stats::binomial_two_sided(forward, count, strand.expected_fw) < tuning.strand_alpha
                || other_p < tuning.strand_alpha))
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
    use crate::artifact::StrandTable;
    use crate::config::ReadKind;
    use crate::preflight::{Chemistry, Platform};

    fn nanopore() -> PlatformTuning {
        PlatformTuning::new(ReadKind::Long, Platform::Nanopore, Chemistry::Unspecified)
    }

    fn check_unstratified(
        count: usize,
        forward: usize,
        depth: usize,
        site_forward_count: usize,
        sor: f64,
    ) -> bool {
        let expected_fw = site_forward_count as f64 / depth as f64;
        let reverse = count - forward;
        let balance = (forward as f64 / (count as f64 * expected_fw))
            .min(reverse as f64 / (count as f64 * (1.0 - expected_fw)))
            .clamp(0.0, 1.0);
        let site_balance = if balance.is_nan() { 1.0 } else { balance };
        let res = crate::artifact::StrandResult {
            p: 1.0,
            sor,
            balance: site_balance,
            informative_alt: count,
            informative_alt_fw: forward,
            expected_fw,
            site_balance,
        };
        long_strand_bias(&res, 1.0, 3.0, &nanopore())
    }

    fn from_table(strata: &[(u64, usize, usize, usize, usize)]) -> (crate::artifact::StrandResult, bool) {
        let mut table = StrandTable::default();
        let (mut other_tot, mut alt_tot) = (0usize, 0usize);
        for &(stratum, ref_fw, ref_rv, alt_fw, alt_rv) in strata {
            other_tot += ref_fw + ref_rv;
            alt_tot += alt_fw + alt_rv;
            for _ in 0..ref_fw {
                table.add(stratum, false, false);
            }
            for _ in 0..ref_rv {
                table.add(stratum, true, false);
            }
            for _ in 0..alt_fw {
                table.add(stratum, false, true);
            }
            for _ in 0..alt_rv {
                table.add(stratum, true, true);
            }
        }
        let r = table.test();
        let other_p = if alt_tot > other_tot { 1.0 } else { r.p };
        let flag = long_strand_bias(&r, other_p, 3.0, &nanopore());
        (r, flag)
    }

    #[test]
    fn long_strand_bias_flags_one_strand_errors_and_spares_balanced_minor_alleles() {
        // Low-count strictly one-stranded (6:0, SOR=3.91) and biased moderate-count (9:30,
        // SOR=2.36) calls are still caught without a count < 30 cutoff.
        assert!(check_unstratified(6, 6, 120, 58, 3.91));
        assert!(check_unstratified(39, 9, 400, 192, 2.36));
        assert!(check_unstratified(39, 9, 400, 175, 2.36));

        // Two-stranded minor alleles at slightly skewed sites are not filtered.
        assert!(!check_unstratified(16, 7, 100, 75, 0.50));
        assert!(!check_unstratified(25, 17, 125, 45, 1.72));
        assert!(!check_unstratified(24, 16, 120, 48, 1.29));
    }

    #[test]
    fn long_strand_bias_respects_amplicon_stratification() {
        // Amplicon-dropout true variant: stranded in stratum 1 only, where both alt and ref
        // are forward-skewed; pooled looks biased, stratified is spared.
        let (_, pooled_dropout) = from_table(&[(0, 210, 210, 50, 2)]);
        assert!(pooled_dropout);
        let (_, stratified_dropout) = from_table(&[(1, 200, 10, 50, 2), (2, 10, 200, 0, 0)]);
        assert!(!stratified_dropout);

        // Genuine one-strand pore error within a balanced amplicon, even with another
        // uninvolved skewed amplicon present, is caught.
        let (_, pore_error) = from_table(&[(1, 100, 100, 20, 0), (2, 200, 0, 0, 0)]);
        assert!(pore_error);

        // Balanced high-AF / consensus variant with one-stranded reference errors is spared.
        let (_, consensus_variant) = from_table(&[(1, 14, 0, 460, 470)]);
        assert!(!consensus_variant);

        // Fixed 100% variant on a one-stranded amplicon has no informative strata and is spared.
        let (fixed_res, fixed_flag) = from_table(&[(1, 0, 0, 50, 0)]);
        assert_eq!(fixed_res.informative_alt, 0);
        assert!(!fixed_flag);
    }
}
