//! VCF header text.

use crate::artifact;
use crate::config::CallerConfig;
use crate::reference::Reference;
use anyhow::Result;
use std::io::Write;

/// INFO fields: id, Number, Type, Description.
const INFOS: &[(&str, &str, &str, &str)] = &[
    (
        "DP",
        "1",
        "Integer",
        "Usable molecule depth after overlap collapse",
    ),
    (
        "AD",
        "R",
        "Integer",
        "Reference then listed alternate molecule depths; excludes other alleles",
    ),
    (
        "OD",
        "1",
        "Integer",
        "Depth of other observed alleles at this site",
    ),
    (
        "AF",
        "A",
        "Float",
        "Alternate molecule fraction among usable molecules",
    ),
    (
        "PERR",
        "A",
        "Float",
        "SNV allele-count or indel event-type upper-tail probability or conservative bound under the error null; conservatively floored at 1e-30 for BCF Float round trips",
    ),
    (
        "PCORR",
        "A",
        "Float",
        "Bonferroni-corrected PERR capped at one",
    ),
    (
        "LPERR",
        "A",
        "Float",
        "Unfloored -log10 of the PERR null tail for ranking, finite far below 1e-30; the log of the conservative bound for CHERNOFF_UPPER; with the context model's site-level variation it is the exact tail times the negative-binomial to Poisson tail ratio, so it can exceed -log10(PERR) where PERR is floored",
    ),
    (
        "PMETHOD",
        "A",
        "String",
        "EXACT Poisson-binomial tail or CHERNOFF_UPPER bound",
    ),
    (
        "SBP",
        "A",
        "Float",
        "Two-sided Fisher strand-bias p-value against reference molecules",
    ),
    (
        "SAF",
        "A",
        "Integer",
        "Forward-strand alternate molecule count",
    ),
    (
        "SAR",
        "A",
        "Integer",
        "Reverse-strand alternate molecule count",
    ),
    (
        "MBQ",
        "A",
        "Float",
        "Mean alternate base-call Phred quality",
    ),
    ("MMQ", "A", "Float", "Mean alternate mapping Phred quality"),
    (
        "MAQ",
        "A",
        "Float",
        "Mean alternate alignment-contribution Phred quality",
    ),
    ("MIQ", "A", "Float", "Mean alternate BI or BD indel Phred quality"),
    ("MIAQ", "A", "Float", "Mean alternate ai or ad indel-alignment Phred quality; missing when no alternate molecule has one"),
    ("RAWPOS", "1", "Integer", "One-based pileup anchor before indel left normalization"),
    ("LINK", "1", "String", "Linkage rescue: nearby SNV position, indel reads with its alternate allele / indel reads, other reads with it / other reads, corrected p"),
    ("VARIANT_TYPE", "1", "String", "Indel type INS or DEL"),
    ("HRUN", "1", "Integer", "Indels: length of the reference homopolymer run that starts at the first base after the VCF anchor, to filter slippage-prone events (for example INFO/HRUN>=3)"),
    ("HRUNB", "1", "String", "Indels: the base of that run; an insertion or deletion made of this base extends or shortens the run"),
    ("SD", "1", "Integer", "SNVs: molecules with a deletion spanning this base. They have no base here, so they are not in DP/AD/AF; present only when there are some"),
    ("AFALL", "A", "Float", "SNVs: alternate molecules over DP plus SD, the fraction of all molecules over the site; present only when SD is"),
    (
        "UNSCORED",
        "A",
        "Integer",
        "Indel molecules excluded from DP/AD for missing or discordant evidence that could support or contradict this allele",
    ),
    (
        "AS_FILTER",
        "A",
        "String",
        "Per-alternate filters joined with ampersands; PASS means all tests passed",
    ),
];

/// FORMAT fields: id, Number, Type, Description.
const FORMATS: &[(&str, &str, &str, &str)] = &[
    ("DP", "1", "Integer", "Usable molecule depth"),
    (
        "AD",
        "R",
        "Integer",
        "Reference then listed alternate molecule depths; excludes other alleles",
    ),
    (
        "OD",
        "1",
        "Integer",
        "Depth of other observed alleles at this site",
    ),
    ("AF", "A", "Float", "Alternate molecule fraction"),
];

/// FILTER ids and descriptions.
const FILTERS: &[(&str, &str)] = &[
    (
        "LOW_DEPTH",
        "Usable molecule depth is below the configured minimum",
    ),
    (
        "LOW_ALT",
        "Alternate molecule count is below the configured minimum",
    ),
    (
        "LOW_AF",
        "Alternate molecule fraction is below the configured minimum allele fraction (--min-af)",
    ),
    (
        "ERROR_TEST",
        "Bonferroni-corrected sequencing-error test exceeds alpha",
    ),
    (
        "STRAND_BIAS",
        "Strand imbalance: two-sided Fisher p-value below strand alpha and, unless the strand test is fisher, SOR above sor_max",
    ),
    (
        "STAT_UNRESOLVED",
        "Conservative statistical bound cannot decide significance",
    ),
    ("INDEL_QUALITY_INCOMPLETE", "Molecules excluded for missing indel quality or discordant mate evidence could change whether this allele passes"),
    ("NO_ALIGNMENT_QUALITY", "Supported only by events beyond the ai/ad limit, scored from CIGAR, BI/BD and MAPQ without alignment quality"),
    ("ALIGNMENT_AMBIGUITY", "Equivalent normalized indel appears at multiple raw alignment anchors"),
];

fn write_fields<'a>(
    out: &mut impl Write,
    kind: &str,
    fields: impl Iterator<Item = &'a (&'a str, &'a str, &'a str, &'a str)>,
) -> Result<()> {
    for (id, number, typ, description) in fields {
        writeln!(
            out,
            "##{kind}=<ID={id},Number={number},Type={typ},Description=\"{description}\">"
        )?;
    }
    Ok(())
}

pub(crate) fn write_header(
    out: &mut impl Write,
    order: &[String],
    reference: &Reference,
    ntests: u64,
    sample: &str,
    cfg: &CallerConfig,
) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.5")?;
    writeln!(
        out,
        "##source=minorcall-{}+{}",
        env!("CARGO_PKG_VERSION"),
        env!("MINORCALL_BUILD")
    )?;
    writeln!(out, "##minorcall_bonferroni_tests={ntests}")?;
    writeln!(
        out,
        "##minorcall_filter_policy={}",
        if cfg.emit_filtered {
            "all_candidates"
        } else {
            "pass_only"
        }
    )?;
    if cfg.call_indels {
        writeln!(out, "##minorcall_indel_bonferroni_tests={}", ntests / 3 * 2)?;
        writeln!(out, "##minorcall_indel_quality=BI_BD_plus_ai_ad")?;
        writeln!(out, "##minorcall_max_indel_len={}", cfg.max_indel_len)?;
        writeln!(out, "##minorcall_max_indel_shift={}", cfg.max_indel_shift)?;
    }
    writeln!(out, "##minorcall_min_mapq={}", cfg.min_mapq)?;
    writeln!(out, "##minorcall_min_baseq={}", cfg.min_baseq)?;
    writeln!(out, "##minorcall_min_depth={}", cfg.min_depth)?;
    writeln!(out, "##minorcall_min_alt_count={}", cfg.min_alt_count)?;
    // Always recorded, including 0 (no floor), so a reader of the VCF can tell.
    writeln!(out, "##minorcall_min_af={}", cfg.min_af)?;
    if let Some(t) = cfg.genotype_min_af {
        writeln!(out, "##minorcall_genotype_min_af={t}")?;
    }
    if cfg.call_indels && (cfg.min_af > 0.0 || cfg.min_af_indel > 0.0) {
        writeln!(out, "##minorcall_min_af_indel={}", cfg.min_af_indel)?;
    }
    if let Some(profile) = cfg.profile {
        writeln!(out, "##minorcall_profile={profile}")?;
    }
    writeln!(out, "##minorcall_alpha={}", cfg.alpha)?;
    writeln!(out, "##minorcall_strand_alpha={}", cfg.strand_alpha)?;
    writeln!(
        out,
        "##minorcall_strand_test={}",
        cfg.artifact.strand_test.name()
    )?;
    if cfg.artifact.strand_test != artifact::StrandTest::Fisher {
        writeln!(out, "##minorcall_sor_max={}", cfg.artifact.sor_max)?;
    }
    writeln!(
        out,
        "##minorcall_overlap_policy=collapse_agreeing_mates_discard_discordant"
    )?;
    for id in order {
        writeln!(out, "##contig=<ID={id},length={}>", reference[id].len())?;
    }
    write_fields(out, "INFO", INFOS.iter().chain(artifact::INFO_HEADER))?;
    write_fields(out, "FORMAT", FORMATS.iter())?;
    if cfg.genotype_min_af.is_some() {
        writeln!(
            out,
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid genotype for bcftools consensus: 1 if the alternate fraction is at least --genotype-min-af, else 0. Not a genotype call of an individual\">"
        )?;
    }
    for (id, description) in FILTERS {
        writeln!(out, "##FILTER=<ID={id},Description=\"{description}\">")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    )?;
    Ok(())
}
