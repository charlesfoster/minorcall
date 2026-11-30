//! VCF header text.

use crate::artifact;
use crate::config::{CallerConfig, ReadKind};
use crate::reference::Reference;
use crate::summary::DepthCapSummary;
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
        "Upper-tail probability, or a conservative bound on it, of the alternate molecule count under the error null; conservatively floored at 1e-30 for BCF Float round trips",
    ),
    (
        "PCORR",
        "A",
        "Float",
        "Bonferroni-corrected PERR capped at one",
    ),
    (
        "QVAL",
        "A",
        "Float",
        "Benjamini-Hochberg q-value of PERR over every tested allele of its kind (SNVs over three alleles per tested base, indels over their own tests); reported only: the PASS decision uses PCORR (Bonferroni). Its guarantee holds only where the null is well calibrated, which is not so in the tail for recurrent errors, so a call at q below 0.05 but PCORR above it can be false",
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
        "Two-sided strand-bias p-value against the reference (SNVs) or other (indels) molecules: Fisher exact, or with --primers stratified by amplicon (exact with up to 200 alternate molecules, Cochran-Mantel-Haenszel above)",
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
    ("IEQ", "A", "Float", "Indels: Phred of the sample's error rate for this class of event (kind, length, and homopolymer or tandem context), fitted on other reference blocks"),
    ("INULL", "A", "String", "Indel null source: CLASSIFIED_CF for exact-allele molecule decisions or CIGAR_CF for retained alignment-gap calibration; fitted on other reference blocks"),
    ("INULL_NSITES", "A", "Integer", "CLASSIFIED_CF: distinct training reference coordinates for its variance stratum after withholding this fold; below 100 the variance is borrowed"),
    ("REALN", "A", "Integer", "Indels: alternate molecules whose alignment does not show the allele but whose bases fit it and not the reference"),
    ("UNDECIDED", "1", "Integer", "Indels: molecules at the site left out of DP because they fit the allele and its absence about equally or their mates disagree"),
    ("LINK", "1", "String", "Linkage rescue: nearby SNV position, indel reads with its alternate allele / indel reads, other reads with it / other reads, corrected p"),
    ("LINKX", "1", "String", "SNVs: exempt from the filters in LINKXF by linkage to a partner allele on the same molecules (nearby on short reads; >=20 bp away and two-stranded on long reads): partner position and base, alternate molecules carrying it / alternate molecules over it, other molecules carrying it / other molecules over it, corrected p"),
    ("LINKXF", "1", "String", "SNVs: the filters LINKX lifted (STRAND_BIAS, READ_END, ERROR_TEST), joined with ampersands"),
    ("VARIANT_TYPE", "1", "String", "Indel type INS or DEL"),
    ("HRUN", "1", "Integer", "Indels: length of the reference homopolymer run that starts at the first base after the VCF anchor, to filter slippage-prone events (for example INFO/HRUN>=3)"),
    ("HRUNB", "1", "String", "Indels: the base of that run; an insertion or deletion made of this base extends or shortens the run"),
    ("SD", "1", "Integer", "SNVs: molecules with a deletion spanning this base. They have no base here, so they are not in DP/AD/AF; present only when there are some"),
    ("AFALL", "A", "Float", "SNVs: alternate molecules over DP plus SD, the fraction of all molecules over the site; present only when SD is"),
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
        "Strand imbalance (within amplicons, with --primers): SBP below strand alpha and, unless the strand test is fisher, SOR above sor_max; SNVs linked to a nearby allele are exempt (LINKX)",
    ),
    (
        "READ_END",
        "SNVs: the alternate bases lie nearer the read ends than the other molecules' bases at the site, of the same amplicons with --primers (ENDP at most 0.001 and ENDD below half of ENDB); SNVs linked to a nearby allele are exempt (LINKX)",
    ),
    (
        "STAT_UNRESOLVED",
        "Conservative statistical bound cannot decide significance",
    ),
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
    depth_capping: Option<DepthCapSummary>,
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
        writeln!(
            out,
            "##minorcall_indel_bonferroni_tests={}",
            ntests / 3 * crate::indel_model::FAMILIES_PER_SITE
        )?;
        writeln!(out, "##minorcall_indel_evidence=read_haplotype_comparison")?;
        writeln!(
            out,
            "##minorcall_experimental_indel_calibration={}",
            cfg.experimental_indel_calibration
        )?;
        writeln!(out, "##minorcall_max_indel_len={}", cfg.max_indel_len)?;
    }
    writeln!(out, "##minorcall_min_mapq={}", cfg.min_mapq)?;
    writeln!(
        out,
        "##minorcall_snv_dispersion_censor_multiplier={}",
        cfg.tuning.snv_dispersion_censor_multiplier
    )?;
    writeln!(out, "##minorcall_min_baseq={}", cfg.min_baseq)?;
    writeln!(out, "##minorcall_min_depth={}", cfg.min_depth)?;
    writeln!(out, "##minorcall_max_depth={}", cfg.max_depth)?;
    if let Some(dc) = depth_capping.filter(|dc| dc.capped_bins > 0) {
        writeln!(out, "##minorcall_depth_capped=true")?;
        writeln!(out, "##minorcall_peak_raw_depth={}", dc.peak_raw_depth)?;
    }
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
    if !cfg.controls.is_empty() {
        writeln!(out, "##minorcall_controls={}", cfg.controls.len())?;
        writeln!(out, "##INFO=<ID=CTRL,Number=1,Type=String,Description=\"Control samples, for alleles passing every other filter: absent (a control carrying the allele at half the sample's fraction would show more of it, p < 0.01), present (a control shows it and may carry it at a comparable fraction), or unclear (too shallow to say)\">")?;
        writeln!(out, "##INFO=<ID=CDP,Number=1,Type=Integer,Description=\"Molecules at the site in the control that shows the most of the allele\">")?;
        writeln!(out, "##INFO=<ID=CAD,Number=A,Type=Integer,Description=\"Molecules with the allele in that control\">")?;
        writeln!(out, "##FILTER=<ID=IN_CONTROL,Description=\"A control sample also shows the allele and may carry it at a comparable fraction\">")?;
    }
    let long_reads = cfg.reads == ReadKind::Long;
    let long_indels = long_reads && cfg.call_indels;
    for (id, description) in FILTERS {
        if long_reads && *id == "STRAND_BIAS" {
            writeln!(out, "##FILTER=<ID={id},Description=\"{description}. Long reads also: forward/reverse split against the strand ratio of all molecules at the site (standardised to the alternate molecules' amplicons with --primers), two-sided binomial p below {}, when SOR exceeds {} or one strand holds under {} of the molecules that ratio predicts\">", cfg.tuning.strand_alpha, cfg.tuning.strand_skew_sor, cfg.tuning.strand_min_share)?;
        } else {
            writeln!(out, "##FILTER=<ID={id},Description=\"{description}\">")?;
        }
    }
    if long_reads {
        writeln!(out, "##FILTER=<ID=SPANNING_DEL,Description=\"Long reads: at least {:.0}% of covering molecules delete the site or are skipped beside an alignment indel while the alternate fraction over all molecules is below {}, or the substitution matches the shifted boundary base of a common short indel (<=3 bp, AF>=12%) at <=45% of its fraction\">", crate::snv_caller::LONG_SPANNING_DEL_MIN_SHARE * 100.0, crate::snv_caller::LONG_SPANNING_DEL_MAX_AF)?;
    } else {
        writeln!(out, "##FILTER=<ID=SPANNING_DEL,Description=\"Short reads: at least {:.0}% of covering molecules delete the site while the alternate fraction over all molecules is below {}\">", crate::snv_caller::SHORT_SPANNING_DEL_MIN_SHARE * 100.0, crate::snv_caller::SHORT_SPANNING_DEL_MAX_AF)?;
    }
    if long_indels {
        writeln!(out, "##FILTER=<ID=MESSY_LOCUS,Description=\"Long reads: at least {:.0}% of covering molecules fit neither the reference nor this allele (OD/DP) and more than twice as many molecules carry other haplotypes as carry this allele\">", cfg.tuning.messy_other_share * 100.0)?;
        writeln!(out, "##FILTER=<ID=SMALL_INDEL_NEEDS_CONTROL,Description=\"Long reads: an indel of one or two bases below 40% recurs at the same sites; it passes only where a control (--control) is deep enough to clear it (CTRL=absent), where its reads are those of one haplotype (HLINK), in a homopolymer run where RLAF puts at least {} of the molecules at its length or more than RLMIN (with RLLR at least {}), or outside homopolymers with IEQ at least {}, AF at least {:.0}%, OD/DP at most {}, and no >=3-base homopolymer within 2 bases; a classifier-matched null with at least 100 training sites and no common substitution in that local context may instead clear the corrected statistical tests and the 95% Wilson upper read-sampling bound against the AF floor, retaining the OD/DP and homopolymer guards\">", crate::run_length::MAJOR_AF, crate::run_length::MIN_LR, cfg.tuning.clean_min_ieq, cfg.tuning.clean_min_af * 100.0, cfg.tuning.clean_max_od_frac)?;
        writeln!(out, "##INFO=<ID=RLAF,Number=1,Type=Float,Description=\"Long reads, an indel of one or two bases of a homopolymer run: estimated share of molecules whose run has the allele's length, from the run length every read spanning the run shows and the sample's own distribution of the lengths reads show at runs of that base and length\">")?;
        writeln!(out, "##INFO=<ID=RLLR,Number=1,Type=Float,Description=\"Long reads: twice the log-likelihood gain of the run-length estimate from allowing molecules with the allele's length\">")?;
        writeln!(out, "##INFO=<ID=RLMIN,Number=1,Type=Float,Description=\"Long reads: the RLAF a minor allele needs to pass without a control: in runs of up to {} bases, {} (2-base runs) or {} (3 to 6-base runs) or {} times the {} quantile of the estimated share of that length change at runs of that length (2, 3, 4 or more) whose molecules mostly have the reference length, whichever is larger; in longer runs {}\">", crate::run_length::MINOR_MAX_RUN, crate::run_length::MINOR_AF, crate::run_length::MINOR_AF_RUN3, crate::run_length::TAIL_FACTOR, crate::run_length::NULL_QUANTILE, crate::run_length::MAJOR_AF)?;
        writeln!(out, "##INFO=<ID=HLINK,Number=1,Type=String,Description=\"Long reads: an indel of one or two bases below 40% that passed by linkage to a haplotype instead of a control. PARTNER:a/b:c/d:r:p, where PARTNER is the partner allele (one-based position, then a base, or +/- and the bases of a partner indel, after ~ when the group is the reads without that indel), a of the b reads of that group carry the indel, c of the d other reads at the partner carry it and r of them fit the reference at the indel, and p is the one-sided Fisher p corrected for the partners examined and the candidate indels of one or two bases\">")?;
        writeln!(out, "##FILTER=<ID=SHIFTED_ALLELE,Description=\"Long reads: within 10 bases of an indel in at least 50% of the reads and at most a fifth of its share of the reads, the same event placed a few bases apart (same kind and length, haplotypes at most 2 bases apart) or another length or position of it (a haplotype fewer edits from that indel's than from the reference); or in a homopolymer run whose molecules mostly have another length, at most a fifth of that length's share (RLAF)\">")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    )?;
    Ok(())
}
