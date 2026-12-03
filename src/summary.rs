//! Run-level counters reported in the audit.

use crate::{indel_model, noise_floor, snv_model, ContextSummary};
use serde::Serialize;
use std::collections::BTreeMap;

/// Deterministic local depth capping applied during calling.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct DepthCapSummary {
    pub cap: usize,
    pub peak_raw_depth: u64,
    pub capped_bins: u64,
}

/// Run-level counters. Candidate and filter evidence is also retained in VCF INFO.
#[derive(Clone, Debug, Default, Serialize)]
pub struct CallSummary {
    pub callable_reference_bases: u64,
    /// Reference bases inside the targets that are neither A, C, G, T nor N (IUPAC ambiguity
    /// codes): nothing can be called there.
    pub ambiguous_reference_bases: u64,
    /// Callable bases with at least `--min-depth` reads; the family the tests are corrected over.
    pub tested_reference_bases: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub depth_capping: Option<DepthCapSummary>,
    pub visited_sites: u64,
    /// Sites by usable molecule depth, for the sensitivity estimate (not written to the audit).
    #[serde(skip)]
    pub depth_counts: BTreeMap<u32, u64>,
    /// Sampled sites and alternate bases by the smallest allele fraction that has enough power
    /// to pass the error test there, in log bins (see `sensitivity::limit_bin`).
    pub site_limits: BTreeMap<i32, u64>,
    /// Stretches inside covered sequence where the depth collapses.
    pub dropouts: Vec<crate::coverage::Dropout>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sensitivity: Option<crate::sensitivity::Sensitivity>,
    pub candidate_alleles: u64,
    pub pass_alleles: u64,
    pub skipped_quality_observations: u64,
    pub filtered_alignments: u64,
    pub missing_base_qualities: u64,
    pub missing_mapping_qualities: u64,
    pub low_base_qualities: u64,
    pub low_mapping_qualities: u64,
    pub missing_alignment_qualities: u64,
    /// Long reads: bases beside the join of a split read, not used.
    pub junction_bases: u64,
    /// Bases inside a `--primers` interval of reads that start or end there.
    pub primer_bases: u64,
    pub ambiguous_read_bases: u64,
    pub usable_observations: u64,
    pub discordant_overlaps: u64,
    pub indel_candidate_alleles: u64,
    pub indel_pass_alleles: u64,
    /// PASS one-base indels of a homopolymer base in a run of 3 or more, below 3% (see `looks_like_slippage`).
    pub slippage_like_indels: u64,
    /// Molecules counted over all tested indel alleles.
    pub indel_usable_observations: u64,
    /// Of the molecules counted for a tested indel allele, those whose alignment does not show it.
    pub indel_realigned_support: u64,
    /// Molecules left out at an indel because their mates show different things.
    pub indel_discordant_molecules: u64,
    /// Indels the error test rejected that were tested for linkage to nearby SNVs, and those it rescued.
    pub linkage_tested_indels: u64,
    pub linkage_rescued_indels: u64,
    /// Long reads: indels of one or two bases held for a control that were tested for linkage to
    /// a haplotype's alleles on the same reads, and those that passed by it.
    pub haplotype_linkage_tested_indels: u64,
    pub haplotype_linkage_rescued_indels: u64,
    /// With `--control`: passing alleles counted in the controls, those filtered `IN_CONTROL`,
    /// and those the controls were too shallow to judge.
    pub control_tested_alleles: u64,
    pub control_filtered_alleles: u64,
    pub control_unclear_alleles: u64,
    /// Alleles carrying each artefact filter, and those it alone filtered.
    pub artifact_filtered: BTreeMap<String, u64>,
    pub artifact_sole_filter: BTreeMap<String, u64>,
    /// Alleles whose artefact evidence was computed (statistically significant).
    pub artifact_assessed_alleles: u64,
    pub snv_calibration: Option<snv_model::SnvCalibrationSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub snv_context_model: Option<ContextSummary>,
    /// The sample's indel error rates and the candidate alleles found (run-level; not summed over chunks).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub indel_model: Option<indel_model::IndelModelSummary>,
    /// Alleles that pass all other filters, by allele fraction (audited separately).
    #[serde(skip)]
    pub af_bands: noise_floor::AfBands,
    /// The error-test p-value of every tested SNV and indel allele, for the q-values (`QVAL`).
    #[serde(skip)]
    pub(crate) snv_pvalues: Vec<f64>,
    #[serde(skip)]
    pub(crate) indel_pvalues: Vec<f64>,
}

impl CallSummary {
    pub(crate) fn tally_control(&mut self, finding: crate::control::Finding) {
        self.control_tested_alleles += 1;
        match finding {
            crate::control::Finding::Present => self.control_filtered_alleles += 1,
            crate::control::Finding::Unclear => self.control_unclear_alleles += 1,
            crate::control::Finding::Absent => (),
        }
    }

    pub(crate) fn absorb(&mut self, other: &Self) {
        self.callable_reference_bases += other.callable_reference_bases;
        self.ambiguous_reference_bases += other.ambiguous_reference_bases;
        self.tested_reference_bases += other.tested_reference_bases;
        self.visited_sites += other.visited_sites;
        for (&bin, &n) in &other.site_limits {
            *self.site_limits.entry(bin).or_default() += n;
        }
        for (&depth, &n) in &other.depth_counts {
            *self.depth_counts.entry(depth).or_default() += n;
        }
        self.linkage_tested_indels += other.linkage_tested_indels;
        self.control_tested_alleles += other.control_tested_alleles;
        self.control_filtered_alleles += other.control_filtered_alleles;
        self.control_unclear_alleles += other.control_unclear_alleles;
        self.linkage_rescued_indels += other.linkage_rescued_indels;
        self.haplotype_linkage_tested_indels += other.haplotype_linkage_tested_indels;
        self.haplotype_linkage_rescued_indels += other.haplotype_linkage_rescued_indels;
        self.candidate_alleles += other.candidate_alleles;
        self.snv_pvalues.extend_from_slice(&other.snv_pvalues);
        self.indel_pvalues.extend_from_slice(&other.indel_pvalues);
        self.pass_alleles += other.pass_alleles;
        self.skipped_quality_observations += other.skipped_quality_observations;
        self.filtered_alignments += other.filtered_alignments;
        self.missing_base_qualities += other.missing_base_qualities;
        self.missing_mapping_qualities += other.missing_mapping_qualities;
        self.low_base_qualities += other.low_base_qualities;
        self.low_mapping_qualities += other.low_mapping_qualities;
        self.missing_alignment_qualities += other.missing_alignment_qualities;
        self.junction_bases += other.junction_bases;
        self.primer_bases += other.primer_bases;
        self.ambiguous_read_bases += other.ambiguous_read_bases;
        self.usable_observations += other.usable_observations;
        self.discordant_overlaps += other.discordant_overlaps;
        self.indel_candidate_alleles += other.indel_candidate_alleles;
        self.indel_pass_alleles += other.indel_pass_alleles;
        self.slippage_like_indels += other.slippage_like_indels;
        self.indel_usable_observations += other.indel_usable_observations;
        self.indel_realigned_support += other.indel_realigned_support;
        self.indel_discordant_molecules += other.indel_discordant_molecules;
        self.artifact_assessed_alleles += other.artifact_assessed_alleles;
        self.af_bands.absorb(&other.af_bands);
        for (name, count) in &other.artifact_filtered {
            *self.artifact_filtered.entry(name.clone()).or_default() += count;
        }
        for (name, count) in &other.artifact_sole_filter {
            *self.artifact_sole_filter.entry(name.clone()).or_default() += count;
        }
    }
}
