//! Run-level counters and the abstained-event list reported in the audit.

use crate::{alignment_prep, calibration, noise_floor, snv_model, ContextSummary};
use serde::Serialize;
use std::collections::BTreeMap;

/// Most abstained events kept in the summary; the rest are only counted.
pub(crate) const MAX_ABSTAINED_EVENTS: usize = 10_000;

/// An indel that appeared in several molecules whose evidence could not be
/// scored, so it was neither called nor refuted.
#[derive(Clone, Debug, Serialize)]
pub struct AbstainedIndelEvent {
    pub contig: String,
    /// One-based pileup anchor (the base before the event), as in RAWPOS.
    pub anchor: u64,
    pub kind: &'static str,
    pub length: usize,
    pub molecules: u64,
    /// Scored eligible molecules plus these, for judging how much was missed.
    pub eligible_molecules: u64,
    pub reason: &'static str,
}

/// Run-level counters. Candidate and filter evidence is also retained in VCF INFO.
#[derive(Clone, Debug, Default, Serialize)]
pub struct CallSummary {
    pub callable_reference_bases: u64,
    pub visited_sites: u64,
    /// Sites by usable molecule depth, for the sensitivity estimate (not written to the audit).
    #[serde(skip)]
    pub depth_counts: BTreeMap<u32, u64>,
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
    pub ambiguous_read_bases: u64,
    pub usable_observations: u64,
    pub discordant_overlaps: u64,
    pub indel_candidate_alleles: u64,
    pub indel_pass_alleles: u64,
    /// PASS one-base indels of a homopolymer base in a run of 3 or more, below 3% (see `looks_like_slippage`).
    pub slippage_like_indels: u64,
    pub indel_usable_observations: u64,
    pub indel_event_quality_observations: u64,
    pub missing_indel_qualities: u64,
    pub missing_indel_alignment_qualities: u64,
    pub skipped_long_indels: u64,
    pub ambiguous_indel_alleles: u64,
    pub incomplete_indel_alleles: u64,
    /// Indels the error test rejected that were tested for linkage to nearby SNVs, and those it rescued.
    pub linkage_tested_indels: u64,
    pub linkage_rescued_indels: u64,
    /// Observations of events beyond `max_aligned_event` scored without ai/ad.
    pub cigar_only_indel_observations: u64,
    /// Alleles supported by such observations.
    pub cigar_only_indel_alleles: u64,
    /// Of those, alleles whose only filter is NO_ALIGNMENT_QUALITY.
    pub cigar_only_review_alleles: u64,
    /// Events that repeatedly appeared only in unscored molecules.
    pub abstained_indel_events: Vec<AbstainedIndelEvent>,
    pub abstained_indel_events_omitted: u64,
    /// Alleles carrying each artefact filter, and those it alone filtered.
    pub artifact_filtered: BTreeMap<String, u64>,
    pub artifact_sole_filter: BTreeMap<String, u64>,
    /// Alleles whose artefact evidence was computed (statistically significant).
    pub artifact_assessed_alleles: u64,
    pub snv_calibration: Option<snv_model::SnvCalibrationSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub snv_context_model: Option<ContextSummary>,
    pub auto_indel_calibration: Option<calibration::CalibrationSummary>,
    pub auto_alignment_preparation: Option<alignment_prep::AlignmentPrepSummary>,
    /// Alleles that pass all other filters, by allele fraction (audited separately).
    #[serde(skip)]
    pub af_bands: noise_floor::AfBands,
}

impl CallSummary {
    pub(crate) fn absorb(&mut self, other: &Self) {
        self.callable_reference_bases += other.callable_reference_bases;
        self.visited_sites += other.visited_sites;
        for (&depth, &n) in &other.depth_counts {
            *self.depth_counts.entry(depth).or_default() += n;
        }
        self.linkage_tested_indels += other.linkage_tested_indels;
        self.linkage_rescued_indels += other.linkage_rescued_indels;
        self.candidate_alleles += other.candidate_alleles;
        self.pass_alleles += other.pass_alleles;
        self.skipped_quality_observations += other.skipped_quality_observations;
        self.filtered_alignments += other.filtered_alignments;
        self.missing_base_qualities += other.missing_base_qualities;
        self.missing_mapping_qualities += other.missing_mapping_qualities;
        self.low_base_qualities += other.low_base_qualities;
        self.low_mapping_qualities += other.low_mapping_qualities;
        self.missing_alignment_qualities += other.missing_alignment_qualities;
        self.ambiguous_read_bases += other.ambiguous_read_bases;
        self.usable_observations += other.usable_observations;
        self.discordant_overlaps += other.discordant_overlaps;
        self.indel_candidate_alleles += other.indel_candidate_alleles;
        self.indel_pass_alleles += other.indel_pass_alleles;
        self.slippage_like_indels += other.slippage_like_indels;
        self.indel_usable_observations += other.indel_usable_observations;
        self.indel_event_quality_observations += other.indel_event_quality_observations;
        self.missing_indel_qualities += other.missing_indel_qualities;
        self.missing_indel_alignment_qualities += other.missing_indel_alignment_qualities;
        self.skipped_long_indels += other.skipped_long_indels;
        self.ambiguous_indel_alleles += other.ambiguous_indel_alleles;
        self.incomplete_indel_alleles += other.incomplete_indel_alleles;
        self.cigar_only_indel_observations += other.cigar_only_indel_observations;
        self.cigar_only_indel_alleles += other.cigar_only_indel_alleles;
        self.cigar_only_review_alleles += other.cigar_only_review_alleles;
        self.abstained_indel_events_omitted += other.abstained_indel_events_omitted;
        self.artifact_assessed_alleles += other.artifact_assessed_alleles;
        self.af_bands.absorb(&other.af_bands);
        for (name, count) in &other.artifact_filtered {
            *self.artifact_filtered.entry(name.clone()).or_default() += count;
        }
        for (name, count) in &other.artifact_sole_filter {
            *self.artifact_sole_filter.entry(name.clone()).or_default() += count;
        }
        for event in &other.abstained_indel_events {
            if self.abstained_indel_events.len() < MAX_ABSTAINED_EVENTS {
                self.abstained_indel_events.push(event.clone());
            } else {
                self.abstained_indel_events_omitted += 1;
            }
        }
    }
}
