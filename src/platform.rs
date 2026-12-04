//! Platform-dependent settings in one place.
//!
//! The error models are learned from the sample; the decisions below are constants. Most
//! long-read constants are shared by Nanopore R9, R10 and PacBio. On R10 chemistry (named by
//! `--platform ont-r10` or the basecall model in the header) a one- or two-base indel outside
//! homopolymers needs 30% of the molecules to pass without a control, not 40%, and one in a run of
//! seven to twelve bases is judged by the run-length estimate (at least 40% of the molecules at
//! its length, likelihood ratio at least 10) instead of the read counts, which see only part of it.
//! On PacBio HiFi the floor is 30%, and 20% outside homopolymers; PacBio reads with a legacy CCS
//! indel rate (see `ReadDetection::hifi_legacy_indels`) take the CLR settings. The high-depth SNV dispersion
//! censor is 8x the expected count for Nanopore reads (named by `--platform` or the header, or
//! unnamed long reads with a Nanopore-like indel rate) and 2x elsewhere: Nanopore error hotspots
//! reach several times the expected count, while on accurate reads a wider censor lets real
//! low-frequency alleles inflate the fitted dispersion.

use crate::config::ReadKind;
use crate::preflight::{Chemistry, Platform};

#[derive(Clone, Debug, PartialEq)]
pub struct PlatformTuning {
    /// Multiplier of the expected count in the high-depth SNV dispersion censor.
    pub snv_dispersion_censor_multiplier: f64,
    /// Long reads: two-sided binomial p below which an allele's strand split, against the strand
    /// ratio of all molecules at the site, can be a pore error.
    pub strand_alpha: f64,
    /// Long reads: ...when one strand holds under this share of the molecules that ratio predicts...
    pub strand_min_share: f64,
    /// Long reads: ...or the strand odds ratio exceeds this.
    pub strand_skew_sor: f64,
    /// Long reads: `MESSY_LOCUS` when at least this share of covering molecules fit neither the
    /// reference nor the allele (and more than twice as many carry other alleles as this one).
    pub messy_other_share: f64,
    /// Long reads: a one- or two-base indel below this allele fraction needs a control, a
    /// linked haplotype, a run-length estimate or a clean context to pass.
    pub small_indel_free_af: f64,
    /// The same for a one- or two-base indel with no homopolymer of three or more bases within
    /// two bases.
    pub small_indel_free_af_non_hp: f64,
    /// Long reads: a one- or two-base indel in a homopolymer run of more than six bases passes the
    /// error test and the small-indel floor when the run-length estimate puts at least this share
    /// of the molecules at its length with at least this likelihood ratio (infinite: never).
    pub long_run_min_af: f64,
    pub long_run_min_lr: f64,
    /// Long reads: the clean-context gate for a small indel: lowest allele fraction, lowest
    /// `IEQ`, and highest share of other molecules (`OD/DP`).
    pub clean_min_af: f64,
    pub clean_min_ieq: f64,
    pub clean_max_od_frac: f64,
    /// Haplotypes reported down to this fraction of the molecules.
    pub min_haplotype_fraction: f64,
    /// Long reads: a haplotype fewer than this many independent events from another must hold at
    /// least `near_copy_floor` of the molecules.
    pub near_copy_events: usize,
    pub near_copy_floor: f64,
    /// Patterns tried as the next haplotype at each step.
    pub candidates: usize,
    /// Lowest base quality used when `--min-baseq` is not given.
    pub min_baseq: u8,
}

impl PlatformTuning {
    /// The settings for reads of this kind, platform and chemistry.
    pub fn new(reads: ReadKind, platform: Platform, chemistry: Chemistry) -> Self {
        let mut tuning = match reads {
            ReadKind::Short => Self {
                min_haplotype_fraction: 0.01,
                candidates: 8,
                min_baseq: 10,
                ..Self::long()
            },
            ReadKind::Long => Self::long(),
        };
        if reads == ReadKind::Long && platform == Platform::Nanopore {
            tuning.snv_dispersion_censor_multiplier = 8.0;
        }
        if reads == ReadKind::Long && platform == Platform::HiFi {
            tuning.small_indel_free_af = 0.3;
            tuning.small_indel_free_af_non_hp = 0.2;
        }
        if reads == ReadKind::Long && chemistry == Chemistry::R10 {
            tuning.small_indel_free_af_non_hp = 0.3;
            tuning.long_run_min_af = 0.4;
            tuning.long_run_min_lr = 10.0;
        }
        tuning
    }

    fn long() -> Self {
        Self {
            snv_dispersion_censor_multiplier: 2.0,
            strand_alpha: 0.05,
            strand_min_share: 0.5,
            strand_skew_sor: 2.0,
            messy_other_share: 0.65,
            small_indel_free_af: 0.4,
            small_indel_free_af_non_hp: 0.4,
            long_run_min_af: f64::INFINITY,
            long_run_min_lr: f64::INFINITY,
            clean_min_af: 0.05,
            clean_min_ieq: 30.0,
            clean_max_od_frac: 0.15,
            min_haplotype_fraction: 0.0025,
            near_copy_events: 3,
            near_copy_floor: 0.02,
            candidates: 64,
            min_baseq: 20,
        }
    }
}

impl Default for PlatformTuning {
    fn default() -> Self {
        Self::new(ReadKind::Short, Platform::Unknown, Chemistry::Unspecified)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn r10_lowers_only_the_non_homopolymer_small_indel_floor() {
        let r10 = PlatformTuning::new(ReadKind::Long, Platform::Nanopore, Chemistry::R10);
        let r9 = PlatformTuning::new(ReadKind::Long, Platform::Nanopore, Chemistry::R9);
        let unknown = PlatformTuning::new(ReadKind::Long, Platform::Nanopore, Chemistry::Unspecified);
        let hifi = PlatformTuning::new(ReadKind::Long, Platform::HiFi, Chemistry::Unspecified);
        let clr = PlatformTuning::new(ReadKind::Long, Platform::Clr, Chemistry::Unspecified);
        assert_eq!((r10.small_indel_free_af, r10.small_indel_free_af_non_hp), (0.4, 0.3));
        assert_eq!((hifi.small_indel_free_af, hifi.small_indel_free_af_non_hp), (0.3, 0.2));
        for t in [r9, unknown, clr] {
            assert_eq!((t.small_indel_free_af, t.small_indel_free_af_non_hp), (0.4, 0.4));
        }
    }

    #[test]
    fn snv_censor_is_wide_only_for_nanopore() {
        for (reads, platform, chemistry, expected) in [
            (ReadKind::Long, Platform::Nanopore, Chemistry::R9, 8.0),
            (ReadKind::Long, Platform::Nanopore, Chemistry::R10, 8.0),
            (ReadKind::Long, Platform::Nanopore, Chemistry::Unspecified, 8.0),
            (ReadKind::Long, Platform::HiFi, Chemistry::Unspecified, 2.0),
            (ReadKind::Long, Platform::Clr, Chemistry::Unspecified, 2.0),
            (ReadKind::Long, Platform::Unknown, Chemistry::Unspecified, 2.0),
            (ReadKind::Short, Platform::Illumina, Chemistry::Unspecified, 2.0),
        ] {
            assert_eq!(
                PlatformTuning::new(reads, platform, chemistry).snv_dispersion_censor_multiplier,
                expected
            );
        }
    }
}
