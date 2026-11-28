//! Platform-dependent settings in one place.
//!
//! The error models are learned from the sample, so they follow the platform and chemistry
//! without being told. What a platform changes besides that are decisions made with constants:
//! how strongly a long-read allele may lean to one strand, when a one- or two-base indel needs a
//! control, how near a copy of a haplotype must be to be doubted, the lowest haplotype fraction
//! reported. They were fitted on a mixture of Nanopore R9, R10 and HiFi data and apply to every
//! long read alike. Each is a field here, set by [`PlatformTuning::new`] from the read kind, the
//! platform and the Nanopore chemistry, so a platform can be given its own value, and be tuned and
//! reported on its own data, by changing one line. Today every long-read platform has the same
//! values.

use crate::config::ReadKind;
use crate::preflight::{Chemistry, Platform};

#[derive(Clone, Debug, PartialEq)]
pub struct PlatformTuning {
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
        // One set for every long-read platform for now; branch on `platform` and `chemistry`
        // here when a platform's own data call for a different value.
        let _ = (platform, chemistry);
        match reads {
            ReadKind::Short => Self {
                min_haplotype_fraction: 0.01,
                candidates: 8,
                min_baseq: 10,
                ..Self::long()
            },
            ReadKind::Long => Self::long(),
        }
    }

    fn long() -> Self {
        Self {
            strand_alpha: 0.05,
            strand_min_share: 0.5,
            strand_skew_sor: 2.0,
            messy_other_share: 0.65,
            small_indel_free_af: 0.4,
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
