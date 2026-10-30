//! Run configuration and the progress events reported while it runs.

use crate::{alignment_quality, artifact, calibration};

/// Serialization format for variant output. VCF can also be streamed to stdout.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OutputFormat {
    Vcf,
    VcfGz,
    Bcf,
}

/// Phase of a run, reported so a front end can say what is happening before
/// the first chunk completes.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Stage {
    CalibratingIndelQualities,
    AligningReads,
    CalibratingBaseQualities,
    Calling,
}

/// Ordered output progress. Preparation stages are reported once as they
/// begin; `Calling` is reported after each chunk is written, with the last
/// written chunk's end as `position` and running PASS counts.
#[derive(Clone, Copy, Debug)]
pub struct ProgressEvent<'a> {
    pub stage: Stage,
    pub completed_chunks: usize,
    pub total_chunks: usize,
    /// Contig of the last written chunk; empty before calling starts.
    pub contig: &'a str,
    /// One-based last reference position written on `contig`.
    pub position: u64,
    pub pass_snvs: u64,
    pub pass_indels: u64,
}

impl<'a> ProgressEvent<'a> {
    pub(crate) fn stage(stage: Stage) -> Self {
        Self {
            stage,
            completed_chunks: 0,
            total_chunks: 0,
            contig: "",
            position: 0,
            pass_snvs: 0,
            pass_indels: 0,
        }
    }
}

/// Optional ordered-chunk progress callback.
pub(crate) type Progress<'a> = Option<&'a (dyn Fn(ProgressEvent) + Send + Sync)>;

/// How indels longer than `max_aligned_event`, which have no ai/ad, are handled.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LongIndelPolicy {
    /// Exclude them as unscored molecules.
    Off,
    /// Score them from CIGAR, BI/BD and MAPQ alone and mark every such allele
    /// `NO_ALIGNMENT_QUALITY`, so it is reported but cannot PASS.
    Label,
    /// As `Label`, but the statistical filters alone decide PASS.
    Pass,
}

/// Fixed policy for one run. All tests and thresholds are written in the VCF.
#[derive(Clone, Debug)]
pub struct CallerConfig {
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub min_depth: usize,
    pub min_alt_count: usize,
    pub alpha: f64,
    pub strand_alpha: f64,
    /// The pileup fails explicitly at this depth; it never silently downsamples.
    pub max_depth: usize,
    pub exclude_duplicates: bool,
    /// Number of independent indexed-BAM workers. Output order is deterministic.
    pub threads: usize,
    /// Maximum number of reference positions assigned to one worker task.
    pub chunk_size: usize,
    /// Call short indels as well as substitutions (BI/BD and ai/ad qualities are prepared as needed).
    pub call_indels: bool,
    /// Largest called insertion or deletion; longer events are counted and skipped.
    pub max_indel_len: usize,
    /// Maximum left shift searched across worker-chunk boundaries.
    pub max_indel_shift: usize,
    /// Longest indel for which ai/ad are generated or trusted. Longer events
    /// follow `long_indels`.
    pub max_aligned_event: usize,
    pub long_indels: LongIndelPolicy,
    /// Candidate records failing filters remain in audit counters but are
    /// omitted from output when false.
    pub emit_filtered: bool,
    pub output_format: OutputFormat,
    /// Replace BI/BD tags already on the reads (for
    /// example LoFreq Dindel qualities) rather than keeping them.
    pub recalibrate_indelqual: bool,
    /// Highest Phred value automatic BI/BD calibration may assign. The
    /// empirical estimate is otherwise unbounded above.
    pub indel_calibration_max_phred: u8,
    /// Rescue indels the error test rejects when their reads also carry the
    /// alleles of nearby confident SNVs (variants on the same haplotype).
    pub linkage_rescue: bool,
    /// Lowest allele fraction wanted: SNV (and, below, indel) alleles under it get
    /// `LOW_AF`. 0 disables the floor.
    pub min_af: f64,
    pub min_af_indel: f64,
    /// When set, each record also carries a haploid `GT`: 1 if the alternate fraction reaches this,
    /// else 0. For `bcftools consensus`; not what the caller is designed to report.
    pub genotype_min_af: Option<f64>,
    /// Name of the `--profile` that supplied the floors, for the header and audit.
    pub profile: Option<&'static str>,
    /// Strand test settings.
    pub artifact: artifact::ArtifactConfig,
}

impl Default for CallerConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_baseq: 10,
            min_depth: 10,
            min_alt_count: 2,
            alpha: 0.05,
            strand_alpha: 0.001,
            max_depth: 1_000_000,
            exclude_duplicates: true,
            threads: 1,
            chunk_size: 2_000,
            call_indels: true,
            max_indel_len: 50,
            max_indel_shift: 1_000,
            max_aligned_event: alignment_quality::DEFAULT_MAX_EVENT,
            long_indels: LongIndelPolicy::Label,
            emit_filtered: false,
            output_format: OutputFormat::Vcf,
            recalibrate_indelqual: true,
            indel_calibration_max_phred: calibration::CalibrationConfig::default().max_phred,
            linkage_rescue: true,
            min_af: 0.0,
            min_af_indel: 0.0,
            genotype_min_af: None,
            profile: None,
            artifact: artifact::ArtifactConfig::default(),
        }
    }
}
