//! Run configuration and the progress events reported while it runs.

use crate::artifact;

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
    LearningIndelErrors,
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

/// Fixed policy for one run. All tests and thresholds are written in the VCF.
/// Kind of reads, which decides the evidence models that fit them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadKind {
    /// Short accurate reads (Illumina and alike): indel errors are rare.
    Short,
    /// Long reads with frequent indel errors (Oxford Nanopore).
    Long,
}

#[derive(Clone, Debug)]
pub struct CallerConfig {
    /// Short or long reads; see [`ReadKind`].
    pub reads: ReadKind,
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub min_depth: usize,
    pub min_alt_count: usize,
    pub alpha: f64,
    pub strand_alpha: f64,
    /// Maximum read depth per region before deterministic molecule subsampling.
    pub max_depth: usize,
    pub exclude_duplicates: bool,
    /// Number of independent indexed-BAM workers. Output order is deterministic.
    pub threads: usize,
    /// Maximum number of reference positions assigned to one worker task.
    pub chunk_size: usize,
    /// Call short indels as well as substitutions.
    pub call_indels: bool,
    /// Opt into the slower, experimental classifier-matched long-read indel calibration.
    pub experimental_indel_calibration: bool,
    /// Largest called insertion or deletion; longer events are counted and skipped.
    pub max_indel_len: usize,
    /// Candidate records failing filters remain in audit counters but are
    /// omitted from output when false.
    pub emit_filtered: bool,
    pub output_format: OutputFormat,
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
    /// Control BAMs (same reference): alleles a control also carries are filtered `IN_CONTROL`.
    pub controls: Vec<std::path::PathBuf>,
    /// The settings that depend on the platform and chemistry (see [`crate::platform`]).
    pub tuning: crate::platform::PlatformTuning,
}

impl Default for CallerConfig {
    fn default() -> Self {
        Self {
            reads: ReadKind::Short,
            min_mapq: 20,
            min_baseq: 10,
            min_depth: 10,
            min_alt_count: 2,
            alpha: 0.05,
            strand_alpha: 0.001,
            max_depth: 100_000,
            exclude_duplicates: true,
            threads: 1,
            chunk_size: 2_000,
            call_indels: true,
            experimental_indel_calibration: false,
            max_indel_len: 50,
            emit_filtered: false,
            output_format: OutputFormat::Vcf,
            linkage_rescue: true,
            min_af: 0.0,
            min_af_indel: 0.0,
            genotype_min_af: None,
            profile: None,
            artifact: artifact::ArtifactConfig::default(),
            controls: Vec::new(),
            tuning: crate::platform::PlatformTuning::default(),
        }
    }
}
