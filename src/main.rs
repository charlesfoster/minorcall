use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::alignment_prep::{annotate_bam, AlignmentPrepConfig};
use minorcall::artifact::StrandTest;
use minorcall::calibration::{calibrate_bam, CalibrationConfig};
use minorcall::noise_floor;
use minorcall::profile::{self, Profile};
use minorcall::report::{self, Report, Style};
use minorcall::{
    call_to_vcf_with_progress, AlignmentMode, CallerConfig, LongIndelPolicy, OutputFormat,
    ProgressEvent, Stage,
};
use std::fs::File;
use std::io::{IsTerminal, Write};
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

#[derive(Clone, ValueEnum)]
enum BaqArg {
    Htslib,
    LofreqLb,
}

#[derive(Clone, Copy, ValueEnum)]
enum SnvModelArg {
    /// Nominal base qualities as error rates.
    Nominal,
    /// Error rate per (quality, reference base, ALT) learned from the sample.
    Calibrated,
    /// Calibrated, plus sequence context, cycle, strand and site-to-site
    /// variation, cross-fitted over genome blocks.
    Context,
}

#[derive(Clone, ValueEnum)]
enum LongIndelArg {
    /// Exclude indels beyond the ai/ad limit as unscored.
    Off,
    /// Score them from CIGAR, BI/BD and MAPQ; every such allele is filtered
    /// NO_ALIGNMENT_QUALITY.
    Label,
    /// As label, but the statistical filters alone decide PASS.
    Pass,
}

#[derive(Clone, Copy, ValueEnum)]
enum ProfileArg {
    /// Variants of 5% or more: consensus-level changes and transmission.
    Surveillance,
    /// Within-host minor variants of 1% or more.
    WithinHost,
    /// Down to 0.25% (indels 0.5%). Single-sample calls here include
    /// recurrent site-specific artefacts that look like real minor variants
    /// for every caller; confirm with replicates or a negative control.
    UltraLow,
}

impl From<ProfileArg> for Profile {
    fn from(arg: ProfileArg) -> Self {
        match arg {
            ProfileArg::Surveillance => Profile::Surveillance,
            ProfileArg::WithinHost => Profile::WithinHost,
            ProfileArg::UltraLow => Profile::UltraLow,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum StrandTestArg {
    Fisher,
    Sor,
    Both,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum ArtifactFilterArg {
    /// LOW_INDEPENDENT_SUPPORT: duplicate-like alternate molecules.
    Independence,
    /// READ_POSITION_BIAS: alternate bases concentrated at alignment ends.
    ReadPosition,
    /// AMPLICON_BIAS: alternate support from one of several amplicons (needs --amplicons).
    Amplicon,
}

#[derive(Clone, ValueEnum)]
enum OutputFormatArg {
    Vcf,
    VcfGz,
    Bcf,
}

#[derive(Parser)]
#[command(
    name = "minorcall",
    version,
    about = "Quality-aware low-frequency variant calling from indexed BAMs"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Call SNVs and optional indels from one indexed BAM.
    Call(Box<CallArgs>),
    /// Estimate BI/BD indel qualities; does not create ai/ad alignment qualities.
    CalibrateIndels(CalibrateArgs),
    /// Add native lb and ai/ad alignment qualities to a BAM.
    Alnqual(AlnqualArgs),
    /// Keep alleles that PASS in several technical replicates of one sample.
    ///
    /// For technical replicates only (the same sample prepared or sequenced more than once).
    /// Biological replicates differ in their real variants, so requiring concordance would
    /// delete true differences.
    Replicates(ReplicatesArgs),
    /// Local haplotypes from the PASS alleles of a VCF and the reads that span them.
    ///
    /// Joins alleles into blocks while enough molecules cover all of them and counts the
    /// haplotypes those molecules show. Blocks are not joined to each other.
    Haplotype(HaplotypeArgs),
    /// Add amino-acid consequences (INFO/MCSQ) from a GFF3 annotation.
    ///
    /// By default each allele is annotated alone against the reference (unlike `bcftools csq`,
    /// which merges records it takes to be on one haplotype). Where several PASS alleles change
    /// the same residue the entry names the partners. The joint effect comes from the reads:
    /// `--bam` adds the residues molecules actually show at each codon, and `--haplotypes`
    /// applies the alleles of each `minorcall haplotype` result together.
    Annotate(AnnotateArgs),
}

#[derive(Args)]
struct AnnotateArgs {
    /// VCF or VCF.GZ to annotate (BCF: convert with `bcftools view` first).
    vcf: PathBuf,
    #[arg(long, required = true)]
    reference: PathBuf,
    /// GFF3 with CDS features (NCBI or Ensembl style). Mature-peptide features name nsp-level changes.
    #[arg(long, required = true)]
    gff: PathBuf,
    /// Output VCF/VCF.GZ/BCF (by extension); '-' writes VCF to standard output.
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Also write a gene/mRNA/CDS GFF3 that `bcftools csq` accepts, for an independent check.
    #[arg(long)]
    write_csq_gff: Option<PathBuf>,
    /// BAM the VCF was called from. Adds, for each substitution, the residues the molecules
    /// actually show at its codon (columns obs_n and obs_residues), which gives the joint effect
    /// of alleles carried together.
    #[arg(long)]
    bam: Option<PathBuf>,
    /// With --bam: table of every observed codon and residue at the codons PASS substitutions touch.
    #[arg(long)]
    codon_table: Option<PathBuf>,
    /// `minorcall haplotype` output: write the combined protein effect of each haplotype to
    /// --haplotype-effects, next to what its alleles do alone (compensating frameshifts and
    /// alleles in one codon show up here).
    #[arg(long)]
    haplotypes: Option<PathBuf>,
    #[arg(long)]
    haplotype_effects: Option<PathBuf>,
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    /// Include reads marked as duplicates when counting codons.
    #[arg(long)]
    include_duplicates: bool,
    /// INFO/MCDENS counts the other PASS alleles within this many bases.
    #[arg(long, default_value_t = 50)]
    cluster_window: i64,
    /// Also set INFO/MCCLUSTER when at least this many are found. Off by default: density did not
    /// separate real variants from errors on the data tested, so no threshold is recommended.
    #[arg(long, default_value_t = 0)]
    cluster_min: usize,
    /// Suppress the terminal summary.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct HaplotypeArgs {
    #[arg(long, required = true)]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM the VCF was called from.
    #[arg(long, required = true)]
    bam: PathBuf,
    /// VCF, VCF.GZ or BCF from `minorcall call`; PASS alleles are used.
    #[arg(long, required = true)]
    vcf: PathBuf,
    /// Output table (TSV), one row per haplotype.
    #[arg(short, long, required = true)]
    output: PathBuf,
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long)]
    include_duplicates: bool,
    /// Widest stretch of reference (bp) one block may cover; at most what a fragment spans.
    #[arg(long, default_value_t = 500)]
    max_span: i64,
    /// Molecules that must be informative at every allele of a block.
    #[arg(long, default_value_t = 10)]
    min_molecules: usize,
    /// Molecules a haplotype needs to be reported on its own.
    #[arg(long, default_value_t = 5)]
    min_haplotype_molecules: usize,
    /// Fraction of informative molecules a haplotype needs to be reported on its own.
    #[arg(long, default_value_t = 0.01)]
    min_haplotype_fraction: f64,
    /// Suppress the terminal summary.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct ReplicatesArgs {
    /// Two or more VCF, VCF.GZ or BCF files from `minorcall call`, one per replicate.
    /// Use `--no-default-filter` when calling to keep filtered candidates in the evidence.
    #[arg(required = true, num_args = 2..)]
    inputs: Vec<PathBuf>,
    /// Output VCF/VCF.GZ/BCF (by extension); '-' writes VCF to standard output.
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Replicates in which an allele must PASS. Default: all of them.
    #[arg(long)]
    min_replicates: Option<usize>,
    /// Replicate names for the sample columns, comma separated, in input order.
    #[arg(long, value_delimiter = ',')]
    names: Vec<String>,
    /// Also write alleles that PASS in too few replicates, filtered REPLICATE_SUPPORT.
    #[arg(long)]
    no_default_filter: bool,
    /// Suppress the terminal summary.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct CallArgs {
    #[arg(long, required = true, help_heading = "Input and output")]
    reference: Option<PathBuf>,
    #[arg(long, required = true, help_heading = "Input and output")]
    bam: Option<PathBuf>,
    /// Output VCF/VCF.GZ/BCF path; '-' streams to standard output.
    #[arg(
        long,
        default_value = "-",
        global = true,
        help_heading = "Input and output"
    )]
    output: PathBuf,
    /// Output encoding. By default inferred from the output filename.
    #[arg(long, value_enum, global = true, help_heading = "Input and output")]
    output_format: Option<OutputFormatArg>,
    /// Audit JSON path; defaults to OUTPUT.audit.json for file output.
    #[arg(long, global = true, help_heading = "Input and output")]
    audit: Option<PathBuf>,
    #[arg(long, global = true, help_heading = "Targeting")]
    targets: Option<PathBuf>,
    #[arg(long, global = true, help_heading = "Targeting")]
    primers: Option<PathBuf>,
    #[arg(
        long,
        default_value = "SAMPLE",
        global = true,
        help_heading = "Input and output"
    )]
    sample: String,
    #[arg(
        long,
        default_value_t = 20,
        global = true,
        help_heading = "Read and call filters"
    )]
    min_mapq: u8,
    #[arg(
        long,
        default_value_t = 10,
        global = true,
        help_heading = "Read and call filters"
    )]
    min_baseq: u8,
    #[arg(
        long,
        default_value_t = 10,
        global = true,
        help_heading = "Read and call filters"
    )]
    min_depth: usize,
    #[arg(
        long,
        default_value_t = 2,
        global = true,
        help_heading = "Read and call filters"
    )]
    min_alt_count: usize,
    #[arg(
        long,
        default_value_t = 0.05,
        global = true,
        help_heading = "Read and call filters"
    )]
    alpha: f64,
    #[arg(
        long,
        default_value_t = 0.001,
        global = true,
        help_heading = "Read and call filters"
    )]
    strand_alpha: f64,
    /// Lowest allele fraction you care about, as a fraction (0.01 = 1%).
    /// Alleles below it are labelled LOW_AF and do not PASS; nothing else
    /// about the call changes. Default 0 (off). Overrides --profile.
    #[arg(long, global = true, help_heading = "Calibration goals")]
    min_af: Option<f64>,
    /// Allele-fraction floor for indels when it should differ from --min-af
    /// (indel false positives rise faster than SNV ones below 0.5%).
    #[arg(long, global = true, help_heading = "Calibration goals")]
    min_af_indel: Option<f64>,
    /// Documented bundle of settings for a goal. It sets the allele-fraction
    /// floors (surveillance 5%, within-host 1%, ultra-low 0.25% SNV / 0.5%
    /// indel) and nothing else: the statistical model is the same. Explicit
    /// flags override it. `ultra-low` calls from one sample include recurrent
    /// site-specific artefacts (RT-PCR, polymerase, sequencing hotspots) that
    /// look like real variants for every caller; use replicates or a control.
    #[arg(long, value_enum, global = true, help_heading = "Calibration goals")]
    profile: Option<ProfileArg>,
    /// Strand filter: Fisher p-value below --strand-alpha, GATK SOR above
    /// --sor-max, or both (default). Fisher alone flags small imbalances at
    /// high depth, such as variants carried by nearly every molecule.
    #[arg(
        long,
        value_enum,
        default_value = "both",
        global = true,
        help_heading = "Artefact evidence"
    )]
    strand_test: StrandTestArg,
    /// SOR above this is a large strand imbalance (--strand-test sor|both).
    /// GATK's hard-filter value for SNVs is 3.
    #[arg(
        long,
        default_value_t = 3.0,
        global = true,
        help_heading = "Artefact evidence"
    )]
    sor_max: f64,
    /// Amplicon intervals or an ARTIC-style primer scheme (BED); reports
    /// alternate support per amplicon.
    #[arg(long, global = true, help_heading = "Artefact evidence")]
    amplicons: Option<PathBuf>,
    /// Artefact filters to apply, comma separated (off by default). Their
    /// evidence is always reported in INFO. `independence` assumes sheared
    /// libraries: amplicon libraries share fragment coordinates, and in an
    /// influenza amplicon benchmark it removed about a third of true variants.
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        global = true,
        help_heading = "Artefact evidence"
    )]
    artifact_filters: Vec<ArtifactFilterArg>,
    #[arg(
        long,
        default_value_t = 0.001,
        global = true,
        help_heading = "Artefact evidence"
    )]
    independence_alpha: f64,
    #[arg(
        long,
        default_value_t = 0.001,
        global = true,
        help_heading = "Artefact evidence"
    )]
    position_alpha: f64,
    /// Alternate bases must lie at most this fraction of the other molecules'
    /// mean distance from the alignment end to be filtered.
    #[arg(
        long,
        default_value_t = 0.5,
        global = true,
        help_heading = "Artefact evidence"
    )]
    position_ratio: f64,
    #[arg(
        long,
        default_value_t = 0.01,
        global = true,
        help_heading = "Artefact evidence"
    )]
    amplicon_alpha: f64,
    /// The weakest amplicon's alternate fraction must be at most this
    /// fraction of the strongest's to be filtered.
    #[arg(
        long,
        default_value_t = 0.2,
        global = true,
        help_heading = "Artefact evidence"
    )]
    amplicon_ratio: f64,
    /// Molecules only one amplicon can explain, needed before it takes part.
    #[arg(
        long,
        default_value_t = 20,
        global = true,
        help_heading = "Artefact evidence"
    )]
    amplicon_min_molecules: usize,
    /// An allele above this alternate fraction in the strongest amplicon is
    /// treated as a variant the other amplicon lost, not filtered.
    #[arg(
        long,
        default_value_t = 0.5,
        global = true,
        help_heading = "Artefact evidence"
    )]
    amplicon_max_af: f64,
    #[arg(
        long,
        default_value_t = 1_000_000,
        global = true,
        help_heading = "Read and call filters"
    )]
    max_depth: usize,
    /// Independent indexed-BAM workers. Output remains reference ordered.
    #[arg(long, default_value_t = 1, global = true, help_heading = "Performance")]
    threads: usize,
    /// Reference positions per worker task.
    #[arg(
        long,
        default_value_t = 2_000,
        global = true,
        help_heading = "Performance"
    )]
    chunk_size: usize,
    #[arg(
        long,
        value_enum,
        default_value = "htslib",
        global = true,
        help_heading = "Alignment and indels"
    )]
    alignment_mode: BaqArg,
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    include_duplicates: bool,
    /// Call short indels; missing BI/BD and ai/ad are prepared internally.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    call_indels: bool,
    #[arg(
        long,
        default_value_t = 50,
        global = true,
        help_heading = "Alignment and indels"
    )]
    max_indel_len: usize,
    #[arg(
        long,
        default_value_t = 1_000,
        global = true,
        help_heading = "Alignment and indels"
    )]
    max_indel_shift: usize,
    /// Longest indel scored for ai/ad; longer events follow --long-indels.
    /// Defaults to the smaller of 50 and --max-indel-len. 16 reproduces LoFreq.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    max_aligned_event: Option<usize>,
    /// Handling of indels longer than --max-aligned-event, which have no ai/ad.
    #[arg(
        long,
        value_enum,
        default_value = "label",
        global = true,
        help_heading = "Alignment and indels"
    )]
    long_indels: LongIndelArg,
    /// Highest Phred value automatic BI/BD calibration may assign.
    #[arg(
        long,
        default_value_t = 60,
        global = true,
        help_heading = "Alignment and indels"
    )]
    indel_calibration_max_phred: u8,
    /// Use nominal base qualities as error rates instead of learning the
    /// sample's own substitution error rates (same as `--snv-model nominal`).
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    no_snv_calibration: bool,
    /// Substitution error model. The default `context` model learns sequence
    /// context, cycle, strand and site-to-site variation from the sample.
    #[arg(
        long,
        value_enum,
        default_value_t = SnvModelArg::Context,
        global = true,
        help_heading = "Alignment and indels"
    )]
    snv_model: SnvModelArg,
    /// Use the simpler calibrated substitution model (error rate per quality,
    /// reference base and ALT) and plain homopolymer-length indel calibration
    /// instead of the context model, for comparison.
    #[arg(
        long,
        global = true,
        conflicts_with_all = ["snv_model", "no_snv_calibration"],
        help_heading = "Advanced"
    )]
    disable_context_model: bool,
    /// Do not rescue error-test failures of indels that travel with nearby confident SNVs.
    #[arg(long, global = true, help_heading = "Advanced")]
    disable_linkage_rescue: bool,
    /// Require BI/BD tags and skip automatic calibration when they are absent.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    require_indelqual: bool,
    /// Keep BI/BD tags already in the BAM (for example from `lofreq indelqual`)
    /// instead of recalibrating them; reads without tags are still calibrated.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    keep_indelqual: bool,
    /// Require existing lb and ai/ad tags; skip native alignment preparation.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    require_alnqual: bool,
    /// Emit filtered records in addition to PASS records.
    #[arg(long, global = true, help_heading = "Output and reporting")]
    no_default_filter: bool,
    /// Print nothing to the terminal on success; errors are still reported.
    #[arg(short, long, global = true, help_heading = "Output and reporting")]
    quiet: bool,
    /// Plain terminal output without colour. Also honoured: NO_COLOR.
    #[arg(long, global = true, help_heading = "Output and reporting")]
    no_color: bool,
}

#[derive(Args)]
struct CalibrateArgs {
    #[arg(long, help_heading = "Input and output")]
    reference: PathBuf,
    #[arg(long, help_heading = "Input and output")]
    bam: PathBuf,
    #[arg(long, help_heading = "Input and output")]
    output: PathBuf,
    /// Calibration JSON path; defaults to OUTPUT.calibration.json.
    #[arg(long, help_heading = "Input and output")]
    audit: Option<PathBuf>,
    #[arg(long, default_value_t = 20, help_heading = "Calibration parameters")]
    min_mapq: u8,
    #[arg(
        long,
        default_value_t = 10_000,
        help_heading = "Calibration parameters"
    )]
    max_depth: u32,
    #[arg(long, default_value_t = 3, help_heading = "Calibration parameters")]
    min_alt_count: u32,
    #[arg(long, default_value_t = 0.05, help_heading = "Calibration parameters")]
    min_alt_fraction: f64,
    #[arg(long, default_value_t = 0.01, help_heading = "Calibration parameters")]
    prior_error_rate: f64,
    #[arg(long, default_value_t = 200.0, help_heading = "Calibration parameters")]
    prior_observations: f64,
    #[arg(long, default_value_t = 60, help_heading = "Calibration parameters")]
    max_phred: u8,
    /// Use plain homopolymer-length bins instead of also splitting by the base
    /// after the anchor and cross-fitting over genome blocks, which is the
    /// default and what `call` does with the context model.
    #[arg(long, help_heading = "Advanced")]
    disable_context_model: bool,
    /// Hide the completion summary.
    #[arg(short, long, help_heading = "Output and reporting")]
    quiet: bool,
}

#[derive(Args)]
struct AlnqualArgs {
    #[arg(long, help_heading = "Input and output")]
    reference: PathBuf,
    #[arg(long, help_heading = "Input and output")]
    bam: PathBuf,
    #[arg(long, help_heading = "Input and output")]
    output: PathBuf,
    /// Annotation JSON path; defaults to OUTPUT.alnqual.json.
    #[arg(long, help_heading = "Output and reporting")]
    audit: Option<PathBuf>,
    /// Recompute existing lb/ai/ad tags.
    #[arg(long, help_heading = "Alignment model")]
    redo: bool,
    /// Compute ai/ad only; omit base alignment lb.
    #[arg(long, help_heading = "Alignment model")]
    no_base_alignment: bool,
    /// Longest indel scored for ai/ad (16 reproduces LoFreq). Longer events
    /// get Q0 at their anchor.
    #[arg(
        long,
        default_value_t = minorcall::alignment_quality::DEFAULT_MAX_EVENT,
        help_heading = "Alignment model"
    )]
    max_aligned_event: usize,
    #[arg(short, long, help_heading = "Output and reporting")]
    quiet: bool,
}

fn main() -> Result<()> {
    let cli = Cli::parse_from(normalize_legacy_args(std::env::args_os()));
    match cli.command {
        Command::CalibrateIndels(args) => run_calibration(args),
        Command::Alnqual(args) => run_alnqual(args),
        Command::Call(args) => run_call(*args),
        Command::Replicates(args) => run_replicates(args),
        Command::Haplotype(args) => run_haplotype(args),
        Command::Annotate(args) => run_annotate(args),
    }
}

fn run_annotate(args: AnnotateArgs) -> Result<()> {
    if let Some(path) = &args.write_csq_gff {
        minorcall::annotate::write_csq_gff(&args.reference, &args.gff, path)?;
    }
    let opts = minorcall::annotate::AnnotateOptions {
        bam: args.bam,
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        exclude_duplicates: !args.include_duplicates,
        codon_table: args.codon_table,
        haplotypes: args.haplotypes,
        haplotype_effects: args.haplotype_effects,
        cluster_window: args.cluster_window,
        cluster_min: args.cluster_min,
    };
    let summary =
        minorcall::annotate::annotate(&args.vcf, &args.reference, &args.gff, &args.output, &opts)?;
    if !args.quiet {
        eprint!("{}", minorcall::annotate::render_summary(&summary));
    }
    Ok(())
}

fn run_haplotype(args: HaplotypeArgs) -> Result<()> {
    let cfg = minorcall::haplotype::HaplotypeConfig {
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        exclude_duplicates: !args.include_duplicates,
        max_span: args.max_span,
        min_molecules: args.min_molecules,
        min_haplotype_molecules: args.min_haplotype_molecules,
        min_haplotype_fraction: args.min_haplotype_fraction,
    };
    let summary =
        minorcall::haplotype::run(&args.reference, &args.bam, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::haplotype::render_summary(&summary));
    }
    Ok(())
}

fn run_replicates(args: ReplicatesArgs) -> Result<()> {
    let cfg = minorcall::replicates::ReplicateConfig {
        min_replicates: args.min_replicates,
        names: args.names,
        emit_unsupported: args.no_default_filter,
    };
    let summary = minorcall::replicates::combine(&args.inputs, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::replicates::render_summary(&summary));
    }
    Ok(())
}

fn normalize_legacy_args<I>(args: I) -> Vec<std::ffi::OsString>
where
    I: IntoIterator<Item = std::ffi::OsString>,
{
    let mut args: Vec<_> = args.into_iter().collect();
    if args.len() > 1 {
        let first = args[1].to_string_lossy();
        let is_command = matches!(first.as_ref(), "call" | "calibrate-indels" | "alnqual" | "replicates" | "haplotype" | "annotate");
        let is_global_help = matches!(first.as_ref(), "--help" | "-h" | "--version" | "-V");
        if !is_command && !is_global_help {
            args.insert(1, "call".into());
        }
    }
    args
}

fn run_alnqual(args: AlnqualArgs) -> Result<()> {
    let audit_path = args
        .audit
        .unwrap_or_else(|| PathBuf::from(format!("{}.alnqual.json", args.output.display())));
    if audit_path == args.output {
        bail!("--audit must differ from --output");
    }
    let summary = annotate_bam(
        &args.reference,
        &args.bam,
        &args.output,
        &AlignmentPrepConfig {
            redo: args.redo,
            include_lb: !args.no_base_alignment,
            max_event: args.max_aligned_event,
        },
    )?;
    serde_json::to_writer_pretty(File::create(&audit_path)?, &summary)?;
    if !args.quiet {
        eprintln!(
            "minorcall: annotated {} records (lb {}, ai {}, ad {} added; {} unsupported indel records) -> {}",
            summary.records_written,
            summary.lb_added,
            summary.ai_added,
            summary.ad_added,
            summary.unsupported_indel_records,
            args.output.display()
        );
        eprintln!("minorcall: alignment evidence -> {}", audit_path.display());
    }
    Ok(())
}

fn run_calibration(args: CalibrateArgs) -> Result<()> {
    let config = CalibrationConfig {
        min_mapq: args.min_mapq,
        max_depth: args.max_depth,
        min_alt_count: args.min_alt_count,
        min_alt_fraction: args.min_alt_fraction,
        prior_error_rate: args.prior_error_rate,
        prior_observations: args.prior_observations,
        max_phred: args.max_phred,
        context: !args.disable_context_model,
        overwrite: false,
    };
    let audit_path = args
        .audit
        .unwrap_or_else(|| PathBuf::from(format!("{}.calibration.json", args.output.display())));
    if audit_path == args.output {
        bail!("--audit must differ from --output");
    }
    let summary = calibrate_bam(&args.reference, &args.bam, &args.output, &config)?;
    serde_json::to_writer_pretty(File::create(&audit_path)?, &summary)?;
    if !args.quiet {
        eprintln!(
            "minorcall: calibrated {} records ({} BI, {} BD added); {} training loci, {} high-alt and {} depth loci excluded -> {}",
            summary.records_written,
            summary.bi_added,
            summary.bd_added,
            summary.training_loci,
            summary.excluded_high_alt_loci,
            summary.excluded_depth_loci,
            summary.output_bam.display()
        );
        eprintln!(
            "minorcall: calibration evidence -> {}",
            audit_path.display()
        );
    }
    Ok(())
}

/// Strand test and the artefact filters that are on, with their thresholds.
fn artifact_settings(a: &minorcall::artifact::ArtifactConfig) -> serde_json::Value {
    let mut filters = serde_json::Map::new();
    if a.independence_filter {
        filters.insert(
            "independence".into(),
            serde_json::json!({"alpha": a.independence_alpha}),
        );
    }
    if a.position_filter {
        filters.insert(
            "read_position".into(),
            serde_json::json!({"alpha": a.position_alpha, "ratio": a.position_ratio}),
        );
    }
    if a.amplicon_filter {
        filters.insert(
            "amplicon".into(),
            serde_json::json!({"alpha": a.amplicon_alpha, "ratio": a.amplicon_ratio,
                "min_molecules": a.amplicon_min_molecules, "max_af": a.amplicon_max_af}),
        );
    }
    serde_json::json!({
        "strand_test": a.strand_test.name(),
        "sor_max": a.sor_max,
        "filters": filters,
        "amplicons": a.amplicons,
    })
}

fn run_call(args: CallArgs) -> Result<()> {
    if !args.quiet
        && args
            .artifact_filters
            .contains(&ArtifactFilterArg::Independence)
    {
        eprintln!(
            "warning: --artifact-filters independence assumes sheared libraries. Amplicon libraries \
             share fragment coordinates, so true variants can be removed; check PASS counts with and \
             without it."
        );
    }
    if let Some(value) = args.min_af {
        profile::validate_floor("--min-af", value)?;
    }
    if let Some(value) = args.min_af_indel {
        profile::validate_floor("--min-af-indel", value)?;
    }
    let chosen_profile: Option<Profile> = args.profile.map(Into::into);
    let floors = profile::resolve_floors(chosen_profile, args.min_af, args.min_af_indel);
    let reference = args
        .reference
        .ok_or_else(|| anyhow::anyhow!("--reference is required"))?;
    let bam = args
        .bam
        .ok_or_else(|| anyhow::anyhow!("--bam is required"))?;
    let output = args.output;
    let stdout_output = output == std::path::Path::new("-");
    let output_format = args
        .output_format
        .map(|format| match format {
            OutputFormatArg::Vcf => OutputFormat::Vcf,
            OutputFormatArg::VcfGz => OutputFormat::VcfGz,
            OutputFormatArg::Bcf => OutputFormat::Bcf,
        })
        .unwrap_or_else(|| {
            let name = output.to_string_lossy();
            if name.ends_with(".vcf.gz") {
                OutputFormat::VcfGz
            } else if name.ends_with(".bcf") {
                OutputFormat::Bcf
            } else {
                OutputFormat::Vcf
            }
        });
    let cfg = CallerConfig {
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        min_depth: args.min_depth,
        min_alt_count: args.min_alt_count,
        alpha: args.alpha,
        strand_alpha: args.strand_alpha,
        max_depth: args.max_depth,
        alignment_mode: match args.alignment_mode {
            BaqArg::Htslib => AlignmentMode::HtslibBaq,
            BaqArg::LofreqLb => AlignmentMode::LofreqLb,
        },
        exclude_duplicates: !args.include_duplicates,
        threads: args.threads,
        chunk_size: args.chunk_size,
        call_indels: args.call_indels,
        max_indel_len: args.max_indel_len,
        max_indel_shift: args.max_indel_shift,
        max_aligned_event: args.max_aligned_event.unwrap_or_else(|| {
            args.max_indel_len
                .min(minorcall::alignment_quality::DEFAULT_MAX_EVENT)
        }),
        long_indels: match args.long_indels {
            LongIndelArg::Off => LongIndelPolicy::Off,
            LongIndelArg::Label => LongIndelPolicy::Label,
            LongIndelArg::Pass => LongIndelPolicy::Pass,
        },
        auto_indelqual: !args.require_indelqual,
        recalibrate_indelqual: !args.keep_indelqual,
        auto_alnqual: !args.require_alnqual,
        indel_calibration_max_phred: args.indel_calibration_max_phred,
        snv_calibration: !args.no_snv_calibration
            && !matches!(args.snv_model, SnvModelArg::Nominal),
        context_model: matches!(args.snv_model, SnvModelArg::Context)
            && !args.disable_context_model,
        linkage_rescue: !args.disable_linkage_rescue,
        emit_filtered: args.no_default_filter,
        output_format,
        min_af: floors.snv,
        min_af_indel: floors.indel,
        profile: chosen_profile.map(Profile::name),
        artifact: minorcall::artifact::ArtifactConfig {
            strand_test: match args.strand_test {
                StrandTestArg::Fisher => StrandTest::Fisher,
                StrandTestArg::Sor => StrandTest::Sor,
                StrandTestArg::Both => StrandTest::Both,
            },
            sor_max: args.sor_max,
            independence_filter: args
                .artifact_filters
                .contains(&ArtifactFilterArg::Independence),
            independence_alpha: args.independence_alpha,
            position_filter: args
                .artifact_filters
                .contains(&ArtifactFilterArg::ReadPosition),
            position_alpha: args.position_alpha,
            position_ratio: args.position_ratio,
            amplicon_filter: args.artifact_filters.contains(&ArtifactFilterArg::Amplicon),
            amplicon_alpha: args.amplicon_alpha,
            amplicon_ratio: args.amplicon_ratio,
            amplicon_min_molecules: args.amplicon_min_molecules,
            amplicon_max_af: args.amplicon_max_af,
            amplicons: args.amplicons.clone(),
        },
    };

    let interactive = std::io::stderr().is_terminal();
    let style = Style::detect(interactive, args.no_color);
    let progress_enabled = !args.quiet && interactive;
    if !args.quiet {
        eprintln!(
            "{}",
            report::header(env!("CARGO_PKG_VERSION"), &bam, cfg.threads, &style).trim_end()
        );
        eprintln!();
    }
    let started = Instant::now();
    let last_draw = Mutex::new(Instant::now() - Duration::from_secs(1));
    // Calling-stage start, as (time, chunks already complete), for the ETA.
    let calling_since: Mutex<Option<(Instant, usize)>> = Mutex::new(None);
    let progress = |event: ProgressEvent| {
        if !progress_enabled {
            return;
        }
        let (Ok(mut last), Ok(mut since)) = (last_draw.lock(), calling_since.lock()) else {
            return;
        };
        let finished =
            event.stage == Stage::Calling && event.completed_chunks >= event.total_chunks;
        if event.stage == Stage::Calling && !finished && last.elapsed() < Duration::from_millis(100)
        {
            return;
        }
        let eta = (event.stage == Stage::Calling).then(|| {
            let (t0, done0) = *since.get_or_insert((Instant::now(), event.completed_chunks));
            let done = event.completed_chunks.saturating_sub(done0);
            (done > 0).then(|| {
                let remaining = event.total_chunks.saturating_sub(event.completed_chunks);
                Duration::from_secs_f64(t0.elapsed().as_secs_f64() * remaining as f64 / done as f64)
            })
        });
        *last = Instant::now();
        let mut stderr = std::io::stderr().lock();
        let _ = write!(
            stderr,
            "{}",
            report::live_line(&event, eta.flatten(), &style)
        );
        let _ = stderr.flush();
    };
    let summary = match call_to_vcf_with_progress(
        &reference,
        &bam,
        &output,
        args.targets.as_deref(),
        args.primers.as_deref(),
        &args.sample,
        &cfg,
        Some(&progress),
    ) {
        Ok(summary) => summary,
        Err(error) => {
            // Leave the error on a clean line rather than after a half-drawn bar.
            if progress_enabled {
                eprint!("{}", report::CLEAR_LINE);
            }
            return Err(error);
        }
    };
    if progress_enabled {
        eprint!("{}", report::CLEAR_LINE);
    }

    let audit_path = match args.audit {
        Some(path) => Some(path),
        None if stdout_output => None,
        None => Some(PathBuf::from(format!("{}.audit.json", output.display()))),
    };
    if let Some(path) = &audit_path {
        if path == &output {
            bail!("--audit must differ from --output");
        }
        let audit = serde_json::json!({
            "tool": "minorcall",
            "version": env!("CARGO_PKG_VERSION"),
            "reference": reference,
            "bam": bam,
            "output": output,
            "targets": args.targets,
            "primers": args.primers,
            "sample": args.sample,
            "settings": {
                "min_mapq": cfg.min_mapq, "min_baseq": cfg.min_baseq,
                "min_depth": cfg.min_depth, "min_alt_count": cfg.min_alt_count,
                "alpha": cfg.alpha, "strand_alpha": cfg.strand_alpha,
                "max_depth": cfg.max_depth, "threads": cfg.threads,
                "chunk_size": cfg.chunk_size, "call_indels": cfg.call_indels,
                "max_indel_len": cfg.max_indel_len, "max_indel_shift": cfg.max_indel_shift,
                "max_aligned_event": cfg.max_aligned_event,
                "long_indels": match cfg.long_indels {
                    LongIndelPolicy::Off => "off",
                    LongIndelPolicy::Label => "label",
                    LongIndelPolicy::Pass => "pass",
                },
                "auto_indelqual": cfg.auto_indelqual,
                "linkage_rescue": cfg.linkage_rescue,
                "recalibrate_indelqual": cfg.recalibrate_indelqual,
                "auto_alnqual": cfg.auto_alnqual,
                "emit_filtered": cfg.emit_filtered,
                "min_af": cfg.min_af, "min_af_indel": cfg.min_af_indel,
                "profile": cfg.profile,
                "alignment_mode": match cfg.alignment_mode {
                    AlignmentMode::HtslibBaq => "htslib_extended_BAQ",
                    AlignmentMode::LofreqLb => "lofreq_lb"
                },
                "exclude_duplicates": cfg.exclude_duplicates,
                "bonferroni_tests": summary.callable_reference_bases * 3,
                "indel_bonferroni_tests": if cfg.call_indels { Some(summary.callable_reference_bases * 2) } else { None },
                "p_value_floor": 1e-30,
                "artifact_evidence": artifact_settings(&cfg.artifact),
            },
            "summary": summary,
            "significant_calls_by_af": noise_floor::audit_json(
                &summary.af_bands, summary.callable_reference_bases, cfg.min_af, cfg.min_af_indel),
        });
        serde_json::to_writer_pretty(File::create(path)?, &audit)?;
    }
    if !args.quiet {
        eprint!(
            "{}",
            report::render(
                &Report {
                    summary: &summary,
                    call_indels: cfg.call_indels,
                    emit_filtered: cfg.emit_filtered,
                    max_indel_len: cfg.max_indel_len,
                    max_aligned_event: cfg.max_aligned_event,
                    long_indels: cfg.long_indels,
                    profile: chosen_profile,
                    min_af: cfg.min_af,
                    min_af_indel: cfg.min_af_indel,
                    output: (!stdout_output).then_some(output.as_path()),
                    audit: audit_path.as_deref(),
                    elapsed: started.elapsed(),
                },
                &style,
            )
        );
    }
    Ok(())
}
