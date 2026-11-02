use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::alignment_prep::{annotate_bam, AlignmentPrepConfig};
use minorcall::artifact::StrandTest;
use minorcall::calibration::{calibrate_bam, CalibrationConfig};
use minorcall::noise_floor;
use minorcall::profile::{self, Profile};
use minorcall::report::{self, Report, Style};
use minorcall::{
    call_to_vcf_with_progress, CallerConfig, LongIndelPolicy, OutputFormat,
    ProgressEvent, Stage,
};
use std::fs::File;
use std::io::{IsTerminal, Write};
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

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

#[derive(Clone, ValueEnum)]
enum OutputFormatArg {
    Vcf,
    VcfGz,
    Bcf,
}

#[derive(Parser)]
#[command(
    name = "minorcall",
    version = concat!(env!("CARGO_PKG_VERSION"), " (", env!("MINORCALL_BUILD"), ")"),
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
    #[command(hide = true)]
    CalibrateIndels(CalibrateArgs),
    /// Add native lb and ai/ad alignment qualities to a BAM.
    #[command(hide = true)]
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
    /// Reconstruct local haplotypes and their frequencies from the PASS alleles of a VCF.
    ///
    /// Fits a mixture of haplotypes to what molecules show, including molecules that cover only part
    /// of a group of linked alleles; reports each haplotype with a bootstrap frequency interval.
    /// Windows of --max-span overlap by half and are joined into longer haplotypes where the major
    /// ones can be told apart; a join stops where two major haplotypes agree over a stretch longer
    /// than a fragment. A rare haplotype too unlike any of the chain's (a minor strain first found
    /// part-way along) is followed across windows as a block of its own. Other columns as in
    /// `haplotype`.
    Reconstruct(ReconstructArgs),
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
    /// VCF, VCF.GZ or BCF to annotate.
    vcf: PathBuf,
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// GFF3 with CDS features (NCBI or Ensembl style). Mature-peptide features name nsp-level changes.
    #[arg(short, long, required = true)]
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
    #[arg(short, long)]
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
    /// Run the haplotyping here instead of reading a table (needs --bam and --haplotype-effects):
    /// the same as `minorcall haplotype` with its defaults followed by --haplotypes. Use the
    /// separate command to change its settings or to keep the haplotype table.
    #[arg(long, requires_all = ["bam", "haplotype_effects"], conflicts_with = "haplotypes")]
    phase: bool,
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
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM the VCF was called from.
    #[arg(short, long, required = true)]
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
struct ReconstructArgs {
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM the VCF was called from.
    #[arg(short, long, required = true)]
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
    /// Widest stretch of reference (bp) one window may cover.
    #[arg(long, default_value_t = 1000)]
    max_span: i64,
    /// Molecules that must inform an allele, and a pair of alleles, for them to be linked.
    #[arg(long, default_value_t = 10)]
    min_molecules: usize,
    /// Molecules a haplotype needs to be reported.
    #[arg(long, default_value_t = 5)]
    min_haplotype_molecules: usize,
    /// Fraction of the molecules a haplotype needs to be reported.
    #[arg(long, default_value_t = 0.01)]
    min_haplotype_fraction: f64,
    /// Most haplotypes fitted to one group of linked alleles.
    #[arg(long, default_value_t = 12)]
    max_haplotypes: usize,
    /// Chance that a molecule shows the wrong base at an allele it informs, from sequencing and
    /// library error together. Reported frequencies are corrected for it. The default allows for
    /// amplicon and RT-PCR error (real amplicon data gave far more spurious haplotypes at 0.002);
    /// for clean shotgun libraries about 0.003 found more true haplotypes in simulations.
    #[arg(long, default_value_t = 0.01)]
    error_rate: f64,
    /// Also write rare haplotypes seen in only one window and below 5%: the least reliable output,
    /// mostly library errors and recombinants, off by default.
    #[arg(long)]
    keep_local: bool,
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
    /// Reference FASTA the BAM was aligned to.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    reference: Option<PathBuf>,
    /// Coordinate-sorted, indexed BAM.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    bam: Option<PathBuf>,
    /// Output VCF/VCF.GZ/BCF path (format from the extension); '-' streams VCF to standard output.
    #[arg(short, long, default_value = "-", help_heading = "Input and output")]
    output: PathBuf,
    /// Output encoding, when the extension is not enough.
    #[arg(long, value_enum, help_heading = "Input and output")]
    output_format: Option<OutputFormatArg>,
    /// Audit JSON path; defaults to OUTPUT.audit.json for file output.
    #[arg(long, help_heading = "Input and output")]
    audit: Option<PathBuf>,
    /// Sample name in the VCF.
    #[arg(short, long, default_value = "SAMPLE", help_heading = "Input and output")]
    sample: String,
    /// BED of regions to call; other positions are not examined.
    #[arg(long, help_heading = "Targeting")]
    targets: Option<PathBuf>,
    /// BED of primer-binding positions to mask.
    #[arg(long, help_heading = "Targeting")]
    primers: Option<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read and call filters")]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 10, help_heading = "Read and call filters")]
    min_baseq: u8,
    /// Minimum molecule depth at a site.
    #[arg(long, default_value_t = 10, help_heading = "Read and call filters")]
    min_depth: usize,
    /// Minimum alternate molecules.
    #[arg(long, default_value_t = 2, help_heading = "Read and call filters")]
    min_alt_count: usize,
    /// Family-wise significance level for the error test.
    #[arg(long, default_value_t = 0.05, help_heading = "Read and call filters")]
    alpha: f64,
    /// Include reads marked as duplicates.
    #[arg(long, help_heading = "Read and call filters")]
    include_duplicates: bool,
    /// Lowest allele fraction you care about, as a fraction (0.01 = 1%).
    /// Alleles below it are labelled LOW_AF and do not PASS; nothing else
    /// about the call changes. Default 0 (off). Overrides --profile.
    #[arg(long, help_heading = "Calling goals")]
    min_af: Option<f64>,
    /// Allele-fraction floor for indels when it should differ from --min-af
    /// (indel false positives rise faster than SNV ones below 0.5%).
    #[arg(long, help_heading = "Calling goals")]
    min_af_indel: Option<f64>,
    /// Documented bundle of allele-fraction floors for a goal (surveillance
    /// 5%, within-host 1%, ultra-low 0.25% SNV / 0.5% indel); the statistical
    /// model is the same. Explicit flags override it. `ultra-low` calls from
    /// one sample include recurrent site-specific artefacts that look like real
    /// variants for every caller; use replicates or a control.
    #[arg(long, value_enum, help_heading = "Calling goals")]
    profile: Option<ProfileArg>,
    /// Call substitutions only. By default short indels are called too; their BI/BD and
    /// ai/ad qualities are prepared internally.
    #[arg(long, help_heading = "Indels")]
    no_indels: bool,
    /// Longest indel called.
    #[arg(long, default_value_t = 50, help_heading = "Indels")]
    max_indel_len: usize,
    /// Use the BI/BD indel qualities already in the BAM (for example from `lofreq indelqual`)
    /// instead of recalibrating them. Advanced: supplied qualities are often
    /// miscalibrated for this model; on test data they gave many more indel calls.
    /// Reads without tags are still calibrated.
    #[arg(long, help_heading = "Indels")]
    keep_indelqual: bool,
    /// Worker threads (output order is deterministic).
    #[arg(short, long, default_value_t = 1, help_heading = "Performance and output")]
    threads: usize,
    /// Also write a haploid GT: 1 where the alternate fraction is at least F (0.5 for a majority
    /// consensus), else 0. For `bcftools consensus`; not what minorcall is designed to report,
    /// which is allele fractions in a mixed population.
    #[arg(long, value_name = "F", help_heading = "Genotype (advanced)")]
    genotype_min_af: Option<f64>,
    /// Write filtered candidates as well as PASS records.
    #[arg(long, help_heading = "Performance and output")]
    no_default_filter: bool,
    /// Print nothing to the terminal on success; errors are still reported.
    #[arg(short, long, help_heading = "Performance and output")]
    quiet: bool,
    /// Plain terminal output without colour. Also honoured: NO_COLOR.
    #[arg(long, help_heading = "Performance and output")]
    no_color: bool,

    // Settings with defaults chosen from the validation work; hidden from --help.
    #[arg(long, default_value_t = 0.001, hide = true)]
    strand_alpha: f64,
    #[arg(long, value_enum, default_value = "both", hide = true)]
    strand_test: StrandTestArg,
    #[arg(long, default_value_t = 3.0, hide = true)]
    sor_max: f64,
    #[arg(long, default_value_t = 2_000, hide = true)]
    chunk_size: usize,
    #[arg(long, default_value_t = 1_000, hide = true)]
    max_indel_shift: usize,
    #[arg(long, hide = true)]
    max_aligned_event: Option<usize>,
    #[arg(long, value_enum, default_value = "label", hide = true)]
    long_indels: LongIndelArg,
    #[arg(long, default_value_t = 60, hide = true)]
    indel_calibration_max_phred: u8,
    #[arg(long, hide = true)]
    disable_linkage_rescue: bool,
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
        Command::Reconstruct(args) => run_reconstruct(args),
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
        phase: args.phase,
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

fn run_reconstruct(args: ReconstructArgs) -> Result<()> {
    let cfg = minorcall::reconstruct::ReconstructConfig {
        reads: minorcall::haplotype::HaplotypeConfig {
            min_mapq: args.min_mapq,
            min_baseq: args.min_baseq,
            exclude_duplicates: !args.include_duplicates,
            max_span: args.max_span,
            min_molecules: args.min_molecules,
            min_haplotype_molecules: args.min_haplotype_molecules,
            min_haplotype_fraction: args.min_haplotype_fraction,
        },
        max_haplotypes: args.max_haplotypes,
        error_rate: args.error_rate,
        keep_local: args.keep_local,
    };
    let summary =
        minorcall::reconstruct::run(&args.reference, &args.bam, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::reconstruct::render_summary(&summary));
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
        let is_command = matches!(first.as_ref(), "call" | "calibrate-indels" | "alnqual" | "replicates" | "haplotype" | "reconstruct" | "annotate");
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
        context: true,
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

/// Strand test settings.
fn artifact_settings(a: &minorcall::artifact::ArtifactConfig) -> serde_json::Value {
    serde_json::json!({
        "strand_test": a.strand_test.name(),
        "sor_max": a.sor_max,
    })
}

fn run_call(args: CallArgs) -> Result<()> {
    if args.keep_indelqual && !args.quiet {
        eprintln!(
            "warning: --keep-indelqual uses the BI/BD qualities in the BAM as given. They were \
             not calibrated against this sample, and on test data they gave many more indel \
             calls than recalibration; check the indel PASS count with and without it."
        );
    }
    if let Some(value) = args.genotype_min_af {
        if !(value > 0.0 && value <= 1.0) {
            bail!("--genotype-min-af must be in (0, 1]");
        }
        if !args.quiet {
            eprintln!(
                "warning: --genotype-min-af writes a haploid GT (1 where the alternate fraction is at least {value}, else 0). \
                 It is useful for building a consensus with bcftools consensus, but it is not what minorcall was designed \
                 for: it reports allele fractions in a mixed population, and a 0/1 genotype hides that. Use only the PASS \
                 records (the default output) and do not read GT as a call of what is real."
            );
        }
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
    minorcall::preflight::check_call_inputs(&reference, &bam, &output, output_format)?;
    let cfg = CallerConfig {
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        min_depth: args.min_depth,
        min_alt_count: args.min_alt_count,
        alpha: args.alpha,
        strand_alpha: args.strand_alpha,
        max_depth: CallerConfig::default().max_depth,
        exclude_duplicates: !args.include_duplicates,
        threads: args.threads,
        chunk_size: args.chunk_size,
        call_indels: !args.no_indels,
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
        recalibrate_indelqual: !args.keep_indelqual,
        indel_calibration_max_phred: args.indel_calibration_max_phred,
        linkage_rescue: !args.disable_linkage_rescue,
        emit_filtered: args.no_default_filter,
        output_format,
        min_af: floors.snv,
        min_af_indel: floors.indel,
        genotype_min_af: args.genotype_min_af,
        profile: chosen_profile.map(Profile::name),
        artifact: minorcall::artifact::ArtifactConfig {
            strand_test: match args.strand_test {
                StrandTestArg::Fisher => StrandTest::Fisher,
                StrandTestArg::Sor => StrandTest::Sor,
                StrandTestArg::Both => StrandTest::Both,
            },
            sor_max: args.sor_max,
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
            "build": env!("MINORCALL_BUILD"),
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
                "linkage_rescue": cfg.linkage_rescue,
                "recalibrate_indelqual": cfg.recalibrate_indelqual,
                "emit_filtered": cfg.emit_filtered,
                "min_af": cfg.min_af, "min_af_indel": cfg.min_af_indel,
                "genotype_min_af": cfg.genotype_min_af,
                "profile": cfg.profile,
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
