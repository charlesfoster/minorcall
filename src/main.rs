use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::artifact::StrandTest;
use minorcall::noise_floor;
use minorcall::profile::{self, Profile};
use minorcall::report::{self, Report, Style};
use minorcall::ReadKind;
use minorcall::{call_to_vcf_with_progress, CallerConfig, OutputFormat, ProgressEvent, Stage};
use std::fs::File;
use std::io::{IsTerminal, Write};
use std::path::PathBuf;
use std::sync::Mutex;
use std::time::{Duration, Instant};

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
enum PlatformArg {
    /// Tell from the alignments
    Auto,
    /// Short accurate reads
    Illumina,
    /// Oxford Nanopore reads
    Ont,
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
    /// applies the alleles of each `minorcall haplotype` or `minorcall reconstruct` result together.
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
    /// `minorcall haplotype` or `minorcall reconstruct` output: write the combined protein effect
    /// of each haplotype to --haplotype-effects, next to what its alleles do alone (compensating
    /// frameshifts and alleles in one codon show up here).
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
    /// Default 500 (for nanopore reads four times the median aligned read length, 2000 to 5000).
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform: nanopore reads skip the bases beside the join of a split read and
    /// substitutions beside an indel of the read.
    #[arg(long, value_enum, default_value = "auto")]
    platform: PlatformArg,
    /// BED of primer intervals (as for `call --primers`): the bases of a read that starts or ends
    /// in one are the primer, not the template, and are not used.
    #[arg(long)]
    primers: Option<PathBuf>,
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
    /// Widest stretch of reference (bp) one window may cover. Default 1000 (for nanopore reads four times the median aligned read length, 2000 to 5000).
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform: nanopore reads skip the bases beside the join of a split read and
    /// substitutions beside an indel of the read.
    #[arg(long, value_enum, default_value = "auto")]
    platform: PlatformArg,
    /// BED of primer intervals (as for `call --primers`): the bases of a read that starts or ends
    /// in one are the primer, not the template, and are not used.
    #[arg(long)]
    primers: Option<PathBuf>,
    /// Molecules that must inform an allele, and a pair of alleles, for them to be linked.
    #[arg(long, default_value_t = 10)]
    min_molecules: usize,
    /// Molecules a haplotype needs to be reported.
    #[arg(long, default_value_t = 5)]
    min_haplotype_molecules: usize,
    /// Fraction of the molecules a haplotype needs to be reported. Default 0.01 (0.005 for long reads).
    #[arg(long)]
    min_haplotype_fraction: Option<f64>,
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
    /// Write per-read haplotype assignments (TSV) to this path.
    #[arg(long)]
    read_assignments: Option<PathBuf>,
    /// Write reconstructed haplotype sequences (FASTA) to this path.
    #[arg(long)]
    fasta: Option<PathBuf>,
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
    #[arg(
        short,
        long,
        default_value = "SAMPLE",
        help_heading = "Input and output"
    )]
    sample: String,
    /// BED of regions to call; other positions are not examined.
    #[arg(long, help_heading = "Targeting")]
    targets: Option<PathBuf>,
    /// BED of primer-binding positions. A read that starts or ends in a primer is the primer there,
    /// and those bases are not used; reads running through from a neighbouring amplicon are. Indels
    /// are not called at primer positions.
    #[arg(long, help_heading = "Targeting")]
    primers: Option<PathBuf>,
    /// BAM of a control prepared like the sample that cannot contain its variants (a
    /// reference stock, a negative or pre-treatment sample), aligned to the same reference.
    /// Alleles that pass in the sample and that a control also carries at a comparable
    /// fraction are filtered IN_CONTROL. Repeat for several controls. Never use a related
    /// sample: variants it shares with the sample would be removed.
    #[arg(long, value_name = "BAM", help_heading = "Control samples")]
    control: Vec<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read and call filters")]
    min_mapq: u8,
    /// Minimum base quality [default: 10; 20 for long reads].
    #[arg(long, help_heading = "Read and call filters")]
    min_baseq: Option<u8>,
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
    /// Sequencing platform, which decides the error models used.
    #[arg(
        long,
        value_enum,
        default_value = "auto",
        help_heading = "Input and output"
    )]
    platform: PlatformArg,
    /// Call substitutions only. By default short indels are called too.
    #[arg(long, help_heading = "Indels")]
    no_indels: bool,
    /// Longest indel called.
    #[arg(long, default_value_t = 50, help_heading = "Indels")]
    max_indel_len: usize,
    /// Worker threads (output order is deterministic).
    #[arg(
        short,
        long,
        default_value_t = 1,
        help_heading = "Performance and output"
    )]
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
    /// Print the explanation under each note of the report. By default the terminal shows the
    /// headlines and the full report is written to OUTPUT.log.
    #[arg(short, long, help_heading = "Performance and output")]
    verbose: bool,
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
    #[arg(long, hide = true)]
    disable_linkage_rescue: bool,
}

fn main() -> Result<()> {
    let cli = Cli::parse_from(normalize_legacy_args(std::env::args_os()));
    match cli.command {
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

/// The window for haplotypes of long reads when `--max-span` is not given: four times the median
/// aligned read length, at least 2000 and at most 5000 bases. Phase is chained from the reads, so
/// a window of a few read lengths is enough, and a wider one only admits patterns made by the
/// differing ends of short reads.
fn long_read_window(bam: &std::path::Path) -> Result<i64> {
    Ok((4 * minorcall::preflight::median_aligned_length(bam)?).clamp(2000, 5000))
}

/// Whether the reads of `bam` are long reads, from `--platform` or the alignments.
fn long_reads(platform: &PlatformArg, bam: &std::path::Path) -> Result<bool> {
    Ok(match platform {
        PlatformArg::Auto => minorcall::preflight::detect_read_kind(bam)? == ReadKind::Long,
        PlatformArg::Illumina => false,
        PlatformArg::Ont => true,
    })
}

fn run_reconstruct(args: ReconstructArgs) -> Result<()> {
    let long_reads = long_reads(&args.platform, &args.bam)?;
    let cfg = minorcall::reconstruct::ReconstructConfig {
        reads: minorcall::haplotype::HaplotypeConfig {
            min_mapq: args.min_mapq,
            min_baseq: args.min_baseq,
            exclude_duplicates: !args.include_duplicates,
            max_span: match (args.max_span, long_reads) {
                (Some(span), _) => span,
                (None, true) => long_read_window(&args.bam)?,
                (None, false) => 1000,
            },
            min_molecules: args.min_molecules,
            min_haplotype_molecules: args.min_haplotype_molecules,
            min_haplotype_fraction: args.min_haplotype_fraction.unwrap_or(if long_reads {
                0.005
            } else {
                0.01
            }),
            long_reads,
            primers: args.primers,
        },
        max_haplotypes: args.max_haplotypes,
        error_rate: args.error_rate,
        keep_local: args.keep_local,
        read_assignments: args.read_assignments,
        fasta: args.fasta,
    };
    let summary =
        minorcall::reconstruct::run(&args.reference, &args.bam, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::reconstruct::render_summary(&summary));
    }
    Ok(())
}

fn run_haplotype(args: HaplotypeArgs) -> Result<()> {
    let long_reads = long_reads(&args.platform, &args.bam)?;
    let cfg = minorcall::haplotype::HaplotypeConfig {
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        exclude_duplicates: !args.include_duplicates,
        max_span: match (args.max_span, long_reads) {
            (Some(span), _) => span,
            (None, true) => long_read_window(&args.bam)?,
            (None, false) => 500,
        },
        min_molecules: args.min_molecules,
        min_haplotype_molecules: args.min_haplotype_molecules,
        min_haplotype_fraction: args.min_haplotype_fraction,
        long_reads,
        primers: args.primers,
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
        let is_command = matches!(
            first.as_ref(),
            "call" | "replicates" | "haplotype" | "reconstruct" | "annotate"
        );
        let is_global_help = matches!(first.as_ref(), "--help" | "-h" | "--version" | "-V");
        if !is_command && !is_global_help {
            args.insert(1, "call".into());
        }
    }
    args
}

/// Strand test settings.
fn artifact_settings(a: &minorcall::artifact::ArtifactConfig) -> serde_json::Value {
    serde_json::json!({
        "strand_test": a.strand_test.name(),
        "sor_max": a.sor_max,
    })
}

fn run_call(args: CallArgs) -> Result<()> {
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
    for control in &args.control {
        minorcall::preflight::check_bam(control, "control BAM")?;
        if std::fs::canonicalize(control).ok() == std::fs::canonicalize(&bam).ok() {
            bail!("--control {} is the sample itself", control.display());
        }
    }
    let reads = match args.platform {
        PlatformArg::Auto => minorcall::preflight::detect_read_kind(&bam)?,
        PlatformArg::Illumina => ReadKind::Short,
        PlatformArg::Ont => ReadKind::Long,
    };
    // Only a courtesy warning: a BAM it cannot sample is not an error here.
    let primer_signs = if args.primers.is_none() {
        minorcall::preflight::primer_signs(&bam).ok().flatten()
    } else {
        None
    };
    let cfg = CallerConfig {
        reads,
        controls: args.control.clone(),
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq.unwrap_or(match reads {
            ReadKind::Short => 10,
            ReadKind::Long => 20,
        }),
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
            "alignment_ends": primer_signs.map(|s| serde_json::json!({"piled": s.piled, "primer_length_clip": s.clipped})),
            "controls": args.control,
            "sample": args.sample,
            "settings": {
                "reads": format!("{:?}", cfg.reads).to_lowercase(), "min_mapq": cfg.min_mapq, "min_baseq": cfg.min_baseq,
                "min_depth": cfg.min_depth, "min_alt_count": cfg.min_alt_count,
                "alpha": cfg.alpha, "strand_alpha": cfg.strand_alpha,
                "max_depth": cfg.max_depth, "threads": cfg.threads,
                "chunk_size": cfg.chunk_size, "call_indels": cfg.call_indels,
                "max_indel_len": cfg.max_indel_len,
                "linkage_rescue": cfg.linkage_rescue,
                "emit_filtered": cfg.emit_filtered,
                "min_af": cfg.min_af, "min_af_indel": cfg.min_af_indel,
                "genotype_min_af": cfg.genotype_min_af,
                "profile": cfg.profile,
                "exclude_duplicates": cfg.exclude_duplicates,
                "bonferroni_tests": summary.tested_reference_bases * 3,
                "indel_bonferroni_tests": if cfg.call_indels { Some(summary.tested_reference_bases * minorcall::INDEL_TESTS_PER_SITE) } else { None },
                "p_value_floor": 1e-30,
                "artifact_evidence": artifact_settings(&cfg.artifact),
            },
            "summary": summary,
            "significant_calls_by_af": noise_floor::audit_json(
                &summary.af_bands, summary.callable_reference_bases, cfg.min_af, cfg.min_af_indel),
        });
        serde_json::to_writer_pretty(File::create(path)?, &audit)?;
    }
    // The full report goes beside the output; the terminal shows the headlines.
    let log_path = (!stdout_output).then(|| PathBuf::from(format!("{}.log", output.display())));
    let render = |detail: bool, style: &Style| {
        report::render(
            &Report {
                summary: &summary,
                long_reads: cfg.reads == ReadKind::Long,
                small_indels_held: cfg.reads == ReadKind::Long
                    && cfg.call_indels
                    && cfg.controls.is_empty(),
                primers_in_reads: primer_signs
                    .filter(|s| s.primers_in_reads())
                    .map(|s| s.piled),
                call_indels: cfg.call_indels,
                emit_filtered: cfg.emit_filtered,
                max_indel_len: cfg.max_indel_len,
                profile: chosen_profile,
                min_af: cfg.min_af,
                min_af_indel: cfg.min_af_indel,
                output: (!stdout_output).then_some(output.as_path()),
                audit: audit_path.as_deref(),
                log: log_path.as_deref(),
                detail,
                elapsed: started.elapsed(),
            },
            style,
        )
    };
    if let Some(path) = &log_path {
        std::fs::write(path, render(true, &Style::plain()))?;
    }
    if !args.quiet {
        eprint!("{}", render(args.verbose || log_path.is_none(), &style));
    }
    Ok(())
}
