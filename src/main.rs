use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::artifact::StrandTest;
use minorcall::noise_floor;
use minorcall::preflight::{BaseQualities, Platform, ReadDetection};
use minorcall::report::{self, Report, Style};
use minorcall::ReadKind;
use minorcall::{call_to_vcf_with_progress, CallerConfig, OutputFormat, ProgressEvent, Stage};
use std::fs::File;
use std::io::{IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// `--platform`: the kind of reads, which picks the error models.
#[derive(Clone, Copy, ValueEnum)]
enum PlatformArg {
    /// Detect from the BAM
    Auto,
    /// Illumina and other short, accurate reads
    Illumina,
    /// Oxford Nanopore; chemistry from the read groups' basecall model, else R9
    Ont,
    /// Oxford Nanopore R9.4.1 or earlier
    #[value(name = "ont-r9")]
    OntR9,
    /// Oxford Nanopore R10.4.1 or later
    #[value(name = "ont-r10")]
    OntR10,
    /// PacBio HiFi
    Hifi,
    /// PacBio CLR and other PacBio reads with frequent indel errors
    Clr,
}

#[derive(Clone, Copy, ValueEnum)]
enum StrandTestArg {
    /// Fisher test significant at --strand-alpha
    Fisher,
    /// Strand odds ratio above --sor-max
    Sor,
    /// Both of these
    Both,
}

/// Help heading for advanced tuning options.
const ADVANCED: &str = "Advanced";

#[derive(Clone, Copy, ValueEnum)]
enum PhaseModeArg {
    /// Local read-backed phase blocks (`minorcall haplotype`)
    Haplotype,
    /// Mixture-model extended haplotypes (`minorcall reconstruct`)
    Reconstruct,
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
    about = "Low-frequency variant calling, consensus, haplotype reconstruction, and annotation from indexed BAMs"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Call low-frequency SNVs and indels from one indexed BAM.
    Call(Box<CallArgs>),
    /// Keep alleles that PASS across technical replicates of one sample.
    Replicates(ReplicatesArgs),
    /// Phase PASS alleles into local phase blocks covered end-to-end by molecules.
    Haplotype(HaplotypeArgs),
    /// Reconstruct extended local haplotypes and frequencies from PASS alleles.
    Reconstruct(ReconstructArgs),
    /// Add amino-acid consequences (INFO/MCSQ) from a GFF3 annotation.
    Annotate(AnnotateArgs),
    /// Build a consensus FASTA from called variants.
    Consensus(ConsensusArgs),
}

#[derive(Args)]
struct AnnotateArgs {
    /// Input VCF, VCF.GZ or BCF to annotate.
    vcf: PathBuf,
    /// Reference FASTA.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    reference: PathBuf,
    /// GFF3 annotation with CDS features (NCBI or Ensembl style).
    #[arg(short, long, required = true, help_heading = "Input and output")]
    gff: PathBuf,
    /// Output VCF/VCF.GZ/BCF path; '-' writes VCF to stdout.
    #[arg(short, long, default_value = "-", help_heading = "Input and output")]
    output: PathBuf,
    /// Also write the GFF3 in the form `bcftools csq` reads, for an independent check.
    #[arg(long, help_heading = "Input and output")]
    write_csq_gff: Option<PathBuf>,
    /// Suppress terminal summary output.
    #[arg(short, long, help_heading = "Input and output")]
    quiet: bool,
    /// BAM the VCF was called from; adds the residues molecules show at each codon.
    #[arg(short, long, help_heading = "Observed codons")]
    bam: Option<PathBuf>,
    /// Output TSV of the codons molecules show where PASS substitutions fall (requires --bam).
    #[arg(long, help_heading = "Observed codons")]
    codon_table: Option<PathBuf>,
    /// Haplotype TSV from `minorcall haplotype` or `minorcall reconstruct`.
    #[arg(long, help_heading = "Haplotype effects")]
    haplotypes: Option<PathBuf>,
    /// Output TSV of each haplotype's combined protein effects.
    #[arg(long, help_heading = "Haplotype effects")]
    haplotype_effects: Option<PathBuf>,
    /// Phase the reads of --bam here instead of reading --haplotypes (requires --haplotype-effects).
    #[arg(
        long,
        requires_all = ["bam", "haplotype_effects"],
        conflicts_with = "haplotypes",
        help_heading = "Haplotype effects"
    )]
    phase: bool,
    /// Phasing command run by --phase.
    #[arg(long, value_enum, default_value = "haplotype", help_heading = "Haplotype effects")]
    phase_mode: PhaseModeArg,
    /// Sequencing platform of --bam.
    #[arg(long, value_enum, default_value = "auto", help_heading = "Read filters (--bam)")]
    platform: PlatformArg,
    /// BED of primer intervals to mask at read ends.
    #[arg(long, help_heading = "Read filters (--bam)")]
    primers: Option<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters (--bam)")]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters (--bam)")]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long, help_heading = "Read filters (--bam)")]
    include_duplicates: bool,
    /// Radius (bp) for counting nearby PASS alleles in INFO/MCDENS.
    #[arg(long, default_value_t = 50, help_heading = "Density")]
    cluster_window: u64,
    /// Set INFO/MCCLUSTER when INFO/MCDENS reaches this count (0 = off).
    #[arg(long, default_value_t = 0, help_heading = "Density")]
    cluster_min: usize,
}

#[derive(Args)]
struct HaplotypeArgs {
    /// Reference FASTA.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    bam: PathBuf,
    /// VCF, VCF.GZ or BCF that `minorcall call` made from --bam (PASS alleles are used).
    #[arg(long, required = true, help_heading = "Input and output")]
    vcf: PathBuf,
    /// Output TSV table.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    output: PathBuf,
    /// Sequencing platform.
    #[arg(long, value_enum, default_value = "auto", help_heading = "Input and output")]
    platform: PlatformArg,
    /// Suppress terminal summary output.
    #[arg(short, long, help_heading = "Input and output")]
    quiet: bool,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters")]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters")]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long, help_heading = "Read filters")]
    include_duplicates: bool,
    /// BED of primer intervals to mask at read ends.
    #[arg(long, help_heading = "Read filters")]
    primers: Option<PathBuf>,
    /// Maximum phase block span in bp [default: 500 short reads; 4x median read length, 2000-5000, long reads].
    #[arg(long, help_heading = "Phase blocks")]
    max_span: Option<i64>,
    /// Minimum molecules informative at every allele of a phase block.
    #[arg(long, default_value_t = 10, help_heading = "Phase blocks")]
    min_molecules: usize,
    /// Minimum molecules supporting a reported haplotype.
    #[arg(long, default_value_t = 5, help_heading = "Haplotypes")]
    min_haplotype_molecules: usize,
    /// Minimum fraction of informative molecules for a reported haplotype.
    #[arg(long, default_value_t = 0.01, help_heading = "Haplotypes")]
    min_haplotype_fraction: f64,
}

#[derive(Args)]
struct ReconstructArgs {
    /// Reference FASTA.
    #[arg(short, long, help_heading = "Input and output")]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM.
    #[arg(short, long, help_heading = "Input and output")]
    bam: PathBuf,
    /// VCF, VCF.GZ or BCF that `minorcall call` made from --bam (PASS alleles are used).
    #[arg(long, help_heading = "Input and output")]
    vcf: PathBuf,
    /// Output haplotype table (TSV); sibling FASTA and split files share its stem.
    ///
    /// For example, `-o haps.tsv` also writes `haps.fasta` (unless `--no-fasta`), plus
    /// `haps.split.tsv` and `haps.split.fasta` (when `--chimeras both`).
    #[arg(short, long, required = true, value_name = "TSV", help_heading = "Input and output")]
    output: PathBuf,
    /// Sequencing platform.
    #[arg(long, value_enum, default_value = "auto", help_heading = "Input and output")]
    platform: PlatformArg,
    /// Which haplotypes to write: as reconstructed, with the mosaics split, or both.
    #[arg(long, value_enum, default_value = "both", help_heading = "Input and output")]
    chimeras: ChimerasArg,
    /// Do not write haplotype sequences (FASTA).
    #[arg(long, help_heading = "Additional outputs")]
    no_fasta: bool,
    /// How the FASTA is built [default: sites short reads; consensus long reads].
    #[arg(long, value_enum, help_heading = "Additional outputs")]
    fasta_mode: Option<FastaModeArg>,
    /// Write per-read haplotype assignments (TSV) to this path.
    #[arg(long, help_heading = "Additional outputs")]
    read_assignments: Option<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters")]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20, help_heading = "Read filters")]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long, help_heading = "Read filters")]
    include_duplicates: bool,
    /// BED of primer intervals to mask at read ends.
    #[arg(long, help_heading = "Read filters")]
    primers: Option<PathBuf>,
    /// Maximum window span in bp [default: 1000 short reads; from the read lengths, long reads].
    #[arg(long, help_heading = "Windows and linkage")]
    max_span: Option<i64>,
    /// Minimum informative molecules per allele and per linked allele pair.
    #[arg(long, default_value_t = 10, help_heading = "Windows and linkage")]
    min_molecules: usize,
    /// Chance that a molecule shows the wrong allele at a site it informs (0 < rate < 1).
    #[arg(long, default_value_t = 0.01, help_heading = "Haplotypes")]
    error_rate: f64,
    /// Minimum molecules supporting a reported haplotype.
    #[arg(long, default_value_t = 5, help_heading = "Haplotypes")]
    min_haplotype_molecules: usize,
    /// Minimum fraction of molecules for a reported haplotype [default: 0.01 short reads; 0.0025 long reads].
    #[arg(long, help_heading = "Haplotypes")]
    min_haplotype_fraction: Option<f64>,
    /// Most haplotypes reported in each phase block [default: no limit].
    #[arg(long, help_heading = "Haplotypes")]
    max_haplotypes_per_block: Option<usize>,
    /// Also report rare haplotypes (below 5%) found in only one --max-span window.
    #[arg(long, help_heading = "Haplotypes")]
    keep_local: bool,
    /// Worker threads (deterministic output order).
    #[arg(short, long, default_value_t = 1, help_heading = "Performance and output")]
    threads: usize,
    /// Suppress terminal summary output.
    #[arg(short, long, help_heading = "Performance and output")]
    quiet: bool,
}

#[derive(Copy, Clone, ValueEnum)]
enum ChimerasArg {
    /// Both; the split ones go to <TSV stem>.split.tsv and .split.fasta
    Both,
    /// As reconstructed, mosaics marked in the mosaic column
    Flag,
    /// With each mosaic's molecules returned to the haplotypes it copies
    Split,
}

#[derive(Copy, Clone, ValueEnum)]
enum FastaModeArg {
    /// Splice called alleles into the reference over the phase block's site span
    Sites,
    /// Extend across reads assigned to each haplotype; emit N where depth or agreement is low
    Consensus,
}

#[derive(Copy, Clone, ValueEnum)]
enum MaskCharArg {
    /// Uppercase N
    #[value(name = "N", alias = "n")]
    N,
    /// Hyphen '-'
    #[value(name = "-", alias = "dash")]
    Dash,
    /// Lowercase reference base
    #[value(name = "lower", alias = "lc")]
    Lower,
}

#[derive(Copy, Clone, ValueEnum)]
enum AmbiguousIndelArg {
    /// Keep the reference
    Skip,
    /// Mask its bases with --mask-char
    Mask,
}

#[derive(Args)]
struct ConsensusArgs {
    /// Reference FASTA.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    reference: PathBuf,
    /// Input VCF, VCF.GZ or BCF (PASS alleles are used by default).
    #[arg(long, required = true, help_heading = "Input and output")]
    vcf: PathBuf,
    /// Coordinate-sorted, indexed BAM, for low-depth masking and coverage metrics.
    #[arg(short, long, help_heading = "Input and output")]
    bam: Option<PathBuf>,
    /// BED of intervals to mask.
    #[arg(long, help_heading = "Masking and ambiguity")]
    mask: Option<PathBuf>,
    /// Output consensus FASTA path; '-' writes FASTA to stdout.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    output: PathBuf,
    /// Write a UCSC chain file lifting reference coordinates over to the consensus ('-' for stdout).
    #[arg(short, long, help_heading = "Input and output")]
    chain: Option<PathBuf>,
    /// Minimum allele fraction to apply a variant.
    #[arg(long, default_value_t = 0.5, help_heading = "Variant selection")]
    min_af: f64,
    /// Minimum allele fraction to apply an indel [default: --min-af].
    #[arg(long, help_heading = "Variant selection")]
    min_af_indel: Option<f64>,
    /// Apply SNVs (and length-preserving MNVs) only; skip insertions and deletions.
    #[arg(long, help_heading = "Variant selection")]
    no_indels: bool,
    /// Include non-PASS VCF records instead of restricting to PASS.
    #[arg(long, help_heading = "Variant selection")]
    include_filtered: bool,
    /// Mask sites with usable BAM depth below this count (requires --bam; 0 disables depth masking).
    #[arg(long, default_value_t = 10, help_heading = "Masking and ambiguity")]
    min_depth: usize,
    /// Emit IUPAC ambiguity codes at unmasked SNVs where at least two alleles reach this fraction.
    #[arg(long, value_name = "F", help_heading = "Masking and ambiguity")]
    iupac_min_af: Option<f64>,
    /// What to do with an indel between --iupac-min-af and --min-af-indel.
    #[arg(long, value_enum, default_value = "skip", help_heading = "Masking and ambiguity")]
    ambiguous_indel: AmbiguousIndelArg,
    /// Character used at masked sites ('N', '-', or 'lower' for lowercase reference).
    #[arg(long, value_enum, default_value = "N", allow_hyphen_values = true, help_heading = "Masking and ambiguity")]
    mask_char: MaskCharArg,
    /// Strip leading and trailing N / '-' bases from each contig (and clip --chain coordinates).
    #[arg(long, help_heading = "Masking and ambiguity")]
    trim_ns: bool,
    /// Minimum mapping quality when reading --bam.
    #[arg(long, default_value_t = 20, help_heading = "Read filters (--bam)")]
    min_mapq: u8,
    /// Minimum base quality when reading --bam [default: 10 short reads; 20 long reads].
    #[arg(long, help_heading = "Read filters (--bam)")]
    min_baseq: Option<u8>,
    /// Include reads marked as duplicates when reading --bam.
    #[arg(long, help_heading = "Read filters (--bam)")]
    include_duplicates: bool,
    /// Sequencing platform of --bam.
    #[arg(long, value_enum, default_value = "auto", help_heading = "Read filters (--bam)")]
    platform: PlatformArg,
    /// BED of primer intervals to mask at read ends when reading --bam.
    #[arg(long, help_heading = "Read filters (--bam)")]
    primers: Option<PathBuf>,
    /// Output FASTA sequence name for a single-contig reference.
    #[arg(long, help_heading = "Formatting and performance")]
    name: Option<String>,
    /// Prefix prepended to every output FASTA contig name (e.g. '<SAMPLE>_').
    #[arg(long, help_heading = "Formatting and performance")]
    prefix: Option<String>,
    /// Worker threads (deterministic contig output order).
    #[arg(short, long, default_value_t = 1, help_heading = "Formatting and performance")]
    threads: usize,
    /// Suppress terminal summary output.
    #[arg(short, long, help_heading = "Formatting and performance")]
    quiet: bool,
}

#[derive(Args)]
struct ReplicatesArgs {
    /// Two or more VCF, VCF.GZ or BCF files from `minorcall call`, one per technical replicate.
    #[arg(required = true, num_args = 2..)]
    inputs: Vec<PathBuf>,
    /// Output VCF/VCF.GZ/BCF path; '-' writes VCF to stdout.
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Minimum replicates in which an allele must PASS [default: all].
    #[arg(long)]
    min_replicates: Option<usize>,
    /// Comma-separated sample column names, in input order.
    #[arg(long, value_delimiter = ',')]
    names: Vec<String>,
    /// Write alleles failing replicate concordance (filtered REPLICATE_SUPPORT).
    #[arg(long)]
    keep_filtered: bool,
    /// Suppress terminal summary output.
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
    /// Output VCF/VCF.GZ/BCF path; '-' writes VCF to stdout.
    #[arg(short, long, default_value = "-", help_heading = "Input and output")]
    output: PathBuf,
    /// Output encoding when not inferred from the extension.
    #[arg(long, value_enum, help_heading = "Input and output")]
    output_format: Option<OutputFormatArg>,
    /// Audit JSON path [default: OUTPUT.audit.json].
    #[arg(long, help_heading = "Input and output")]
    audit: Option<PathBuf>,
    /// Sample name in the VCF [default: the read-group SM, else the BAM file name].
    #[arg(short, long, help_heading = "Input and output")]
    sample: Option<String>,
    /// BED of target intervals to call.
    #[arg(long, help_heading = "Targeting")]
    targets: Option<PathBuf>,
    /// BED of primer intervals to mask at read ends and exclude from indel calls.
    #[arg(long, help_heading = "Targeting")]
    primers: Option<PathBuf>,
    /// Control BAM that cannot carry the sample's variants (repeatable).
    #[arg(long, value_name = "BAM", help_heading = "Control samples")]
    control: Vec<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20, help_heading = "Read and call filters")]
    min_mapq: u8,
    /// Minimum base quality [default: 10 short reads; 20 long reads].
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
    /// Minimum allele fraction to PASS, e.g. 0.01 for 1% [default: off].
    #[arg(long, help_heading = "Allele-fraction floor")]
    min_af: Option<f64>,
    /// Minimum allele fraction for an indel to PASS [default: --min-af].
    #[arg(long, help_heading = "Allele-fraction floor")]
    min_af_indel: Option<f64>,
    /// Sequencing platform, which picks the error models; give it when known.
    #[arg(long, value_enum, default_value = "auto", help_heading = "Input and output")]
    platform: PlatformArg,
    /// Call SNVs only.
    #[arg(long, help_heading = "Indels")]
    no_indels: bool,
    /// Longest indel called (bp).
    #[arg(long, default_value_t = 50, help_heading = "Indels")]
    max_indel_len: usize,
    /// Read depth above which molecules are subsampled (0 = no cap).
    #[arg(long, default_value_t = 100_000, help_heading = "Performance and output")]
    max_depth: usize,
    /// Worker threads (deterministic output order).
    #[arg(short, long, default_value_t = 1, help_heading = "Performance and output")]
    threads: usize,
    /// Also write a haploid GT (1 if AF >= F, else 0) for `bcftools consensus`.
    #[arg(long, value_name = "F", help_heading = "Genotype (advanced)")]
    genotype_min_af: Option<f64>,
    /// Also write filtered candidates, with their FILTER reasons (for `minorcall replicates`).
    #[arg(long, help_heading = "Performance and output")]
    keep_filtered: bool,
    /// Suppress terminal output on success (errors still print).
    #[arg(short, long, help_heading = "Performance and output")]
    quiet: bool,
    /// Print the full report to the terminal (it is always written to OUTPUT.log).
    #[arg(short, long, help_heading = "Performance and output")]
    verbose: bool,
    /// Disable coloured terminal output (also respects NO_COLOR).
    #[arg(long, help_heading = "Performance and output")]
    no_color: bool,

    // Advanced tuning options: listed by --help, not by -h.
    /// Significance level of the strand-bias test.
    #[arg(long, default_value_t = 0.001, hide_short_help = true, help_heading = ADVANCED)]
    strand_alpha: f64,
    /// How STRAND_BIAS is decided.
    #[arg(long, value_enum, default_value = "both", hide_short_help = true, help_heading = ADVANCED)]
    strand_test: StrandTestArg,
    /// Strand odds ratio above which the imbalance counts as large.
    #[arg(long, default_value_t = 3.0, hide_short_help = true, help_heading = ADVANCED)]
    sor_max: f64,
    /// Reference positions per work chunk [default: 2000 short reads; median read length, 2000-4000, long reads].
    #[arg(long, hide_short_help = true, help_heading = ADVANCED)]
    chunk_size: Option<usize>,
    /// Do not pass calls by linkage to nearby alleles (LINK, HLINK, LINKX).
    #[arg(long, hide_short_help = true, help_heading = ADVANCED)]
    disable_linkage_rescue: bool,
    /// Read depth the SNV error model learns from (0 = every read the calls use).
    #[arg(long, default_value_t = 10_000, hide_short_help = true, help_heading = ADVANCED)]
    snv_train_depth: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::Call(args) => run_call(*args),
        Command::Replicates(args) => run_replicates(args),
        Command::Haplotype(args) => run_haplotype(args),
        Command::Reconstruct(args) => run_reconstruct(args),
        Command::Annotate(args) => run_annotate(args),
        Command::Consensus(args) => run_consensus(args),
    }
}

fn to_platform(platform: PlatformArg) -> Option<Platform> {
    match platform {
        PlatformArg::Auto => None,
        PlatformArg::Illumina => Some(Platform::Illumina),
        PlatformArg::Ont | PlatformArg::OntR9 | PlatformArg::OntR10 => Some(Platform::Nanopore),
        PlatformArg::Hifi => Some(Platform::HiFi),
        PlatformArg::Clr => Some(Platform::Clr),
    }
}

fn to_chemistry(platform: PlatformArg) -> Option<minorcall::preflight::Chemistry> {
    use minorcall::preflight::Chemistry;
    match platform {
        PlatformArg::OntR9 => Some(Chemistry::R9),
        PlatformArg::OntR10 => Some(Chemistry::R10),
        _ => None,
    }
}

fn run_annotate(args: AnnotateArgs) -> Result<()> {
    let mut inputs: Vec<(String, PathBuf)> = vec![
        ("input VCF".to_owned(), args.vcf.clone()),
        ("--reference".to_owned(), args.reference.clone()),
        ("--gff".to_owned(), args.gff.clone()),
    ];
    if let Some(bam) = &args.bam {
        push_bam_inputs(&mut inputs, "--bam", bam);
    }
    if let Some(primers) = &args.primers {
        inputs.push(("--primers".to_owned(), primers.clone()));
    }
    if let Some(haplotypes) = &args.haplotypes {
        inputs.push(("--haplotypes".to_owned(), haplotypes.clone()));
    }
    let mut outputs: Vec<(&str, &Path)> = Vec::new();
    if args.output != Path::new("-") {
        outputs.push(("--output", &args.output));
    }
    if let Some(path) = args.write_csq_gff.as_deref() {
        outputs.push(("--write-csq-gff", path));
    }
    if let Some(path) = args.codon_table.as_deref() {
        outputs.push(("--codon-table", path));
    }
    if let Some(path) = args.haplotype_effects.as_deref() {
        outputs.push(("--haplotype-effects", path));
    }
    let in_refs: Vec<(&str, &Path)> = inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
    check_io_paths("annotate", &in_refs, &outputs)?;
    let opts = minorcall::annotate::AnnotateOptions {
        bam: args.bam,
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq,
        exclude_duplicates: !args.include_duplicates,
        platform: to_platform(args.platform),
        primers: args.primers,
        codon_table: args.codon_table,
        haplotypes: args.haplotypes,
        haplotype_effects: args.haplotype_effects,
        phase: args.phase,
        phase_mode: match args.phase_mode {
            PhaseModeArg::Haplotype => minorcall::annotate::PhaseMode::Haplotype,
            PhaseModeArg::Reconstruct => minorcall::annotate::PhaseMode::Reconstruct,
        },
        cluster_window: args.cluster_window,
        cluster_min: args.cluster_min,
    };
    minorcall::annotate::validate_options(&opts)?;
    if let Some(path) = &args.write_csq_gff {
        minorcall::annotate::write_csq_gff(&args.reference, &args.gff, path)?;
    }
    let summary =
        minorcall::annotate::annotate(&args.vcf, &args.reference, &args.gff, &args.output, &opts)?;
    if !args.quiet {
        eprint!("{}", minorcall::annotate::render_summary(&summary, &summary_style()));
    }
    Ok(())
}

/// The kind of reads of `bam`, from `--platform` or the alignments.
fn detect(platform: &PlatformArg, bam: &std::path::Path) -> Result<ReadDetection> {
    minorcall::preflight::detect_platform(bam, to_platform(*platform), to_chemistry(*platform))
}

/// Icons and colour for the summaries of the commands that work on `call` output.
fn summary_style() -> Style {
    Style::detect(std::io::stderr().is_terminal(), false)
}

/// The kind of reads of `bam`; the platform line goes to stderr unless `quiet`.
fn long_reads(platform: &PlatformArg, bam: &std::path::Path, quiet: bool) -> Result<ReadDetection> {
    let detection = detect(platform, bam)?;
    if !quiet {
        eprintln!("  Reads: {}", detection.brief());
        let style = summary_style();
        for notice in detection.notices() {
            eprintln!("  {} {notice}", style.warn());
        }
    }
    Ok(detection)
}

fn run_reconstruct(args: ReconstructArgs) -> Result<()> {
    let (reference, bam, vcf) = (args.reference, args.bam, args.vcf);
    // Named from --output: haplotypes.tsv -> haplotypes.fasta, haplotypes.split.tsv and
    // haplotypes.split.fasta.
    let named = |suffix: &str| {
        let mut name = args.output.with_extension("").into_os_string();
        name.push(suffix);
        PathBuf::from(name)
    };
    let extension = args
        .output
        .extension()
        .map_or("tsv".to_owned(), |e| e.to_string_lossy().into_owned());
    let fasta = (!args.no_fasta).then(|| named(".fasta"));
    let also_split = matches!(args.chimeras, ChimerasArg::Both).then(|| {
        (named(&format!(".split.{extension}")), (!args.no_fasta).then(|| named(".split.fasta")))
    });
    let mut inputs: Vec<(String, PathBuf)> = vec![
        ("--reference".to_owned(), reference.clone()),
        ("--vcf".to_owned(), vcf.clone()),
    ];
    push_bam_inputs(&mut inputs, "--bam", &bam);
    if let Some(p) = args.primers.as_deref() {
        inputs.push(("--primers".to_owned(), p.to_path_buf()));
    }
    let in_refs: Vec<(&str, &Path)> = inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
    check_reconstruct_output_paths(
        &in_refs,
        &args.output,
        fasta.as_deref(),
        also_split
            .as_ref()
            .map(|(t, f)| (t.as_path(), f.as_deref())),
        args.read_assignments.as_deref(),
    )?;
    if let Some(span) = args.max_span {
        if span <= 0 || span > i64::from(i32::MAX) {
            bail!("--max-span must be between 1 and {}", i32::MAX);
        }
    }
    if let Some(frac) = args.min_haplotype_fraction {
        if !frac.is_finite() || !(0.0..=1.0).contains(&frac) {
            bail!("--min-haplotype-fraction must be a finite fraction in [0, 1]");
        }
    }
    if !args.error_rate.is_finite() || args.error_rate <= 0.0 || args.error_rate >= 1.0 {
        bail!("--error-rate must be greater than 0 and less than 1");
    }
    let detection = long_reads(&args.platform, &bam, args.quiet)?;
    let long_reads = detection.reads == ReadKind::Long;
    let window = match (args.max_span, long_reads) {
        (None, true) => {
            let w = minorcall::preflight::reconstruct_window(&bam)?;
            if !args.quiet && w.spanning > 0 {
                eprintln!(
                    "  Window: {} bp, the span of the {} longest reads",
                    report::thousands(w.span as u64),
                    report::thousands(w.spanning as u64)
                );
            } else if !args.quiet {
                eprintln!(
                    "  Window: {} bp, four times the median read length",
                    report::thousands(w.span as u64)
                );
            }
            Some(w.span)
        }
        (span, _) => span,
    };
    let cfg = minorcall::reconstruct::ReconstructConfig {
        reads: minorcall::haplotype::HaplotypeConfig {
            min_mapq: args.min_mapq,
            min_baseq: detection.qualities.effective_min_baseq(args.min_baseq),
            exclude_duplicates: !args.include_duplicates,
            max_span: window.unwrap_or(1000),
            min_molecules: args.min_molecules,
            min_haplotype_molecules: args.min_haplotype_molecules,
            min_haplotype_fraction: args
                .min_haplotype_fraction
                .unwrap_or(detection.tuning().min_haplotype_fraction),
            long_reads,
            primers: args.primers,
            tuning: detection.tuning(),
        },
        max_haplotypes: args.max_haplotypes_per_block.unwrap_or(usize::MAX),
        error_rate: args.error_rate,
        keep_local: args.keep_local,
        read_assignments: args.read_assignments,
        fasta,
        fasta_mode: match args.fasta_mode.unwrap_or(if long_reads {
            FastaModeArg::Consensus
        } else {
            FastaModeArg::Sites
        }) {
            FastaModeArg::Sites => minorcall::reconstruct::FastaMode::Sites,
            FastaModeArg::Consensus => minorcall::reconstruct::FastaMode::Consensus,
        },
        chimeras: match args.chimeras {
            ChimerasArg::Both | ChimerasArg::Flag => minorcall::reconstruct::ChimeraMode::Flag,
            ChimerasArg::Split => minorcall::reconstruct::ChimeraMode::Split,
        },
        also_split,
        threads: args.threads,
    };
    let summary =
        minorcall::reconstruct::run(&reference, &bam, &vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::reconstruct::render_summary(&summary, &summary_style()));
    }
    Ok(())
}

fn run_haplotype(args: HaplotypeArgs) -> Result<()> {
    let mut inputs: Vec<(String, PathBuf)> = vec![
        ("--reference".to_owned(), args.reference.clone()),
        ("--vcf".to_owned(), args.vcf.clone()),
    ];
    push_bam_inputs(&mut inputs, "--bam", &args.bam);
    if let Some(p) = &args.primers {
        inputs.push(("--primers".to_owned(), p.clone()));
    }
    let in_refs: Vec<(&str, &Path)> = inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
    check_io_paths("haplotype", &in_refs, &[("--output", &args.output)])?;
    if let Some(span) = args.max_span {
        if span <= 0 || span > i64::from(i32::MAX) {
            bail!("--max-span must be between 1 and {}", i32::MAX);
        }
    }
    if !args.min_haplotype_fraction.is_finite()
        || !(0.0..=1.0).contains(&args.min_haplotype_fraction)
    {
        bail!("--min-haplotype-fraction must be a finite fraction in [0, 1]");
    }
    let detection = long_reads(&args.platform, &args.bam, args.quiet)?;
    let long_reads = detection.reads == ReadKind::Long;
    let cfg = minorcall::haplotype::HaplotypeConfig {
        min_mapq: args.min_mapq,
        min_baseq: detection.qualities.effective_min_baseq(args.min_baseq),
        exclude_duplicates: !args.include_duplicates,
        max_span: match (args.max_span, long_reads) {
            (Some(span), _) => span,
            (None, true) => minorcall::preflight::long_read_window(&args.bam)?,
            (None, false) => 500,
        },
        min_molecules: args.min_molecules,
        min_haplotype_molecules: args.min_haplotype_molecules,
        min_haplotype_fraction: args.min_haplotype_fraction,
        long_reads,
        primers: args.primers,
        tuning: detection.tuning(),
    };
    let summary =
        minorcall::haplotype::run(&args.reference, &args.bam, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::haplotype::render_summary(&summary));
    }
    Ok(())
}

fn run_consensus(args: ConsensusArgs) -> Result<()> {
    let mut inputs: Vec<(String, PathBuf)> = vec![
        ("--reference".to_owned(), args.reference.clone()),
        ("--vcf".to_owned(), args.vcf.clone()),
    ];
    if let Some(bam_path) = &args.bam {
        push_bam_inputs(&mut inputs, "--bam", bam_path);
    }
    if let Some(mask) = &args.mask {
        inputs.push(("--mask".to_owned(), mask.clone()));
    }
    if let Some(primers) = &args.primers {
        inputs.push(("--primers".to_owned(), primers.clone()));
    }
    let mut outputs: Vec<(&str, &Path)> = Vec::new();
    if args.output != Path::new("-") {
        outputs.push(("--output", &args.output));
    }
    if let Some(chain) = args.chain.as_deref() {
        if chain != Path::new("-") {
            outputs.push(("--chain", chain));
        }
    }
    let in_refs: Vec<(&str, &Path)> = inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
    check_io_paths("consensus", &in_refs, &outputs)?;
    let (long_reads, min_baseq) = if let Some(bam_path) = &args.bam {
        let detection = long_reads(&args.platform, bam_path, args.quiet)?;
        if detection.qualities == minorcall::preflight::BaseQualities::Missing {
            bail!(
                "{} carries no base qualities (`*` in SAM): minorcall needs them; align the reads from FASTQ",
                bam_path.display()
            );
        }
        let lr = detection.reads == ReadKind::Long;
        let base_bq = args.min_baseq.unwrap_or(detection.tuning().min_baseq);
        (lr, detection.qualities.effective_min_baseq(base_bq))
    } else {
        let lr = matches!(
            args.platform,
            PlatformArg::Ont | PlatformArg::OntR9 | PlatformArg::OntR10 | PlatformArg::Hifi | PlatformArg::Clr
        );
        (lr, args.min_baseq.unwrap_or(if lr { 20 } else { 10 }))
    };
    let cfg = minorcall::consensus::ConsensusConfig {
        bam: args.bam,
        mask: args.mask,
        primers: args.primers,
        chain: args.chain,
        min_af: args.min_af,
        indel_min_af: args.min_af_indel,
        no_indels: args.no_indels,
        include_filtered: args.include_filtered,
        min_depth: args.min_depth,
        iupac_min_af: args.iupac_min_af,
        ambiguous_indel: match args.ambiguous_indel {
            AmbiguousIndelArg::Skip => minorcall::consensus::AmbiguousIndel::Skip,
            AmbiguousIndelArg::Mask => minorcall::consensus::AmbiguousIndel::Mask,
        },
        mask_char: match args.mask_char {
            MaskCharArg::N => minorcall::consensus::MaskChar::N,
            MaskCharArg::Dash => minorcall::consensus::MaskChar::Dash,
            MaskCharArg::Lower => minorcall::consensus::MaskChar::Lower,
        },
        trim_ns: args.trim_ns,
        min_mapq: args.min_mapq,
        min_baseq,
        exclude_duplicates: !args.include_duplicates,
        long_reads,
        name: args.name,
        prefix: args.prefix,
        threads: args.threads,
    };
    let summary = minorcall::consensus::run(&args.reference, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::consensus::render_summary(&summary, &summary_style()));
    }
    Ok(())
}

fn run_replicates(args: ReplicatesArgs) -> Result<()> {
    let in_refs: Vec<(&str, &Path)> = args.inputs.iter().map(|p| ("input VCF", p.as_path())).collect();
    let outputs: Vec<(&str, &Path)> = if args.output != Path::new("-") {
        vec![("--output", &args.output)]
    } else {
        Vec::new()
    };
    check_io_paths("replicates", &in_refs, &outputs)?;
    let cfg = minorcall::replicates::ReplicateConfig {
        min_replicates: args.min_replicates,
        names: args.names,
        emit_unsupported: args.keep_filtered,
    };
    let summary = minorcall::replicates::combine(&args.inputs, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::replicates::render_summary(&summary, &summary_style()));
    }
    Ok(())
}

/// The characters a sample name may have: letters, digits and `_.-` (the check in `call_to_vcf`).
fn is_sample_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b"_.-".contains(&b)
}

/// `raw` with each run of other characters replaced by one `_`, or `SAMPLE` if none is left.
fn sanitize_sample_name(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for b in raw.bytes() {
        if is_sample_byte(b) {
            out.push(b as char);
        } else if !out.ends_with('_') {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "SAMPLE".to_owned()
    } else {
        trimmed.to_owned()
    }
}

/// The sample name the BAM gives: its read groups' one SM, else the file name without `.bam`.
fn sample_name(bam: &std::path::Path) -> String {
    use rust_htslib::bam::Read;
    let from_header = rust_htslib::bam::Reader::from_path(bam).ok().and_then(|reader| {
        let header = rust_htslib::bam::Header::from_template(reader.header()).to_hashmap();
        let mut names: Vec<String> = header
            .get("RG")
            .into_iter()
            .flatten()
            .filter_map(|rg| rg.get("SM").cloned())
            .filter(|sm| !sm.trim().is_empty())
            .collect();
        names.sort();
        names.dedup();
        (names.len() == 1).then(|| names.remove(0))
    });
    let raw = from_header
        .or_else(|| {
            let stem = bam.file_name()?.to_string_lossy().trim_end_matches(".bam").to_owned();
            (!stem.is_empty()).then_some(stem)
        })
        .unwrap_or_default();
    sanitize_sample_name(&raw)
}

/// Strand test settings.
fn artifact_settings(a: &minorcall::artifact::ArtifactConfig) -> serde_json::Value {
    serde_json::json!({
        "strand_test": a.strand_test.name(),
        "sor_max": a.sor_max,
    })
}

fn run_call(args: CallArgs) -> Result<()> {
    for (name, value) in [("--alpha", args.alpha), ("--strand-alpha", args.strand_alpha)] {
        if !(value.is_finite() && value > 0.0 && value <= 1.0) {
            bail!("{name} must be a finite probability in (0, 1]");
        }
    }
    if args.sor_max.is_nan() || args.sor_max < 0.0 {
        bail!("--sor-max must be non-negative");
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
    for (name, value) in [("--min-af", args.min_af), ("--min-af-indel", args.min_af_indel)] {
        if value.is_some_and(|v| !v.is_finite() || !(0.0..1.0).contains(&v)) {
            bail!("{name} must be a fraction in [0, 1), for example 0.01 for 1%");
        }
    }
    let min_af = args.min_af.unwrap_or(0.0);
    let min_af_indel = args.min_af_indel.unwrap_or(min_af);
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
            if name.ends_with(".vcf.gz") || name.ends_with(".vcf.bgz") {
                OutputFormat::VcfGz
            } else if name.ends_with(".bcf") {
                OutputFormat::Bcf
            } else {
                OutputFormat::Vcf
            }
        });
    minorcall::preflight::check_call_inputs(&reference, &bam, &output, output_format)?;
    let audit_path = match args.audit {
        Some(path) => Some(path),
        None if stdout_output => None,
        None => Some(PathBuf::from(format!("{}.audit.json", output.display()))),
    };
    let log_path = (!stdout_output).then(|| PathBuf::from(format!("{}.log", output.display())));
    {
        let mut inputs: Vec<(String, PathBuf)> = vec![("--reference".to_owned(), reference.clone())];
        push_bam_inputs(&mut inputs, "--bam", &bam);
        if let Some(p) = &args.targets {
            inputs.push(("--targets".to_owned(), p.clone()));
        }
        if let Some(p) = &args.primers {
            inputs.push(("--primers".to_owned(), p.clone()));
        }
        for c in &args.control {
            push_bam_inputs(&mut inputs, "--control", c);
        }
        let mut outputs: Vec<(&str, &Path)> = Vec::new();
        if !stdout_output {
            outputs.push(("--output", &output));
        }
        if let Some(p) = audit_path.as_deref() {
            outputs.push(("--audit", p));
        }
        if let Some(p) = log_path.as_deref() {
            outputs.push(("automatic .log", p));
        }
        let in_refs: Vec<(&str, &Path)> =
            inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
        check_io_paths("call", &in_refs, &outputs)?;
    }
    // The audit is written after the run: a directory that is not there should stop it now.
    if let Some(dir) = audit_path.as_deref().and_then(Path::parent) {
        if !dir.as_os_str().is_empty() && !dir.is_dir() {
            bail!("--audit directory {} does not exist", dir.display());
        }
    }
    for control in &args.control {
        minorcall::preflight::check_bam(control, "control BAM")?;
        if same_existing_file(control, &bam) {
            bail!("--control {} is the sample itself", control.display());
        }
    }
    let detection = detect(&args.platform, &bam)?;
    let reads = detection.reads;
    if detection.qualities == minorcall::preflight::BaseQualities::Missing {
        bail!(
            "{} carries no base qualities (`*` in SAM): minorcall needs them; align the reads from FASTQ",
            bam.display()
        );
    }
    // Constant qualities are rebuilt from the alignment (sample and controls) before calling.
    let constant = |d: &ReadDetection| matches!(d.qualities, BaseQualities::Constant { .. });
    let mut requalified = Vec::new();
    let mut requalify = |path: &std::path::Path| -> Result<PathBuf> {
        if !args.quiet {
            eprintln!("  Rebuilding the constant base qualities of {} from the alignment", path.display());
        }
        let rebuilt = minorcall::requal::requalify(&reference, path, args.threads)?;
        let new = rebuilt.path.clone();
        requalified.push(rebuilt);
        Ok(new)
    };
    let call_bam = if constant(&detection) { requalify(&bam)? } else { bam.clone() };
    let mut controls = Vec::new();
    for control in &args.control {
        let d = detect(&PlatformArg::Auto, control)?;
        if d.qualities == BaseQualities::Missing {
            bail!(
                "control BAM {} carries no base qualities (`*` in SAM): minorcall needs them; align the reads from FASTQ",
                control.display()
            );
        }
        controls.push(if constant(&d) { requalify(control)? } else { control.clone() });
    }
    // Only a courtesy warning: a BAM it cannot sample is not an error here.
    let primer_signs = if args.primers.is_none() {
        minorcall::preflight::primer_signs(&bam).ok().flatten()
    } else {
        None
    };
    let chunk_size = args.chunk_size.unwrap_or_else(|| match reads {
        ReadKind::Long => {
            let med = detection.median_aligned_length.max(0) as usize;
            med.clamp(2_000, 4_000)
        }
        ReadKind::Short => 2_000,
    });
    let cfg = CallerConfig {
        reads,
        controls,
        min_mapq: args.min_mapq,
        min_baseq: args.min_baseq.unwrap_or(detection.tuning().min_baseq),
        min_depth: args.min_depth,
        min_alt_count: args.min_alt_count,
        alpha: args.alpha,
        strand_alpha: args.strand_alpha,
        max_depth: args.max_depth,
        snv_train_depth: args.snv_train_depth,
        exclude_duplicates: !args.include_duplicates,
        threads: args.threads,
        chunk_size,
        call_indels: !args.no_indels,
        max_indel_len: args.max_indel_len,
        // Short-read linkage needs independent molecules; amplicon reads are PCR copies of a few
        // templates, so errors on one template travel together and look like a haplotype.
        linkage_rescue: !args.disable_linkage_rescue
            && (reads != ReadKind::Short || args.primers.is_none()),
        emit_filtered: args.keep_filtered,
        output_format,
        min_af,
        min_af_indel,
        genotype_min_af: args.genotype_min_af,
        artifact: minorcall::artifact::ArtifactConfig {
            strand_test: match args.strand_test {
                StrandTestArg::Fisher => StrandTest::Fisher,
                StrandTestArg::Sor => StrandTest::Sor,
                StrandTestArg::Both => StrandTest::Both,
            },
            sor_max: args.sor_max,
        },
        tuning: detection.tuning(),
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
    let sample = args.sample.clone().unwrap_or_else(|| sample_name(&bam));
    let summary = match call_to_vcf_with_progress(
        &reference,
        &call_bam,
        &output,
        args.targets.as_deref(),
        args.primers.as_deref(),
        &sample,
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

    if let Some(path) = &audit_path {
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
            "sample": sample,
            "platform": {
                "platform": format!("{:?}", detection.platform).to_lowercase(),
                "reads": format!("{:?}", detection.reads).to_lowercase(),
                "evidence": detection.evidence,
                "platform_given": detection.platform_given,
                "chemistry": detection.chemistry.name(),
                "notices": detection.notices(),
                "indels_per_kb": detection.indels_per_kb,
                "median_aligned_length": detection.median_aligned_length,
                "sampled_reads": detection.sampled_reads,
                "provenance": detection.provenance,
                "base_qualities": detection.qualities,
            },
            "settings": {
                "reads": format!("{:?}", cfg.reads).to_lowercase(), "min_mapq": cfg.min_mapq, "min_baseq": cfg.min_baseq,
                "min_depth": cfg.min_depth, "min_alt_count": cfg.min_alt_count,
                "alpha": cfg.alpha, "strand_alpha": cfg.strand_alpha,
                "max_depth": cfg.max_depth, "snv_train_depth": cfg.snv_train_depth, "threads": cfg.threads,
                "chunk_size": cfg.chunk_size, "call_indels": cfg.call_indels,
                "max_indel_len": cfg.max_indel_len,
                "linkage_rescue": cfg.linkage_rescue,
                "emit_filtered": cfg.emit_filtered,
                "min_af": cfg.min_af, "min_af_indel": cfg.min_af_indel,
                "genotype_min_af": cfg.genotype_min_af,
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
        let file =
            File::create(path).with_context(|| format!("writing audit {}", path.display()))?;
        serde_json::to_writer_pretty(file, &audit)?;
    }
    // The full report goes beside the output; the terminal shows the headlines.
    let render = |detail: bool, style: &Style| {
        report::render(
            &Report {
                summary: &summary,
                long_reads: cfg.reads == ReadKind::Long,
                platform: detection.describe(),
                provenance: if cfg.reads == ReadKind::Long {
                    detection.provenance.describe_lines()
                } else {
                    Vec::new()
                },
                platform_notices: detection.notices(),
                hifi: detection.platform == Platform::HiFi,
                hifi_legacy_indels: detection.hifi_legacy_indels(),
                small_indels_held: cfg.reads == ReadKind::Long
                    && cfg.call_indels
                    && cfg.controls.is_empty(),
                small_indel_floors: (cfg.tuning.small_indel_free_af, cfg.tuning.small_indel_free_af_non_hp),
                primers_in_reads: primer_signs
                    .filter(|s| s.primers_in_reads())
                    .map(|s| s.piled),
                call_indels: cfg.call_indels,
                emit_filtered: cfg.emit_filtered,
                max_indel_len: cfg.max_indel_len,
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

#[cfg(unix)]
fn existing_file_id(p: &Path) -> Option<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    std::fs::metadata(p).ok().map(|m| (m.dev(), m.ino()))
}

#[cfg(not(unix))]
fn existing_file_id(_p: &Path) -> Option<(u64, u64)> {
    None
}

fn same_existing_file(a: &Path, b: &Path) -> bool {
    if let (Some(id_a), Some(id_b)) = (existing_file_id(a), existing_file_id(b)) {
        if id_a == id_b {
            return true;
        }
    }
    matches!(
        (std::fs::canonicalize(a), std::fs::canonicalize(b)),
        (Ok(ca), Ok(cb)) if ca == cb
    )
}

fn dir_is_case_insensitive(dir: &Path) -> bool {
    let mut probe = dir;
    loop {
        let Some(name) = probe.file_name().and_then(|s| s.to_str()) else {
            return false;
        };
        if let Some((idx, ch)) = name.char_indices().find(|(_, c)| c.is_ascii_alphabetic()) {
            let mut toggled = name.to_owned();
            let repl = if ch.is_ascii_lowercase() {
                ch.to_ascii_uppercase()
            } else {
                ch.to_ascii_lowercase()
            };
            toggled.replace_range(idx..idx + 1, &repl.to_string());
            let Some(parent) = probe.parent() else {
                return false;
            };
            let sibling = parent.join(toggled);
            return existing_file_id(probe).is_some()
                && existing_file_id(&sibling) == existing_file_id(probe);
        }
        let Some(parent) = probe.parent() else {
            return false;
        };
        probe = parent;
    }
}

fn deepest_existing_dir(p: &Path) -> Option<&Path> {
    let mut cur = p.parent();
    while let Some(d) = cur {
        if d.is_dir() {
            return Some(d);
        }
        cur = d.parent();
    }
    None
}

fn resolve_path(p: &Path) -> Result<PathBuf> {
    resolve_path_inner(p, 0)
}

fn resolve_path_inner(p: &Path, depth: usize) -> Result<PathBuf> {
    if depth > 40 {
        anyhow::bail!("too many levels of symbolic links resolving {}", p.display());
    }
    let abs = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()?.join(p)
    };
    if let Ok(canon) = std::fs::canonicalize(&abs) {
        return Ok(canon);
    }
    let mut cur = PathBuf::new();
    for c in abs.components() {
        match c {
            std::path::Component::CurDir => {}
            std::path::Component::ParentDir => {
                if let Ok(canon) = std::fs::canonicalize(&cur) {
                    cur = canon;
                } else if std::fs::symlink_metadata(&cur)
                    .is_ok_and(|m| m.file_type().is_symlink())
                {
                    let target = std::fs::read_link(&cur)?;
                    let next = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().map_or_else(PathBuf::new, Path::to_path_buf).join(target)
                    };
                    cur = resolve_path_inner(&next, depth + 1)?;
                }
                if matches!(cur.components().next_back(), Some(std::path::Component::Normal(_))) {
                    cur.pop();
                }
            }
            other => {
                cur.push(other);
                if let Ok(canon) = std::fs::canonicalize(&cur) {
                    cur = canon;
                } else if std::fs::symlink_metadata(&cur)
                    .is_ok_and(|m| m.file_type().is_symlink())
                {
                    let target = std::fs::read_link(&cur)?;
                    let next = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().map_or_else(PathBuf::new, Path::to_path_buf).join(target)
                    };
                    cur = resolve_path_inner(&next, depth + 1)?;
                }
            }
        }
    }
    Ok(cur)
}

struct TempProbeFile(PathBuf);

impl Drop for TempProbeFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn non_existing_paths_alias_in_fs(a: &Path, b: &Path) -> bool {
    if !a.parent().is_some_and(Path::is_dir) || !b.parent().is_some_and(Path::is_dir) {
        return false;
    }
    if std::fs::symlink_metadata(a).is_ok() || std::fs::symlink_metadata(b).is_ok() {
        return false;
    }
    let Ok(_guard) = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(a)
        .map(|_| TempProbeFile(a.to_path_buf()))
    else {
        return false;
    };
    #[cfg(unix)]
    {
        existing_file_id(a).is_some_and(|id_a| existing_file_id(b) == Some(id_a))
    }
    #[cfg(not(unix))]
    {
        match std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(b)
        {
            Ok(_) => {
                let _guard_b = TempProbeFile(b.to_path_buf());
                false
            }
            Err(ref e) if e.kind() == std::io::ErrorKind::AlreadyExists => true,
            Err(_) => false,
        }
    }
}

fn paths_collide(
    raw_a: &Path,
    res_a: &Path,
    raw_b: &Path,
    res_b: &Path,
    probe_non_existing: bool,
) -> bool {
    if res_a == res_b {
        return true;
    }
    if let (Some(id_a), Some(id_b)) = (existing_file_id(raw_a), existing_file_id(raw_b)) {
        if id_a == id_b {
            return true;
        }
    }
    if let (Some(id_a), Some(id_b)) = (existing_file_id(res_a), existing_file_id(res_b)) {
        if id_a == id_b {
            return true;
        }
    }
    if res_a.to_string_lossy().to_lowercase() == res_b.to_string_lossy().to_lowercase() {
        if let Some(dir) = deepest_existing_dir(res_a).or_else(|| deepest_existing_dir(res_b)) {
            if dir_is_case_insensitive(dir) {
                return true;
            }
        }
    }
    probe_non_existing && non_existing_paths_alias_in_fs(res_a, res_b)
}

fn bam_index_candidates(bam: &Path) -> Vec<PathBuf> {
    let mut candidates = Vec::with_capacity(4);
    for ext in ["bai", "csi"] {
        let mut appended = bam.as_os_str().to_os_string();
        appended.push(".");
        appended.push(ext);
        candidates.push(PathBuf::from(appended));
        candidates.push(bam.with_extension(ext));
    }
    candidates
        .into_iter()
        .filter(|p| std::fs::symlink_metadata(p).is_ok())
        .collect()
}

fn push_bam_inputs(inputs: &mut Vec<(String, PathBuf)>, label: &str, bam: &Path) {
    inputs.push((label.to_owned(), bam.to_path_buf()));
    for idx in bam_index_candidates(bam) {
        inputs.push((format!("{label} index"), idx));
    }
}

fn check_io_paths(cmd: &str, inputs: &[(&str, &Path)], outputs: &[(&str, &Path)]) -> Result<()> {
    let mut resolved_outputs: Vec<(&str, &Path, PathBuf)> = Vec::with_capacity(outputs.len());
    for &(label, raw) in outputs {
        // Callers omit actual stdout streams. Some sidecar writers open "-" as a literal file.
        resolved_outputs.push((label, raw, resolve_path(raw)?));
    }
    for (i, (label_a, raw_a, res_a)) in resolved_outputs.iter().enumerate() {
        for (label_b, raw_b, res_b) in &resolved_outputs[i + 1..] {
            if paths_collide(raw_a, res_a, raw_b, res_b, true) {
                anyhow::bail!(
                    "{cmd} output path collision: {label_a} and {label_b} resolve to the same target ({})",
                    res_a.display()
                );
            }
        }
    }
    for &(in_label, in_path) in inputs {
        let resolved_in = resolve_path(in_path)?;
        for (out_label, raw_out, res_out) in &resolved_outputs {
            if paths_collide(raw_out, res_out, in_path, &resolved_in, false) {
                anyhow::bail!(
                    "{cmd} output path collision: {out_label} would overwrite input {in_label} at {}",
                    res_out.display()
                );
            }
        }
    }
    Ok(())
}

fn check_reconstruct_output_paths(
    inputs: &[(&str, &Path)],
    output: &Path,
    fasta: Option<&Path>,
    also_split: Option<(&Path, Option<&Path>)>,
    read_assignments: Option<&Path>,
) -> Result<()> {
    let mut outputs: Vec<(&str, &Path)> = vec![("--output", output)];
    if let Some(p) = fasta {
        outputs.push(("derived FASTA", p));
    }
    if let Some((split_tsv, split_fasta)) = also_split {
        outputs.push(("derived split TSV", split_tsv));
        if let Some(p) = split_fasta {
            outputs.push(("derived split FASTA", p));
        }
    }
    if let Some(p) = read_assignments {
        outputs.push(("--read-assignments", p));
    }
    check_io_paths("reconstruct", inputs, &outputs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconstruct_rejects_colliding_output_and_input_paths() {
        let out = PathBuf::from("collision.fasta");
        let mut derived = out.with_extension("").into_os_string();
        derived.push(".fasta");
        let fasta = PathBuf::from(derived);
        let err = check_reconstruct_output_paths(&[], &out, Some(&fasta), None, None).unwrap_err();
        assert!(
            err.to_string().contains("collision"),
            "unexpected error: {err}"
        );

        let dir = std::env::temp_dir().join(format!("minorcall_paths_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_fa = dir.join("sample.fasta");
        std::fs::write(&ref_fa, ">c\nACGT\n").unwrap();
        let err_ref = check_reconstruct_output_paths(
            &[("--reference", &ref_fa)],
            &dir.join("sample.tsv"),
            Some(&ref_fa),
            None,
            None,
        )
        .unwrap_err();
        assert!(
            err_ref.to_string().contains("overwrite input --reference"),
            "unexpected error: {err_ref}"
        );

        let cwd = std::env::current_dir().unwrap();
        let rel_out = PathBuf::from("rel_assign_check.tsv");
        let abs_assign = cwd.join("rel_assign_check.tsv");
        let err_rel = check_reconstruct_output_paths(
            &[],
            &rel_out,
            Some(&dir.join("rel_assign_check.fasta")),
            None,
            Some(&abs_assign),
        )
        .unwrap_err();
        assert!(
            err_rel.to_string().contains("collision"),
            "unexpected error: {err_rel}"
        );

        // Hard link to --reference must be rejected when derived FASTA points to the hard link.
        let hard_fa = dir.join("hard_out.fasta");
        std::fs::hard_link(&ref_fa, &hard_fa).unwrap();
        let err_hard = check_reconstruct_output_paths(
            &[("--reference", &ref_fa)],
            &dir.join("hard_out.tsv"),
            Some(&hard_fa),
            None,
            None,
        )
        .unwrap_err();
        assert!(
            err_hard.to_string().contains("overwrite input --reference"),
            "unexpected error: {err_hard}"
        );

        // Symlink + .. traversal back to --reference must be rejected even when target does not yet exist or resolves through link.
        #[cfg(unix)]
        {
            let sub = dir.join("sub");
            std::fs::create_dir_all(&sub).unwrap();
            let link_dir = dir.join("linkdir");
            std::os::unix::fs::symlink(&sub, &link_dir).unwrap();
            let traversed_out = link_dir.join("..").join("sample.fasta");
            let err_sym = check_reconstruct_output_paths(
                &[("--reference", &ref_fa)],
                &dir.join("unused.tsv"),
                Some(&traversed_out),
                None,
                None,
            )
            .unwrap_err();
            assert!(
                err_sym.to_string().contains("overwrite input --reference"),
                "unexpected error: {err_sym}"
            );
        }

        // Case-insensitive collision (e.g. macOS APFS/HFS+): fresh.tsv vs FRESH.tsv.
        if dir_is_case_insensitive(&dir) {
            let err_case = check_reconstruct_output_paths(
                &[],
                &dir.join("fresh.tsv"),
                Some(&dir.join("fresh.fasta")),
                None,
                Some(&dir.join("FRESH.tsv")),
            )
            .unwrap_err();
            assert!(
                err_case.to_string().contains("collision"),
                "unexpected error: {err_case}"
            );
        }

        // Dangling symlink pointing to non-yet-created -o target must be rejected.
        #[cfg(unix)]
        {
            let haps = dir.join("haps.tsv");
            let latest = dir.join("latest.tsv");
            std::os::unix::fs::symlink(&haps, &latest).unwrap();
            let err_dangling = check_reconstruct_output_paths(
                &[],
                &haps,
                Some(&dir.join("haps.fasta")),
                None,
                Some(&latest),
            )
            .unwrap_err();
            assert!(
                err_dangling.to_string().contains("collision"),
                "unexpected error: {err_dangling}"
            );
        }

        // Unicode NFC vs NFD (composed vs decomposed café.tsv) must be rejected on normalization-insensitive FS.
        let nfc = dir.join("caf\u{00e9}.tsv");
        let nfd = dir.join("cafe\u{0301}.tsv");
        if non_existing_paths_alias_in_fs(&nfc, &nfd) {
            let err_unicode = check_reconstruct_output_paths(
                &[],
                &nfc,
                Some(&dir.join("cafe.fasta")),
                None,
                Some(&nfd),
            )
            .unwrap_err();
            assert!(
                err_unicode.to_string().contains("collision"),
                "unexpected error: {err_unicode}"
            );
            assert!(!nfc.exists() && !nfd.exists(), "probe must leave no temporary files");
        }

        assert!(check_reconstruct_output_paths(
            &[("--reference", &ref_fa)],
            &dir.join("haplotypes.tsv"),
            Some(&dir.join("haplotypes.fasta")),
            Some((
                &dir.join("haplotypes.split.tsv"),
                Some(&dir.join("haplotypes.split.fasta")),
            )),
            Some(&dir.join("assign.tsv")),
        )
        .is_ok());

        // Missing inputs (such as --primers missing.bed or --bam missing.bam) must never be created.
        let missing_bed = dir.join("missing-panel.bed");
        let missing_bam = dir.join("missing.bam");
        assert!(check_io_paths(
            "reconstruct",
            &[("--primers", &missing_bed), ("--bam", &missing_bam)],
            &[("--output", &dir.join("ok.tsv"))],
        )
        .is_ok());
        assert!(
            !missing_bed.exists() && !missing_bam.exists(),
            "missing inputs must not be created"
        );

        // BAM index files must be protected as inputs across commands that read BAMs.
        let bam_file = dir.join("reads.bam");
        let bai_file = dir.join("reads.bam.bai");
        std::fs::write(&bam_file, b"BAM").unwrap();
        std::fs::write(&bai_file, b"BAI").unwrap();
        let mut bam_inputs = Vec::new();
        push_bam_inputs(&mut bam_inputs, "--bam", &bam_file);
        let bam_in_refs: Vec<(&str, &Path)> =
            bam_inputs.iter().map(|(l, p)| (l.as_str(), p.as_path())).collect();
        let err_bai = check_io_paths(
            "reconstruct",
            &bam_in_refs,
            &[("--output", &dir.join("haps.tsv")), ("--read-assignments", &bai_file)],
        )
        .unwrap_err();
        assert!(
            err_bai.to_string().contains("overwrite input --bam index"),
            "unexpected error: {err_bai}"
        );

        // Cross-subcommand collision checks: call audit vs ref / .log, consensus chain vs fasta, etc.
        let vcf_in = dir.join("in.vcf");
        std::fs::write(&vcf_in, "##fileformat=VCFv4.5\n").unwrap();
        assert!(check_io_paths(
            "call",
            &[("--reference", &ref_fa)],
            &[("--output", &dir.join("out.vcf")), ("--audit", &ref_fa)],
        )
        .is_err());
        assert!(check_io_paths(
            "call",
            &[("--reference", &ref_fa)],
            &[
                ("--output", &dir.join("out.vcf")),
                ("--audit", &dir.join("out.vcf.log")),
                ("automatic .log", &dir.join("out.vcf.log")),
            ],
        )
        .is_err());
        assert!(check_io_paths(
            "consensus",
            &[("--reference", &ref_fa), ("--vcf", &vcf_in)],
            &[
                ("--output", &dir.join("cons.fa")),
                ("--chain", &dir.join("cons.fa")),
            ],
        )
        .is_err());
        assert!(check_io_paths(
            "annotate",
            &[("--reference", &ref_fa), ("input VCF", &vcf_in)],
            &[("--output", &ref_fa)],
        )
        .is_err());
        assert!(check_io_paths(
            "haplotype",
            &[("--reference", &ref_fa), ("--vcf", &vcf_in)],
            &[("--output", &vcf_in)],
        )
        .is_err());
        assert!(check_io_paths(
            "replicates",
            &[("input VCF", &vcf_in)],
            &[("--output", &vcf_in)],
        )
        .is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hard_link_is_recognized_as_same_existing_file() {
        let dir = std::env::temp_dir().join(format!("minorcall_hard_ctrl_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let bam = dir.join("sample.bam");
        let link = dir.join("ctrl_hard.bam");
        std::fs::write(&bam, b"BAM").unwrap();
        std::fs::hard_link(&bam, &link).unwrap();
        assert!(same_existing_file(&bam, &link));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn annotate_rejects_negative_cluster_window() {
        let parsed = Cli::try_parse_from([
            "minorcall",
            "annotate",
            "-r",
            "ref.fa",
            "-g",
            "genes.gff",
            "-v",
            "calls.vcf",
            "-o",
            "ann.vcf",
            "--cluster-window=-1",
        ]);
        assert!(parsed.is_err());

        use clap::CommandFactory;
        let cmd = Cli::command();
        let ann = cmd.find_subcommand("annotate").unwrap();
        for flag in ["cluster-window", "cluster-min"] {
            let arg = ann.get_arguments().find(|a| a.get_long() == Some(flag)).unwrap();
            assert!(!arg.is_hide_set(), "--{flag} should not be hidden");
        }
    }
}
