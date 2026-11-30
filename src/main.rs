use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::artifact::StrandTest;
use minorcall::noise_floor;
use minorcall::preflight::{BaseQualities, Platform, ReadDetection};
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
    /// >= 5% allele fraction (consensus and transmission)
    Surveillance,
    /// >= 1% allele fraction (within-host minor variants)
    WithinHost,
    /// >= 0.25% SNV / 0.5% indel (confirm with replicates or a control)
    ///
    /// Single-sample calls here include recurrent site-specific artefacts that look like real
    /// minor variants for every caller; confirm with replicates or a negative control.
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

/// `--platform`: the kind of reads, which picks the error models.
#[derive(Clone, Copy, ValueEnum)]
enum PlatformArg {
    /// First rule that applies: paired reads are Illumina; read-group PL (ONT, PACBIO, ILLUMINA);
    /// minimap2 preset in @PG (map-ont, lr:hq = ONT; map-hifi, map-pb = HiFi); median aligned
    /// length over 1 kb = long; else long at 2 or more indels per aligned kb, counting only indel
    /// alleles in under half of the reads spanning them, when the 20 most frequent indel positions
    /// hold under half of those
    Auto,
    /// Short accurate reads: Illumina models
    Illumina,
    /// Oxford Nanopore reads, chemistry not given: long-read models
    Ont,
    /// Oxford Nanopore R9.4.1 (or earlier) reads: long-read models, settings for R9
    #[value(name = "ont-r9")]
    OntR9,
    /// Oxford Nanopore R10.4.1 (or later) reads: long-read models, settings for R10
    #[value(name = "ont-r10")]
    OntR10,
    /// PacBio HiFi reads: long-read models
    Hifi,
    /// PacBio continuous long reads (CLR) and other PacBio reads with frequent indel errors
    Clr,
}

#[derive(Clone, Copy, ValueEnum)]
enum StrandTestArg {
    Fisher,
    Sor,
    Both,
}

#[derive(Clone, Copy, ValueEnum)]
enum PhaseModeArg {
    /// Local read-backed blocks (`minorcall haplotype`)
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
    /// Keep alleles that PASS across technical replicates of one sample.
    ///
    /// For technical replicates only (the same sample prepared or sequenced more than once).
    /// Biological replicates differ in their real variants, so requiring concordance would
    /// delete true differences.
    Replicates(ReplicatesArgs),
    /// Phase PASS alleles into local haplotype blocks covered end-to-end by molecules.
    ///
    /// Joins alleles into blocks while enough molecules cover all of them and counts the
    /// haplotypes those molecules show. Blocks are not joined to each other.
    Haplotype(HaplotypeArgs),
    /// Reconstruct extended local haplotypes and frequencies from PASS alleles.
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
    /// Build a consensus FASTA genome from called variants (and optional BAM depth masking).
    ///
    /// Applies VCF variants reaching --min-af (respecting AFALL on SNVs with spanning deletions),
    /// optionally emits frequency-driven IUPAC ambiguity codes (--iupac-min-af), masks low-depth
    /// positions when --bam is given (and any --mask BED intervals), and optionally writes a UCSC
    /// liftover --chain file.
    Consensus(ConsensusArgs),
}

#[derive(Args)]
struct AnnotateArgs {
    /// Input VCF, VCF.GZ or BCF to annotate.
    vcf: PathBuf,
    /// Reference FASTA.
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// GFF3 annotation with CDS features (NCBI or Ensembl style).
    ///
    /// Mature-peptide features name nsp-level changes.
    #[arg(short, long, required = true)]
    gff: PathBuf,
    /// Output VCF/VCF.GZ/BCF path; '-' writes VCF to stdout.
    #[arg(short, long, default_value = "-")]
    output: PathBuf,
    /// Write a `bcftools csq`-compatible GFF3 for comparison.
    ///
    /// A gene/mRNA/CDS GFF3 that `bcftools csq` accepts, for an independent check.
    #[arg(long)]
    write_csq_gff: Option<PathBuf>,
    /// Coordinate-sorted, indexed BAM for molecule-level codon counts (obs_n, obs_residues).
    ///
    /// Adds, for each substitution, the residues the molecules actually show at its codon (columns
    /// obs_n and obs_residues), which gives the joint effect of alleles carried together. Use the
    /// BAM the VCF was called from.
    #[arg(short, long)]
    bam: Option<PathBuf>,
    /// Output TSV of observed codons and residues at touched CDS codons (requires --bam).
    ///
    /// Lists every observed codon and residue at the codons the PASS substitutions touch.
    #[arg(long)]
    codon_table: Option<PathBuf>,
    /// Haplotype TSV from `minorcall haplotype` or `minorcall reconstruct`.
    ///
    /// Writes the combined protein effect of each haplotype to --haplotype-effects, next to what
    /// its alleles do alone (compensating frameshifts and alleles in one codon show up here).
    #[arg(long)]
    haplotypes: Option<PathBuf>,
    /// Output TSV of combined per-haplotype protein effects.
    #[arg(long)]
    haplotype_effects: Option<PathBuf>,
    /// Phase reads inline (requires --bam and --haplotype-effects).
    ///
    /// Runs `minorcall haplotype` (or `minorcall reconstruct` with `--phase-mode reconstruct`) with
    /// platform-appropriate defaults followed by `--haplotypes`. Use the separate command to change
    /// all of its settings or to keep the haplotype table.
    #[arg(long, requires_all = ["bam", "haplotype_effects"], conflicts_with = "haplotypes")]
    phase: bool,
    /// Phasing method used with `--phase`.
    #[arg(long, value_enum, default_value = "haplotype")]
    phase_mode: PhaseModeArg,
    /// Sequencing platform for `--bam` (short vs long reads, window span, split-read and near-indel filtering).
    #[arg(long, value_enum, default_value = "auto")]
    platform: PlatformArg,
    /// BED of primer intervals to mask at read ends when reading `--bam`.
    #[arg(long)]
    primers: Option<PathBuf>,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    /// Include reads marked as duplicates when counting codons.
    #[arg(long)]
    include_duplicates: bool,
    /// Radius (bp) for counting nearby PASS alleles in INFO/MCDENS.
    #[arg(long, default_value_t = 50)]
    cluster_window: i64,
    /// Set INFO/MCCLUSTER when INFO/MCDENS reaches this count (0 = off).
    ///
    /// Off by default: density did not separate real variants from errors on the data tested, so
    /// no threshold is recommended.
    #[arg(long, default_value_t = 0)]
    cluster_min: usize,
    /// Suppress terminal summary output.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct HaplotypeArgs {
    /// Reference FASTA.
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM.
    #[arg(short, long, required = true)]
    bam: PathBuf,
    /// Input VCF, VCF.GZ or BCF (PASS alleles are used).
    ///
    /// From `minorcall call`; the BAM must be the one it was called from.
    #[arg(long, required = true)]
    vcf: PathBuf,
    /// Output TSV table.
    #[arg(short, long, required = true)]
    output: PathBuf,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long)]
    include_duplicates: bool,
    /// Maximum block span in bp [default: 500 short reads; 4x median length (2000-5000) long reads].
    ///
    /// The widest stretch of reference one block may cover; at most what a fragment spans. For
    /// long reads the default is four times the median aligned read length, clamped to 2000-5000.
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform. Long reads (ont, hifi) skip bases beside the join of a split read and
    /// substitutions within two bases of an indel of the same read, and widen the default
    /// --max-span.
    #[arg(long, value_enum, default_value = "auto")]
    platform: PlatformArg,
    /// BED of primer intervals to mask at read ends.
    ///
    /// As for `call --primers`: the bases of a read that starts or ends in an interval are the
    /// primer, not the template, and are not used.
    #[arg(long)]
    primers: Option<PathBuf>,
    /// Minimum molecules informative at every allele of a block.
    #[arg(long, default_value_t = 10)]
    min_molecules: usize,
    /// Minimum molecules supporting a reported haplotype.
    #[arg(long, default_value_t = 5)]
    min_haplotype_molecules: usize,
    /// Minimum fraction of informative molecules for a reported haplotype.
    #[arg(long, default_value_t = 0.01)]
    min_haplotype_fraction: f64,
    /// Suppress terminal summary output.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Args)]
struct ReconstructArgs {
    /// Reference FASTA.
    #[arg(short, long, required = true)]
    reference: PathBuf,
    /// Coordinate-sorted, indexed BAM.
    #[arg(short, long, required = true)]
    bam: PathBuf,
    /// Input VCF, VCF.GZ or BCF (PASS alleles are used).
    ///
    /// From `minorcall call`; the BAM must be the one it was called from.
    #[arg(long, required = true)]
    vcf: PathBuf,
    /// Output TSV table.
    #[arg(short, long, required = true)]
    output: PathBuf,
    /// Minimum mapping quality.
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    /// Minimum base quality.
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    /// Include reads marked as duplicates.
    #[arg(long)]
    include_duplicates: bool,
    /// Maximum window span in bp [default: 1000 short reads; 4x median length (2000-5000) long reads].
    ///
    /// The widest stretch of reference one window may cover. For long reads the default is four
    /// times the median aligned read length, clamped to 2000-5000.
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform. Long reads (ont, hifi) skip bases beside the join of a split read and
    /// substitutions within two bases of an indel of the same read, and change the defaults of
    /// --max-span, --min-haplotype-fraction and --fasta-mode.
    #[arg(long, value_enum, default_value = "auto")]
    platform: PlatformArg,
    /// BED of primer intervals to mask at read ends.
    ///
    /// As for `call --primers`: the bases of a read that starts or ends in an interval are the
    /// primer, not the template, and are not used.
    #[arg(long)]
    primers: Option<PathBuf>,
    /// Minimum informative molecules per allele and per linked allele pair.
    ///
    /// Molecules that must inform an allele, and a pair of alleles, for them to be linked.
    #[arg(long, default_value_t = 10)]
    min_molecules: usize,
    /// Minimum molecules supporting a reported haplotype.
    #[arg(long, default_value_t = 5)]
    min_haplotype_molecules: usize,
    /// Minimum haplotype fraction [default: 0.01 short reads; 0.0025 long reads].
    ///
    /// Fraction of the molecules a haplotype needs to be reported.
    #[arg(long)]
    min_haplotype_fraction: Option<f64>,
    /// Maximum haplotypes fitted per linked allele group.
    #[arg(long, default_value_t = 12)]
    max_haplotypes: usize,
    /// Per-allele error rate (0 < rate < 1); recurrent errors can resemble rare haplotypes.
    ///
    /// Chance that a molecule shows the wrong base at an allele it informs, from sequencing and
    /// library error together. Reported frequencies are corrected for it. The default allows for
    /// amplicon and RT-PCR error; an error that recurs on one background, or a haplotype rarer than
    /// this rate, cannot be told from an error. For short reads each allele's own rate is also
    /// learned from the molecules, and is never lower than this.
    #[arg(long, default_value_t = 0.01)]
    error_rate: f64,
    /// Include unjoined single-window rare haplotypes below 5% (may include artefacts).
    ///
    /// Rare haplotypes seen in only one window and below 5% are the least reliable output, mostly
    /// library errors and recombinants, so they are off by default.
    #[arg(long)]
    keep_local: bool,
    /// Write per-read haplotype assignments (TSV) to this path.
    #[arg(long)]
    read_assignments: Option<PathBuf>,
    /// Write reconstructed haplotype sequences (FASTA) to this path.
    #[arg(long)]
    fasta: Option<PathBuf>,
    /// How --fasta builds sequences [default: sites short reads; consensus long reads].
    ///
    /// `sites` splices the called alleles into the reference over each block's site span.
    /// `consensus` extends across the reads assigned to each haplotype and writes N where depth or
    /// agreement is low, so it is the default for long reads, whose reads reach beyond the called
    /// sites.
    #[arg(long, value_enum)]
    fasta_mode: Option<FastaModeArg>,
    /// Worker threads (deterministic output order).
    #[arg(short, long, default_value_t = 1)]
    threads: usize,
    /// Suppress terminal summary output.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Copy, Clone, ValueEnum)]
enum FastaModeArg {
    /// Splice called alleles into the reference over the block's site span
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
    /// Keep reference when an indel falls between --iupac-min-af and --indel-min-af
    Skip,
    /// Mask the affected bases with --mask-char when an indel falls between --iupac-min-af and --indel-min-af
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
    /// Optional coordinate-sorted, indexed BAM for low-depth masking and coverage metrics.
    #[arg(short, long, help_heading = "Input and output")]
    bam: Option<PathBuf>,
    /// Optional BED of intervals to mask (0-based half-open).
    #[arg(long, help_heading = "Masking and ambiguity")]
    mask: Option<PathBuf>,
    /// Output consensus FASTA path; '-' writes FASTA to stdout.
    #[arg(short, long, required = true, help_heading = "Input and output")]
    output: PathBuf,
    /// Optional path to write a UCSC chain liftover file mapping reference to consensus ('-' for stdout).
    #[arg(short, long, help_heading = "Input and output")]
    chain: Option<PathBuf>,
    /// Minimum allele fraction to apply a variant [default: 0.5].
    #[arg(long, default_value_t = 0.5, help_heading = "Variant selection")]
    min_af: f64,
    /// Minimum allele fraction for indels [default: same as --min-af].
    #[arg(long, help_heading = "Variant selection")]
    indel_min_af: Option<f64>,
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
    /// Handling of indels between --iupac-min-af and --indel-min-af.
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
    /// Minimum base quality when reading --bam [default: 20 short reads; 10 long reads].
    #[arg(long, help_heading = "Read filters (--bam)")]
    min_baseq: Option<u8>,
    /// Include reads marked as duplicates when reading --bam.
    #[arg(long, help_heading = "Read filters (--bam)")]
    include_duplicates: bool,
    /// Sequencing platform when reading --bam (affects default --min-baseq and junction/indel masking).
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
    /// Two or more VCF, VCF.GZ or BCF files from `minorcall call` (one per technical replicate).
    ///
    /// Call with `--no-default-filter` to keep filtered candidates in the evidence (NSEEN).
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
    no_default_filter: bool,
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
    /// Sample name in the VCF.
    #[arg(
        short,
        long,
        default_value = "SAMPLE",
        help_heading = "Input and output"
    )]
    sample: String,
    /// BED of target intervals to call.
    ///
    /// Other positions are not examined.
    #[arg(long, help_heading = "Targeting")]
    targets: Option<PathBuf>,
    /// BED of primer intervals to mask at read ends and exclude from indel calls.
    ///
    /// A read that starts or ends in a primer is the primer there, and those bases are not used;
    /// reads running through from a neighbouring amplicon are. Indels are not called at primer
    /// positions.
    #[arg(long, help_heading = "Targeting")]
    primers: Option<PathBuf>,
    /// Negative/reference control BAM (repeatable); related samples can remove real shared alleles.
    ///
    /// A control prepared like the sample that cannot contain its variants (a reference stock, a
    /// negative or pre-treatment sample), aligned to the same reference. Alleles that pass in the
    /// sample and that a control also carries at a comparable fraction are filtered IN_CONTROL.
    /// Repeat for several controls. Never use a related sample: variants it shares with the sample
    /// would be removed. On long reads, indels of one or two bases below 40% PASS only where a
    /// control is deep enough to clear them (CTRL=absent), their reads are those of one
    /// haplotype (HLINK), or in a homopolymer run the run lengths all reads show carry them
    /// (RLAF); otherwise they are filtered SMALL_INDEL_NEEDS_CONTROL.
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
    /// Minimum PASS allele fraction, e.g. 0.01 for 1% (overrides --profile).
    ///
    /// Alleles below it are labelled LOW_AF and do not PASS; nothing else about the call changes.
    /// Default 0 (off).
    #[arg(long, help_heading = "Calling goals")]
    min_af: Option<f64>,
    /// Minimum PASS allele fraction for indels (overrides --min-af for indels).
    ///
    /// For when the indel floor should differ from the SNV floor (--profile ultra-low uses 0.5%
    /// for indels and 0.25% for SNVs).
    #[arg(long, help_heading = "Calling goals")]
    min_af_indel: Option<f64>,
    /// Preset allele-fraction floor bundle (explicit flags override).
    ///
    /// Documented bundle of allele-fraction floors for a goal (surveillance 5%, within-host 1%,
    /// ultra-low 0.25% SNV / 0.5% indel); the statistical model is the same.
    #[arg(long, value_enum, help_heading = "Calling goals")]
    profile: Option<ProfileArg>,
    /// Sequencing platform. Long reads (ont, hifi): no BAQ, bases beside the join of a split read
    /// skipped, default --min-baseq 20, and the long-read indel filters. The report states the
    /// platform taken, why, and the measured indel rate.
    #[arg(
        long,
        value_enum,
        default_value = "auto",
        help_heading = "Input and output"
    )]
    platform: PlatformArg,
    /// Call SNVs only (disable indel calling).
    ///
    /// By default short indels are called too.
    #[arg(long, help_heading = "Indels")]
    no_indels: bool,
    /// Longest indel called (bp).
    #[arg(long, default_value_t = 50, help_heading = "Indels")]
    max_indel_len: usize,
    /// Maximum local read depth before deterministic molecule subsampling.
    #[arg(
        long,
        default_value_t = 100_000,
        help_heading = "Performance and output"
    )]
    max_depth: usize,
    /// Worker threads (deterministic output order).
    #[arg(
        short,
        long,
        default_value_t = 1,
        help_heading = "Performance and output"
    )]
    threads: usize,
    /// Emit haploid GT (1 if AF >= F, else 0) for consensus tools.
    ///
    /// 1 where the alternate fraction is at least F (0.5 for a majority consensus), else 0, for
    /// `bcftools consensus`. Not what minorcall is designed to report, which is allele fractions
    /// in a mixed population.
    #[arg(long, value_name = "F", help_heading = "Genotype (advanced)")]
    genotype_min_af: Option<f64>,
    /// Write filtered candidates alongside PASS records.
    ///
    /// Also needed to keep filtered candidates in the evidence of `minorcall replicates`.
    #[arg(long, help_heading = "Performance and output")]
    no_default_filter: bool,
    /// Experimental long-read small-indel calibration; adds runtime and may change calls.
    #[arg(long, conflicts_with = "no_indels", help_heading = "Calling goals")]
    experimental_indel_calibration: bool,
    /// Suppress terminal output on success (errors still print).
    #[arg(short, long, help_heading = "Performance and output")]
    quiet: bool,
    /// Print full report explanations to the terminal (always saved to OUTPUT.log).
    ///
    /// By default the terminal shows the headlines and the full report, with the explanation under
    /// each note, is written to OUTPUT.log.
    #[arg(short, long, help_heading = "Performance and output")]
    verbose: bool,
    /// Disable coloured terminal output (also respects NO_COLOR).
    #[arg(long, help_heading = "Performance and output")]
    no_color: bool,

    // Settings with defaults chosen from the validation work; hidden from --help.
    #[arg(long, default_value_t = 0.001, hide = true)]
    strand_alpha: f64,
    #[arg(long, value_enum, default_value = "both", hide = true)]
    strand_test: StrandTestArg,
    #[arg(long, default_value_t = 3.0, hide = true)]
    sor_max: f64,
    #[arg(long, hide = true)]
    chunk_size: Option<usize>,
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
    if let Some(path) = &args.write_csq_gff {
        minorcall::annotate::write_csq_gff(&args.reference, &args.gff, path)?;
    }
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
    let summary =
        minorcall::annotate::annotate(&args.vcf, &args.reference, &args.gff, &args.output, &opts)?;
    if !args.quiet {
        eprint!("{}", minorcall::annotate::render_summary(&summary));
    }
    Ok(())
}

/// The kind of reads of `bam`, from `--platform` or the alignments.
fn detect(platform: &PlatformArg, bam: &std::path::Path) -> Result<ReadDetection> {
    minorcall::preflight::detect_platform(bam, to_platform(*platform), to_chemistry(*platform))
}

/// The kind of reads of `bam`; the platform line goes to stderr unless `quiet`.
fn long_reads(platform: &PlatformArg, bam: &std::path::Path, quiet: bool) -> Result<ReadDetection> {
    let detection = detect(platform, bam)?;
    if !quiet {
        eprintln!("  Reads: {}", detection.describe());
        if detection.reads == ReadKind::Long {
            for line in detection.provenance.describe_lines() {
                eprintln!("         {line}");
            }
        }
        for notice in detection.notices() {
            eprintln!("  Note: {notice}");
        }
    }
    Ok(detection)
}

fn run_reconstruct(args: ReconstructArgs) -> Result<()> {
    let detection = long_reads(&args.platform, &args.bam, args.quiet)?;
    let long_reads = detection.reads == ReadKind::Long;
    let cfg = minorcall::reconstruct::ReconstructConfig {
        reads: minorcall::haplotype::HaplotypeConfig {
            min_mapq: args.min_mapq,
            min_baseq: detection.qualities.effective_min_baseq(args.min_baseq),
            exclude_duplicates: !args.include_duplicates,
            max_span: match (args.max_span, long_reads) {
                (Some(span), _) => span,
                (None, true) => minorcall::preflight::long_read_window(&args.bam)?,
                (None, false) => 1000,
            },
            min_molecules: args.min_molecules,
            min_haplotype_molecules: args.min_haplotype_molecules,
            min_haplotype_fraction: args
                .min_haplotype_fraction
                .unwrap_or(detection.tuning().min_haplotype_fraction),
            long_reads,
            primers: args.primers,
            tuning: detection.tuning(),
        },
        max_haplotypes: args.max_haplotypes,
        error_rate: args.error_rate,
        keep_local: args.keep_local,
        read_assignments: args.read_assignments,
        fasta: args.fasta,
        fasta_mode: match args.fasta_mode.unwrap_or(if long_reads {
            FastaModeArg::Consensus
        } else {
            FastaModeArg::Sites
        }) {
            FastaModeArg::Sites => minorcall::reconstruct::FastaMode::Sites,
            FastaModeArg::Consensus => minorcall::reconstruct::FastaMode::Consensus,
        },
        threads: args.threads,
    };
    let summary =
        minorcall::reconstruct::run(&args.reference, &args.bam, &args.vcf, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::reconstruct::render_summary(&summary));
    }
    Ok(())
}

fn run_haplotype(args: HaplotypeArgs) -> Result<()> {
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
    let (long_reads, min_baseq) = if let Some(bam_path) = &args.bam {
        let detection = long_reads(&args.platform, bam_path, args.quiet)?;
        if detection.qualities == minorcall::preflight::BaseQualities::Missing {
            bail!(
                "{} carries no base qualities (`*` in SAM): minorcall needs them; align the reads from FASTQ",
                bam_path.display()
            );
        }
        let lr = detection.reads == ReadKind::Long;
        let base_bq = args.min_baseq.unwrap_or(if lr { 10 } else { 20 });
        (lr, detection.qualities.effective_min_baseq(base_bq))
    } else {
        let lr = matches!(args.platform, PlatformArg::Ont | PlatformArg::Hifi);
        (lr, args.min_baseq.unwrap_or(if lr { 10 } else { 20 }))
    };
    let cfg = minorcall::consensus::ConsensusConfig {
        bam: args.bam,
        mask: args.mask,
        primers: args.primers,
        chain: args.chain,
        min_af: args.min_af,
        indel_min_af: args.indel_min_af,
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
        eprint!("{}", minorcall::consensus::render_summary(&summary));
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
            "call" | "replicates" | "haplotype" | "reconstruct" | "annotate" | "consensus"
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
        exclude_duplicates: !args.include_duplicates,
        threads: args.threads,
        chunk_size,
        call_indels: !args.no_indels,
        experimental_indel_calibration: args.experimental_indel_calibration,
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
    let summary = match call_to_vcf_with_progress(
        &reference,
        &call_bam,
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
                "max_depth": cfg.max_depth, "threads": cfg.threads,
                "chunk_size": cfg.chunk_size, "call_indels": cfg.call_indels,
                "experimental_indel_calibration": cfg.experimental_indel_calibration,
                "snv_dispersion_censor_multiplier": cfg.tuning.snv_dispersion_censor_multiplier,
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
