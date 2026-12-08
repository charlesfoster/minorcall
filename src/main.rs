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
    /// Detect from the BAM: read groups, aligner preset, read pairing, read length and indel
    /// rate. The report says what was chosen and why
    Auto,
    /// Illumina and other short, accurate reads
    Illumina,
    /// Oxford Nanopore; chemistry from the basecall model in the read groups, else R9 settings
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

/// Help heading of the options whose defaults come from the validation work.
const ADVANCED: &str = "Advanced (defaults from validation)";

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
    about = "Quality-aware low-frequency variant calling from indexed BAMs"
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
    ///
    /// For technical replicates only (the same sample prepared or sequenced more than once).
    /// Biological replicates differ in their real variants, so requiring concordance would
    /// delete true differences.
    Replicates(ReplicatesArgs),
    /// Phase PASS alleles into local phase blocks covered end-to-end by molecules.
    ///
    /// Joins alleles into a phase block while enough molecules cover all of them and counts the
    /// haplotypes those molecules show. Phase blocks are not joined to each other.
    Haplotype(HaplotypeArgs),
    /// Reconstruct extended local haplotypes and frequencies from PASS alleles.
    ///
    /// Fits a mixture of haplotypes to what molecules show, including molecules that cover only part
    /// of a phase block (a stretch of the genome over which reads link the alleles); reports each
    /// haplotype of each phase block with a bootstrap frequency interval.
    /// Windows of --max-span overlap by half and are joined into longer haplotypes where the major
    /// ones can be told apart; a join stops where two major haplotypes agree over a stretch longer
    /// than a fragment, and the next phase block starts. A rare haplotype too unlike any of the
    /// chain's (a minor strain first found part-way along) is followed across windows as a phase
    /// block of its own. Other columns as in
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
    /// Build a consensus FASTA from called variants.
    ///
    /// Applies the variants at or above --min-af (on SNVs inside a spanning deletion, AFALL), and
    /// optionally writes IUPAC codes where two alleles reach --iupac-min-af, masks sites below
    /// --min-depth in --bam and any --mask intervals, and writes a UCSC --chain liftover file.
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
    /// Sequencing platform of --bam. Long reads change the phasing window and
    /// skip bases beside a split-read join or an indel of the same read.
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
    #[arg(long, default_value_t = 50, hide = true)]
    cluster_window: i64,
    /// Set INFO/MCCLUSTER when INFO/MCDENS reaches this count (0 = off).
    ///
    /// Off by default: density did not separate real variants from errors on the data tested, so
    /// no threshold is recommended.
    #[arg(long, default_value_t = 0, hide = true)]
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
    /// Maximum phase block span in bp [default: 500 short reads; 4x median length (2000-5000) long reads].
    ///
    /// The widest stretch of reference one phase block may cover; at most what a fragment spans. For
    /// long reads the default is four times the median aligned read length, clamped to 2000-5000.
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform. Long reads skip bases beside a split-read join and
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
    /// Minimum molecules informative at every allele of a phase block.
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
    /// Maximum window span in bp [default: 1000 short reads; long reads: see below].
    ///
    /// The widest stretch of reference one window may cover. For long reads the default is four
    /// times the median aligned read length (2000 to 5000), widened to the span that the 500
    /// longest reads reach (the longest twentieth of fewer than 10,000 reads), so whole amplicons
    /// are phased over their whole length when enough reads cover them end to end.
    #[arg(long)]
    max_span: Option<i64>,
    /// Sequencing platform. Long reads skip bases beside a split-read join and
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
    /// At most this many haplotypes in each phase block [default: no limit; the data decide].
    ///
    /// A phase block is a stretch of the genome over which reads link the alleles; reads do not
    /// tell which haplotype of one block continues as which in another, so there is no limit
    /// across blocks. Where one block covers the genome, this is the limit for the sample.
    #[arg(long)]
    max_haplotypes_per_block: Option<usize>,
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
    /// `sites` splices the called alleles into the reference over each phase block's site span.
    /// `consensus` extends across the reads assigned to each haplotype and writes N where depth or
    /// agreement is low, so it is the default for long reads, whose reads reach beyond the called
    /// sites.
    #[arg(long, value_enum)]
    fasta_mode: Option<FastaModeArg>,
    /// What to do with mosaics of more frequent haplotypes (PCR chimeras or recombinants).
    ///
    /// `flag` reports them, marked in the `recombinant` column; `split` returns their molecules to
    /// the haplotypes they copy, each by the length of genome it gives them, and drops them.
    #[arg(long, value_enum, default_value = "flag")]
    chimeras: ChimerasArg,
    /// Worker threads (deterministic output order).
    #[arg(short, long, default_value_t = 1)]
    threads: usize,
    /// Suppress terminal summary output.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Copy, Clone, ValueEnum)]
enum ChimerasArg {
    /// Report mosaics, marked in the recombinant column
    Flag,
    /// Return each mosaic's molecules to the haplotypes it copies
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
    /// Keep reference when an indel falls between --iupac-min-af and --min-af-indel
    Skip,
    /// Mask the affected bases with --mask-char when an indel falls between --iupac-min-af and --min-af-indel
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
    /// Sequencing platform of --bam; sets the default --min-baseq and the
    /// long-read masking beside split-read joins and indels.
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
    /// Call with `--keep-filtered` to keep filtered candidates in the evidence (NSEEN).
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
    /// Sample name in the VCF: letters, digits, `_`, `.`, `-` [default: the BAM's read-group SM, else the BAM file name, with other characters replaced by `_`].
    #[arg(short, long, help_heading = "Input and output")]
    sample: Option<String>,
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
    /// Control BAM that cannot carry the sample's variants (repeatable).
    ///
    /// A reference stock, a negative or a pre-treatment sample, prepared like the sample and
    /// aligned to the same reference. Alleles a control also carries at a comparable fraction are
    /// filtered IN_CONTROL. Never use a related sample: the variants it shares would be removed. On
    /// long reads a control also lets 1-2 base indels below 40% (30% on R10 outside homopolymers)
    /// pass; see SMALL_INDEL_NEEDS_CONTROL in docs/output-fields.md.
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
    ///
    /// Alleles below it are filtered LOW_AF; nothing else about the call changes. Below 0.5%,
    /// single-sample calls include recurrent site-specific artefacts that look like real minor
    /// variants for every caller: confirm them with replicates or a control.
    #[arg(long, help_heading = "Allele-fraction floor")]
    min_af: Option<f64>,
    /// Minimum allele fraction for an indel to PASS [default: --min-af].
    #[arg(long, help_heading = "Allele-fraction floor")]
    min_af_indel: Option<f64>,
    /// Sequencing platform: picks short- or long-read models. The report says which, why, and the
    /// measured indel rate.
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
    /// Maximum local read depth before deterministic molecule subsampling; 0 uses every read
    /// (slower on very deep data).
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
    /// Also write filtered candidates, with their FILTER reasons.
    ///
    /// Needed for `minorcall replicates` to count filtered evidence (NSEEN).
    #[arg(long, help_heading = "Performance and output")]
    keep_filtered: bool,
    /// Suppress terminal output on success (errors still print).
    #[arg(short, long, help_heading = "Performance and output")]
    quiet: bool,
    /// Print the full report, with explanations, to the terminal.
    ///
    /// By default the terminal shows the headlines; the full report is always written to
    /// OUTPUT.log.
    #[arg(short, long, help_heading = "Performance and output")]
    verbose: bool,
    /// Disable coloured terminal output (also respects NO_COLOR).
    #[arg(long, help_heading = "Performance and output")]
    no_color: bool,

    // Settings whose defaults come from the validation work: listed by --help, not by -h.
    /// Significance level of the strand-bias test.
    #[arg(long, default_value_t = 0.001, hide_short_help = true, help_heading = ADVANCED)]
    strand_alpha: f64,
    /// How STRAND_BIAS is decided.
    #[arg(long, value_enum, default_value = "both", hide_short_help = true, help_heading = ADVANCED)]
    strand_test: StrandTestArg,
    /// Strand odds ratio above which the imbalance counts as large.
    #[arg(long, default_value_t = 3.0, hide_short_help = true, help_heading = ADVANCED)]
    sor_max: f64,
    /// Reference positions per work chunk [default: 2000 short reads; median read length,
    /// 2000-4000, long reads].
    #[arg(long, hide_short_help = true, help_heading = ADVANCED)]
    chunk_size: Option<usize>,
    /// Do not rescue indels that fail the error test, or SNVs below 1% that only the error test
    /// stops, when their reads also carry nearby alleles. Short reads with --primers never use
    /// these rescues.
    #[arg(long, hide_short_help = true, help_heading = ADVANCED)]
    disable_linkage_rescue: bool,
    /// Local read depth the SNV error model learns from (never above --max-depth); 0 learns
    /// from every read the calls use (slower on very deep data).
    ///
    /// 10,000 is the smallest of 5,000, 10,000 and 20,000 that gave the same calls as learning
    /// from every read in validation; 5,000 lost true variants.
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
    let window = match (args.max_span, long_reads) {
        (None, true) => {
            let w = minorcall::preflight::reconstruct_window(&args.bam)?;
            if !args.quiet && w.spanning > 0 {
                eprintln!(
                    "  Window: {} bp, the span the {} longest of {} reads reach (--max-span to change)",
                    w.span, w.spanning, w.reads
                );
            } else if !args.quiet {
                eprintln!("  Window: {} bp, four times the median read length, 2000 to 5000 (--max-span to change)", w.span);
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
        fasta: args.fasta,
        fasta_mode: match args.fasta_mode.unwrap_or(if long_reads {
            FastaModeArg::Consensus
        } else {
            FastaModeArg::Sites
        }) {
            FastaModeArg::Sites => minorcall::reconstruct::FastaMode::Sites,
            FastaModeArg::Consensus => minorcall::reconstruct::FastaMode::Consensus,
        },
        chimeras: match args.chimeras {
            ChimerasArg::Flag => minorcall::reconstruct::ChimeraMode::Flag,
            ChimerasArg::Split => minorcall::reconstruct::ChimeraMode::Split,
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
        eprint!("{}", minorcall::consensus::render_summary(&summary));
    }
    Ok(())
}

fn run_replicates(args: ReplicatesArgs) -> Result<()> {
    let cfg = minorcall::replicates::ReplicateConfig {
        min_replicates: args.min_replicates,
        names: args.names,
        emit_unsupported: args.keep_filtered,
    };
    let summary = minorcall::replicates::combine(&args.inputs, &args.output, &cfg)?;
    if !args.quiet {
        eprint!("{}", minorcall::replicates::render_summary(&summary));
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

/// Whether two paths name the same file, which need not exist yet.
fn same_file(a: &std::path::Path, b: &std::path::Path) -> bool {
    let key = |p: &std::path::Path| {
        let dir = p
            .parent()
            .filter(|d| !d.as_os_str().is_empty())
            .unwrap_or(std::path::Path::new("."));
        Some((std::fs::canonicalize(dir).ok()?, p.file_name()?.to_owned()))
    };
    a == b || key(a).is_some_and(|x| Some(x) == key(b))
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
    // Before the run, and by directory and name: `./a.vcf` and `a.vcf` are one file.
    if audit_path.as_deref().is_some_and(|a| !stdout_output && same_file(a, &output)) {
        bail!("--audit must differ from --output");
    }
    // The audit is written after the run: a directory that is not there should stop it now.
    if let Some(dir) = audit_path.as_deref().and_then(Path::parent) {
        if !dir.as_os_str().is_empty() && !dir.is_dir() {
            bail!("--audit directory {} does not exist", dir.display());
        }
    }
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
        linkage_rescue: !args.disable_linkage_rescue && !(reads == ReadKind::Short && args.primers.is_some()),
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
