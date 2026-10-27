use anyhow::Result;
use clap::{Parser, ValueEnum};
use minorcall::{call_to_vcf, AlignmentMode, CallerConfig};
use std::fs::File;
use std::path::PathBuf;

#[derive(Clone, ValueEnum)]
enum BaqArg {
    Htslib,
    LofreqLb,
}

#[derive(Parser)]
#[command(
    name = "minorcall",
    version,
    about = "Single-sample, quality-aware SNV calling from an indexed BAM"
)]
struct Cli {
    #[arg(long)]
    reference: PathBuf,
    #[arg(long)]
    bam: PathBuf,
    #[arg(long)]
    output: PathBuf,
    /// Audit JSON path; defaults to OUTPUT.audit.json.
    #[arg(long)]
    audit: Option<PathBuf>,
    #[arg(long)]
    targets: Option<PathBuf>,
    #[arg(long)]
    primers: Option<PathBuf>,
    #[arg(long, default_value = "SAMPLE")]
    sample: String,
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    #[arg(long, default_value_t = 10)]
    min_baseq: u8,
    #[arg(long, default_value_t = 10)]
    min_depth: usize,
    #[arg(long, default_value_t = 2)]
    min_alt_count: usize,
    #[arg(long, default_value_t = 0.05)]
    alpha: f64,
    #[arg(long, default_value_t = 0.001)]
    strand_alpha: f64,
    #[arg(long, default_value_t = 1_000_000)]
    max_depth: usize,
    /// Independent indexed-BAM workers. Output remains reference ordered.
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Reference positions per worker task.
    #[arg(long, default_value_t = 2_000)]
    chunk_size: usize,
    #[arg(long, value_enum, default_value = "htslib")]
    alignment_mode: BaqArg,
    #[arg(long)]
    include_duplicates: bool,
    #[arg(long)]
    call_indels: bool,
    #[arg(long, default_value_t = 50)]
    max_indel_len: usize,
    #[arg(long, default_value_t = 1_000)]
    max_indel_shift: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let cfg = CallerConfig {
        min_mapq: cli.min_mapq,
        min_baseq: cli.min_baseq,
        min_depth: cli.min_depth,
        min_alt_count: cli.min_alt_count,
        alpha: cli.alpha,
        strand_alpha: cli.strand_alpha,
        max_depth: cli.max_depth,
        alignment_mode: match cli.alignment_mode {
            BaqArg::Htslib => AlignmentMode::HtslibBaq,
            BaqArg::LofreqLb => AlignmentMode::LofreqLb,
        },
        exclude_duplicates: !cli.include_duplicates,
        threads: cli.threads,
        chunk_size: cli.chunk_size,
        call_indels: cli.call_indels,
        max_indel_len: cli.max_indel_len,
        max_indel_shift: cli.max_indel_shift,
    };
    let summary = call_to_vcf(
        &cli.reference,
        &cli.bam,
        &cli.output,
        cli.targets.as_deref(),
        cli.primers.as_deref(),
        &cli.sample,
        &cfg,
    )?;
    let audit_path = cli
        .audit
        .unwrap_or_else(|| PathBuf::from(format!("{}.audit.json", cli.output.display())));
    if audit_path == cli.output {
        anyhow::bail!("--audit must differ from --output");
    }
    let audit = serde_json::json!({
        "tool": "minorcall",
        "version": env!("CARGO_PKG_VERSION"),
        "reference": cli.reference,
        "bam": cli.bam,
        "output": cli.output,
        "targets": cli.targets,
        "primers": cli.primers,
        "sample": cli.sample,
        "settings": {
            "min_mapq": cfg.min_mapq,
            "min_baseq": cfg.min_baseq,
            "min_depth": cfg.min_depth,
            "min_alt_count": cfg.min_alt_count,
            "alpha": cfg.alpha,
            "strand_alpha": cfg.strand_alpha,
            "max_depth": cfg.max_depth,
            "threads": cfg.threads,
            "chunk_size": cfg.chunk_size,
            "call_indels": cfg.call_indels,
            "max_indel_len": cfg.max_indel_len,
            "max_indel_shift": cfg.max_indel_shift,
            "alignment_mode": match cfg.alignment_mode {
                AlignmentMode::HtslibBaq => "htslib_extended_BAQ",
                AlignmentMode::LofreqLb => "lofreq_lb"
            },
            "exclude_duplicates": cfg.exclude_duplicates,
            "bonferroni_tests": summary.callable_reference_bases * 3,
            "indel_bonferroni_tests": if cfg.call_indels { Some(summary.callable_reference_bases * 2) } else { None },
            "p_value_floor": 1e-30,
        },
        "summary": summary,
    });
    serde_json::to_writer_pretty(File::create(&audit_path)?, &audit)?;
    eprintln!(
        "minorcall: {} sites, SNVs {} candidates/{} PASS, indels {} candidates/{} PASS; skipped {} unavailable SNV-quality observations -> {}",
        summary.visited_sites, summary.candidate_alleles, summary.pass_alleles,
        summary.indel_candidate_alleles, summary.indel_pass_alleles,
        summary.skipped_quality_observations, cli.output.display()
    );
    if cfg.call_indels
        && (summary.missing_indel_qualities > 0 || summary.missing_indel_alignment_qualities > 0)
    {
        eprintln!(
            "minorcall: indel evidence excluded at {} missing BI/BD and {} missing ai/ad observations; inspect audit JSON and INDEL_QUALITY_INCOMPLETE filters",
            summary.missing_indel_qualities, summary.missing_indel_alignment_qualities
        );
    }
    Ok(())
}
