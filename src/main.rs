use anyhow::{bail, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use minorcall::alignment_prep::{annotate_bam, AlignmentPrepConfig};
use minorcall::calibration::{calibrate_bam, CalibrationConfig};
use minorcall::{
    call_to_vcf_with_progress, AlignmentMode, CallerConfig, OutputFormat, ProgressEvent,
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
    Call(CallArgs),
    /// Estimate BI/BD indel qualities; does not create ai/ad alignment qualities.
    CalibrateIndels(CalibrateArgs),
    /// Add native lb and ai/ad alignment qualities to a BAM.
    Alnqual(AlnqualArgs),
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
    /// Require BI/BD tags and skip automatic calibration when they are absent.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    require_indelqual: bool,
    /// Require existing lb and ai/ad tags; skip native alignment preparation.
    #[arg(long, global = true, help_heading = "Alignment and indels")]
    require_alnqual: bool,
    /// Emit filtered records in addition to PASS records.
    #[arg(long, global = true, help_heading = "Output and reporting")]
    no_default_filter: bool,
    /// Hide progress and summary messages.
    #[arg(short, long, global = true, help_heading = "Output and reporting")]
    quiet: bool,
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
    #[arg(long, default_value_t = 30, help_heading = "Calibration parameters")]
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
    #[arg(short, long, help_heading = "Output and reporting")]
    quiet: bool,
}

fn main() -> Result<()> {
    let cli = Cli::parse_from(normalize_legacy_args(std::env::args_os()));
    match cli.command {
        Command::CalibrateIndels(args) => run_calibration(args),
        Command::Alnqual(args) => run_alnqual(args),
        Command::Call(args) => run_call(args),
    }
}

fn normalize_legacy_args<I>(args: I) -> Vec<std::ffi::OsString>
where
    I: IntoIterator<Item = std::ffi::OsString>,
{
    let mut args: Vec<_> = args.into_iter().collect();
    if args.len() > 1 {
        let first = args[1].to_string_lossy();
        let is_command = matches!(first.as_ref(), "call" | "calibrate-indels" | "alnqual");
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

fn run_call(args: CallArgs) -> Result<()> {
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
        auto_indelqual: !args.require_indelqual,
        auto_alnqual: !args.require_alnqual,
        emit_filtered: args.no_default_filter,
        output_format,
    };

    let progress_enabled = !args.quiet && std::io::stderr().is_terminal();
    if !args.quiet {
        eprintln!(
            "minorcall: calling {} with {} worker(s){}",
            bam.display(),
            cfg.threads,
            if cfg.call_indels {
                "; checking BI/BD and ai/ad and preparing missing qualities"
            } else {
                ""
            }
        );
    }
    let started = Instant::now();
    let last_draw = Mutex::new(Instant::now() - Duration::from_secs(1));
    let progress = |event: ProgressEvent| {
        if !progress_enabled {
            return;
        }
        let Ok(mut last) = last_draw.lock() else {
            return;
        };
        if event.completed_chunks < event.total_chunks
            && last.elapsed() < Duration::from_millis(100)
        {
            return;
        }
        *last = Instant::now();
        draw_progress(event, started.elapsed());
    };
    let summary = call_to_vcf_with_progress(
        &reference,
        &bam,
        &output,
        args.targets.as_deref(),
        args.primers.as_deref(),
        &args.sample,
        &cfg,
        Some(&progress),
    )?;
    if progress_enabled {
        eprintln!();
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
                "auto_indelqual": cfg.auto_indelqual,
                "auto_alnqual": cfg.auto_alnqual,
                "emit_filtered": cfg.emit_filtered,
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
        serde_json::to_writer_pretty(File::create(path)?, &audit)?;
    }
    if !args.quiet {
        if let Some(calibration) = &summary.auto_indel_calibration {
            eprintln!(
                "minorcall: calibrated BI/BD on {} records ({} BI, {} BD added; {} training loci); temporary BAM removed",
                calibration.records_written,
                calibration.bi_added,
                calibration.bd_added,
                calibration.training_loci
            );
        }
        if let Some(annotation) = &summary.auto_alignment_preparation {
            eprintln!(
                "minorcall: computed missing alignment qualities on {} records (lb {}, ai {}, ad {} added; {} unsupported indel records); temporary BAM removed",
                annotation.records_written,
                annotation.lb_added,
                annotation.ai_added,
                annotation.ad_added,
                annotation.unsupported_indel_records
            );
        }
        eprintln!(
            "minorcall: {} sites, SNVs {} candidates/{} PASS, indels {} candidates/{} PASS; skipped {} unavailable SNV-quality observations; elapsed {:.1}s -> {}",
            summary.visited_sites, summary.candidate_alleles, summary.pass_alleles,
            summary.indel_candidate_alleles, summary.indel_pass_alleles,
            summary.skipped_quality_observations,
            started.elapsed().as_secs_f64(),
            if stdout_output { "stdout".to_string() } else { output.display().to_string() }
        );
        if cfg.call_indels
            && (summary.missing_indel_qualities > 0
                || summary.missing_indel_alignment_qualities > 0)
        {
            eprintln!("minorcall: indel evidence excluded at {} missing BI/BD and {} missing ai/ad observations; {} indel alleles flagged INDEL_QUALITY_INCOMPLETE because it could change their outcome; inspect audit JSON", summary.missing_indel_qualities, summary.missing_indel_alignment_qualities, summary.incomplete_indel_alleles);
        }
    }
    Ok(())
}

fn draw_progress(event: ProgressEvent, elapsed: Duration) {
    let total = event.total_chunks.max(1);
    let completed = event.completed_chunks.min(total);
    let fraction = completed as f64 / total as f64;
    let eta = if completed > 0 {
        Duration::from_secs_f64(
            elapsed.as_secs_f64() * (total - completed) as f64 / completed as f64,
        )
    } else {
        Duration::ZERO
    };
    let width = 24;
    let filled = (fraction * width as f64).round() as usize;
    let bar = format!("{}{}", "=".repeat(filled), " ".repeat(width - filled));
    let mut stderr = std::io::stderr().lock();
    let _ = write!(
        stderr,
        "\rminorcall [{bar}] {:>3.0}% chunks {completed}/{total} elapsed {} ETA {}",
        fraction * 100.0,
        format_duration(elapsed),
        format_duration(eta)
    );
    let _ = stderr.flush();
}

fn format_duration(duration: Duration) -> String {
    let seconds = duration.as_secs();
    if seconds >= 3600 {
        format!("{}h{:02}m", seconds / 3600, (seconds % 3600) / 60)
    } else if seconds >= 60 {
        format!("{}m{:02}s", seconds / 60, seconds % 60)
    } else {
        format!("{}s", seconds)
    }
}
