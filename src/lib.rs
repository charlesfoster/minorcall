//! `minorcall`: a single-sample, quality-aware SNV and short-indel caller.
//!
//! The public entry point [`call_to_vcf_with_progress`] reads a coordinate-sorted indexed BAM
//! and reference FASTA, then writes VCFv4.5. Its statistical null follows the
//! LoFreq 2.1.5 SNV construction: every usable observation contributes its own
//! base-call, mapping, and alignment error terms to an allele-count
//! Poisson-binomial tail. This is a source-informed reimplementation, not a
//! claim of LoFreq parity. Optional short indels use BI/BD sequencing-error
//! qualities and ai/ad alignment-error qualities. Missing values can be
//! generated internally; the conservative event-type test differs from LoFreq.
//! See README for methods, validation, and remaining limits.

pub mod alignment_prep;
pub mod alignment_quality;
pub mod annotate;
pub mod artifact;
pub mod bam_io;
pub mod calibration;
mod chunk;
mod config;
mod error_model;
pub mod haplotype;
mod header;
pub mod indel;
mod indel_caller;
mod indel_candidate;
mod linkage;
pub mod noise_floor;
pub mod preflight;
mod prepare;
pub mod profile;
pub mod reconstruct;
mod read_identity;
mod reference;
pub mod replicates;
pub mod sensitivity;
pub mod report;
mod site_test;
mod snv_caller;
mod snv_model;
pub mod stats;
mod summary;
mod unscored;
pub(crate) mod vcf_io;

pub use config::{CallerConfig, LongIndelPolicy, OutputFormat, ProgressEvent, Stage};
pub use error_model::{ContextSummary, FactorSummary};
pub use snv_model::{SnvCalibrationSummary, SnvErrorModel};
pub use summary::{AbstainedIndelEvent, CallSummary};

use anyhow::{anyhow, bail, Context, Result};
use calibration::IndelDispersion;
use chunk::{process_chunk, Chunk, ChunkContext};
use error_model::ErrorModel;
use header::write_header;
use prepare::prepare_inputs;
use reference::{is_acgt, read_fasta, Intervals, Reference};
use rust_htslib::{bam, bam::Read};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::{mpsc, Arc, Mutex};
use vcf_io::{convert_vcf_to_bcf, TemporaryVcf};

/// Settings that every worker task shares for the whole run.
struct Run<'a> {
    bam_path: &'a Path,
    chunks: &'a [Chunk<'a>],
    targets: Option<&'a Intervals>,
    primers: &'a Intervals,
    cfg: &'a CallerConfig,
    ntests: u64,
    snv_model: &'a ErrorModel,
    indel_dispersion: IndelDispersion,
}

fn validate_config(sample: &str, cfg: &CallerConfig) -> Result<()> {
    if !(cfg.alpha > 0.0 && cfg.alpha <= 1.0 && cfg.strand_alpha > 0.0 && cfg.strand_alpha <= 1.0)
        || cfg.min_depth == 0
        || cfg.min_alt_count == 0
        || cfg.max_depth < 2
        || cfg.max_depth > u32::MAX as usize
        || cfg.threads == 0
        || cfg.threads > 256
        || cfg.chunk_size == 0
        || cfg.max_indel_len == 0
        || cfg.max_indel_len > 1_000
        || cfg.max_indel_shift > 1_000_000
    {
        bail!("invalid alpha, strand-alpha, depth or alternate-count setting");
    }
    if cfg.max_aligned_event == 0 || cfg.max_aligned_event > cfg.max_indel_len {
        bail!(
            "max_aligned_event ({}) must be between 1 and max_indel_len ({})",
            cfg.max_aligned_event,
            cfg.max_indel_len
        );
    }
    if sample.is_empty()
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        bail!("sample name must contain only ASCII letters, digits, underscore, dot, or hyphen");
    }
    Ok(())
}

/// A/C/G/T reference bases inside the targets and outside the primers.
fn count_callable_bases(
    order: &[String],
    reference: &Reference,
    targets: Option<&Intervals>,
    primers: &Intervals,
) -> u64 {
    let mut callable = 0;
    for id in order {
        for (pos, &base) in reference[id].iter().enumerate() {
            let pos = pos as u64;
            if is_acgt(base)
                && targets.is_none_or(|x| x.contains(id, pos))
                && !primers.contains(id, pos)
            {
                callable += 1;
            }
        }
    }
    callable
}

/// The header of the BAM to call from, checked against the reference.
fn checked_bam_header(bam: &bam::IndexedReader, reference: &Reference) -> Result<bam::HeaderView> {
    let header = bam.header().to_owned();
    let header_text = String::from_utf8_lossy(header.as_bytes());
    if !header_text
        .lines()
        .any(|x| x.starts_with("@HD") && x.split('\t').any(|f| f == "SO:coordinate"))
    {
        bail!("BAM header must declare SO:coordinate");
    }
    for tid in 0..header.target_count() {
        let id = std::str::from_utf8(header.tid2name(tid)).context("non-UTF8 BAM contig name")?;
        let Some(seq) = reference.get(id) else {
            return Err(reference::missing_contig(id, reference));
        };
        if header.target_len(tid) != Some(seq.len() as u64) {
            bail!("BAM and FASTA lengths differ for {id}");
        }
    }
    Ok(header)
}

/// The output sink for the configured format, and the temporary VCF that is
/// converted to BCF at the end when BCF was asked for.
fn open_output(
    output_path: &Path,
    cfg: &CallerConfig,
) -> Result<(Box<dyn Write>, Option<TemporaryVcf>)> {
    let stdout = output_path == Path::new("-");
    if !stdout
        && ((cfg.output_format == OutputFormat::Vcf
            && output_path
                .extension()
                .is_some_and(|x| x == "gz" || x == "bcf"))
            || (cfg.output_format == OutputFormat::VcfGz
                && output_path.extension().is_some_and(|x| x == "bcf")))
    {
        bail!("output extension conflicts with requested format");
    }
    Ok(match cfg.output_format {
        OutputFormat::Vcf => {
            let out: Box<dyn Write> = if stdout {
                Box::new(BufWriter::new(std::io::stdout()))
            } else {
                Box::new(BufWriter::new(File::create(output_path).with_context(
                    || format!("creating {}", output_path.display()),
                )?))
            };
            (out, None)
        }
        OutputFormat::VcfGz => {
            let writer = if stdout {
                rust_htslib::bgzf::Writer::from_stdout()
            } else {
                rust_htslib::bgzf::Writer::from_path(output_path)
            }
            .context("opening BGZF VCF output")?;
            (Box::new(writer), None)
        }
        OutputFormat::Bcf => {
            let (temp, file) = TemporaryVcf::create()?;
            (Box::new(BufWriter::new(file)), Some(temp))
        }
    })
}

/// One task per `chunk_size` reference positions of every contig the BAM has.
fn plan_chunks<'a>(
    order: &'a [String],
    reference: &'a Reference,
    header: &bam::HeaderView,
    cfg: &CallerConfig,
) -> Vec<Chunk<'a>> {
    let mut chunks = Vec::new();
    for id in order {
        let Some(tid) = header.tid(id.as_bytes()) else {
            continue;
        };
        let seq = &reference[id];
        for start in (0..seq.len()).step_by(cfg.chunk_size) {
            chunks.push(Chunk {
                id,
                seq,
                tid,
                start: start as u64,
                end: start.saturating_add(cfg.chunk_size).min(seq.len()) as u64,
            });
        }
    }
    chunks
}

/// Process the chunks on `cfg.threads` workers, writing each chunk's records
/// to `out` in chunk order and reporting progress as each is written.
fn run_workers(
    run: &Run,
    out: &mut dyn Write,
    summary: &mut CallSummary,
    progress: Option<&(dyn Fn(ProgressEvent) + Send + Sync)>,
) -> Result<()> {
    let chunks = run.chunks;
    let workers = run.cfg.threads.min(chunks.len());
    let window = workers.saturating_mul(2);
    std::thread::scope(|scope| -> Result<()> {
        let (job_tx, job_rx) = mpsc::channel::<usize>();
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (result_tx, result_rx) =
            mpsc::sync_channel::<(usize, Result<(Vec<u8>, CallSummary)>)>(window.max(1));
        for _ in 0..workers {
            let rx = Arc::clone(&job_rx);
            let tx = result_tx.clone();
            scope.spawn(move || {
                let mut reader = match bam::IndexedReader::from_path(run.bam_path) {
                    Ok(reader) => reader,
                    Err(e) => {
                        let _ = tx.send((0, Err(anyhow!("opening worker BAM: {e}"))));
                        return;
                    }
                };
                loop {
                    let job = rx.lock().expect("job receiver mutex").recv();
                    let Ok(index) = job else {
                        break;
                    };
                    let ctx = ChunkContext {
                        chunk: chunks[index],
                        targets: run.targets,
                        primers: run.primers,
                        cfg: run.cfg,
                        ntests: run.ntests,
                        indel_dispersion: run.indel_dispersion,
                    };
                    let result = process_chunk(&mut reader, &ctx, run.snv_model);
                    let failed = result.is_err();
                    if tx.send((index, result)).is_err() || failed {
                        break;
                    }
                }
            });
        }
        drop(result_tx);
        let result = (|| -> Result<()> {
            let mut enqueued = 0;
            while enqueued < window.min(chunks.len()) {
                job_tx.send(enqueued).context("dispatching BAM chunk")?;
                enqueued += 1;
            }
            let mut pending: BTreeMap<usize, (Vec<u8>, CallSummary)> = BTreeMap::new();
            let mut next = 0;
            while next < chunks.len() {
                let (index, result) = result_rx
                    .recv()
                    .context("BAM worker stopped unexpectedly")?;
                pending.insert(index, result?);
                while let Some((records, chunk_summary)) = pending.remove(&next) {
                    out.write_all(&records)?;
                    summary.absorb(&chunk_summary);
                    next += 1;
                    if let Some(report) = progress {
                        report(ProgressEvent {
                            stage: Stage::Calling,
                            completed_chunks: next,
                            total_chunks: chunks.len(),
                            contig: chunks[next - 1].id,
                            position: chunks[next - 1].end,
                            pass_snvs: summary.pass_alleles,
                            pass_indels: summary.indel_pass_alleles,
                        });
                    }
                    if enqueued < chunks.len() {
                        job_tx.send(enqueued).context("dispatching BAM chunk")?;
                        enqueued += 1;
                    }
                }
            }
            Ok(())
        })();
        drop(job_tx);
        drop(result_rx);
        result
    })
}

/// The run fails if no usable indel quality made it through to the calls.
fn check_indel_evidence(cfg: &CallerConfig, summary: &CallSummary) -> Result<()> {
    if cfg.call_indels
        && summary.indel_usable_observations == 0
        && summary.missing_indel_qualities > 0
    {
        bail!("no usable BI/BD indel qualities found; run indel calibration or use --no-indels");
    }
    if cfg.call_indels
        && summary.indel_event_quality_observations == 0
        && summary.missing_indel_alignment_qualities > 0
    {
        bail!("no usable ai/ad indel alignment qualities found; native generation supports CIGAR events up to 16 bp and requires valid read/reference sequence; omit --call-indels or inspect annotation audit");
    }
    Ok(())
}

/// Call SNVs and optional short indels and write VCFv4.5 or BCF. `targets_path`
/// and `primers_path` are BED3 files with zero-based half-open coordinates;
/// primers mask all listed positions. The BAM must be coordinate sorted and
/// indexed. No genotype is inferred. `progress` is an optional ordered-chunk
/// callback. A path of `-` writes the configured format to stdout; diagnostics
/// belong on stderr.
// Public entry point; a settings struct would change every caller.
#[allow(clippy::too_many_arguments)]
pub fn call_to_vcf_with_progress(
    reference_path: &Path,
    bam_path: &Path,
    output_path: &Path,
    targets_path: Option<&Path>,
    primers_path: Option<&Path>,
    sample: &str,
    cfg: &CallerConfig,
    progress: Option<&(dyn Fn(ProgressEvent) + Send + Sync)>,
) -> Result<CallSummary> {
    validate_config(sample, cfg)?;
    let (order, reference) = read_fasta(reference_path)?;
    let targets = targets_path
        .map(|p| Intervals::read(p, &reference))
        .transpose()?;
    let primers = primers_path
        .map(|p| Intervals::read(p, &reference))
        .transpose()?
        .unwrap_or_default();
    cfg.artifact.validate()?;
    let callable = count_callable_bases(&order, &reference, targets.as_ref(), &primers);
    if callable == 0 {
        bail!("no callable A/C/G/T reference bases after target and primer intervals");
    }
    let mut summary = CallSummary {
        callable_reference_bases: callable,
        ..Default::default()
    };
    let ntests = callable
        .checked_mul(3)
        .ok_or_else(|| anyhow!("too many tests"))?;
    let prepared = prepare_inputs(
        reference_path,
        bam_path,
        &order,
        &reference,
        cfg,
        progress,
        &mut summary,
    )?;
    let bam_path = prepared.bam_path.as_path();
    let bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
    let header = checked_bam_header(&bam, &reference)?;
    let stdout = output_path == Path::new("-");
    let (mut out, temporary_bcf) = open_output(output_path, cfg)?;
    write_header(&mut out, &order, &reference, ntests, sample, cfg)?;
    let chunks = plan_chunks(&order, &reference, &header, cfg);
    if let Some(report) = progress {
        report(ProgressEvent::stage(Stage::CalibratingBaseQualities));
    }
    let (snv_model, calibration, context) =
        error_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg)?;
    summary.snv_calibration = Some(calibration);
    summary.snv_context_model = Some(context);
    let indel_dispersion = summary
        .auto_indel_calibration
        .as_ref()
        .and_then(|c| c.dispersion)
        .unwrap_or_default();
    let run = Run {
        bam_path,
        chunks: &chunks,
        targets: targets.as_ref(),
        primers: &primers,
        cfg,
        ntests,
        snv_model: &snv_model,
        indel_dispersion,
    };
    let processing = run_workers(&run, &mut out, &mut summary, progress);
    if let Err(error) = processing {
        drop(out);
        if !stdout && cfg.output_format != OutputFormat::Bcf {
            let _ = std::fs::remove_file(output_path);
        }
        return Err(error);
    }
    let validation = out
        .flush()
        .map_err(Into::into)
        .and_then(|()| check_indel_evidence(cfg, &summary));
    drop(out);
    if let Err(error) = validation {
        if !stdout && cfg.output_format != OutputFormat::Bcf {
            let _ = std::fs::remove_file(output_path);
        }
        return Err(error);
    }
    if let Some(temp) = temporary_bcf {
        if let Err(error) = convert_vcf_to_bcf(&temp.0, output_path) {
            if !stdout {
                let _ = std::fs::remove_file(output_path);
            }
            return Err(error);
        }
    }
    drop(prepared);
    if let Some(c) = &summary.snv_calibration {
        summary.sensitivity = sensitivity::assess(&sensitivity::Inputs {
            depth_counts: &summary.depth_counts,
            callable_bases: summary.callable_reference_bases,
            mismatches: c.mismatches,
            observations: c.observations,
            tests: ntests,
            alpha: cfg.alpha,
            min_depth: cfg.min_depth,
            min_alt_count: cfg.min_alt_count,
            min_af: cfg.min_af,
        });
    }
    Ok(summary)
}
