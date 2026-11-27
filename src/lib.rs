//! `minorcall`: a single-sample, quality-aware SNV and short-indel caller.
//!
//! The public entry point [`call_to_vcf_with_progress`] reads a coordinate-sorted indexed BAM
//! and reference FASTA, then writes VCFv4.5. Its statistical null follows the
//! LoFreq 2.1.5 SNV construction: every usable observation contributes its own
//! base-call, mapping, and alignment error terms to an allele-count
//! Poisson-binomial tail. This is a source-informed reimplementation, not a
//! claim of LoFreq parity. Short indels are called differently from LoFreq:
//! each read is compared with the haplotypes a candidate allele implies, and
//! the molecule count is tested against the sample's own error rate for that
//! class of event. See README for methods, validation, and remaining limits.

pub mod annotate;
pub mod artifact;
mod bam_io;
mod chunk;
mod config;
pub mod consensus;
mod control;
pub mod coverage;
mod depth_cap;
mod error_model;
pub mod haplotype;
mod header;
pub mod indel;
mod indel_caller;
mod indel_candidate;
mod indel_model;
mod linkage;
pub mod noise_floor;
mod pileup;
pub mod preflight;
pub mod profile;
mod read_identity;
pub mod reconstruct;
mod reference;
pub mod replicates;
pub mod requal;
pub mod report;
pub(crate) mod run_length;
pub mod sensitivity;
mod site_test;
mod snv_caller;
mod snv_model;
pub mod stats;
mod summary;
pub(crate) mod vcf_io;

pub use config::{CallerConfig, OutputFormat, ProgressEvent, ReadKind, Stage};
pub use error_model::{ContextSummary, FactorSummary};
pub use indel_model::{IndelModelSummary, FAMILIES_PER_SITE as INDEL_TESTS_PER_SITE};
pub use snv_model::{SnvCalibrationSummary, SnvErrorModel};
pub use summary::{CallSummary, DepthCapSummary};

use anyhow::{anyhow, bail, Context, Result};
use chunk::{process_chunk, Chunk, ChunkContext};
use depth_cap::{DepthCap, DepthProfile, DEPTH_BIN, TRAIN_MAX_DEPTH};
use error_model::ErrorModel;
use header::write_header;
use indel_model::IndelModel;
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
    indel_model: &'a IndelModel,
    depth_cap: &'a DepthCap,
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
    {
        bail!("invalid alpha, strand-alpha, depth or alternate-count setting");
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

/// A/C/G/T reference bases inside the targets.
fn count_callable_bases(
    order: &[String],
    reference: &Reference,
    targets: Option<&Intervals>,
) -> u64 {
    let mut callable = 0;
    for id in order {
        for (pos, &base) in reference[id].iter().enumerate() {
            let pos = pos as u64;
            if is_acgt(base) && targets.is_none_or(|x| x.contains(id, pos)) {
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
/// On multi-threaded ultra-deep short-read BAMs whose total covered span fits in fewer than
/// `cfg.threads` default chunks, covered regions on deep contigs are split into sub-chunks so
/// workers parallelize across threads while keeping `[0, seq.len())` contiguous.
fn plan_chunks<'a>(
    order: &'a [String],
    reference: &'a Reference,
    header: &bam::HeaderView,
    cfg: &CallerConfig,
    profile: &DepthProfile,
) -> Vec<Chunk<'a>> {
    let mut covered_bp = 0usize;
    let mut has_ultra_deep = false;
    let mut contig_spans: Vec<(usize, usize, bool)> = Vec::with_capacity(order.len());
    for id in order {
        let len = reference[id].len();
        let Some(tid) = header.tid(id.as_bytes()) else {
            contig_spans.push((0, 0, false));
            continue;
        };
        if let Some(bins) = profile.covered_bins(tid) {
            let mut first = None;
            let mut last = 0usize;
            let mut nonzero = 0usize;
            let mut peak = 0u32;
            for (bi, &d) in bins.iter().enumerate() {
                if d > 0 {
                    first.get_or_insert(bi);
                    last = bi;
                    nonzero += 1;
                    peak = peak.max(d);
                }
            }
            if let Some(f) = first {
                let s = (f * DEPTH_BIN).min(len);
                let e = ((last + 1) * DEPTH_BIN).min(len);
                covered_bp += nonzero * DEPTH_BIN;
                let deep = peak as usize > TRAIN_MAX_DEPTH;
                has_ultra_deep |= deep;
                contig_spans.push((s, e, deep));
            } else {
                contig_spans.push((0, 0, false));
            }
        } else {
            contig_spans.push((0, 0, false));
        }
    }
    let split_short_amplicon = cfg.reads == ReadKind::Short
        && cfg.threads > 1
        && has_ultra_deep
        && covered_bp.div_ceil(cfg.chunk_size) < cfg.threads;

    let mut chunks = Vec::new();
    for (ci, id) in order.iter().enumerate() {
        let Some(tid) = header.tid(id.as_bytes()) else {
            continue;
        };
        let seq = &reference[id];
        let (cov_start, cov_end, deep) = contig_spans[ci];
        let cov_len = cov_end.saturating_sub(cov_start);
        let n_sub = if split_short_amplicon && deep && cov_len >= 250 {
            cfg.threads.min((cov_len / 250).max(1))
        } else {
            1
        };
        if n_sub <= 1 {
            for start in (0..seq.len()).step_by(cfg.chunk_size) {
                chunks.push(Chunk {
                    id,
                    seq,
                    tid,
                    start: start as u64,
                    end: start.saturating_add(cfg.chunk_size).min(seq.len()) as u64,
                });
            }
            continue;
        }
        let push_range = |chunks: &mut Vec<Chunk<'a>>, lo: usize, hi: usize| {
            for start in (lo..hi).step_by(cfg.chunk_size) {
                chunks.push(Chunk {
                    id,
                    seq,
                    tid,
                    start: start as u64,
                    end: start.saturating_add(cfg.chunk_size).min(hi) as u64,
                });
            }
        };
        if cov_start > 0 {
            push_range(&mut chunks, 0, cov_start);
        }
        let base = cov_len / n_sub;
        let rem = cov_len % n_sub;
        let mut s = cov_start;
        for i in 0..n_sub {
            let e = s + base + usize::from(i < rem);
            chunks.push(Chunk {
                id,
                seq,
                tid,
                start: s as u64,
                end: e as u64,
            });
            s = e;
        }
        if cov_end < seq.len() {
            push_range(&mut chunks, cov_end, seq.len());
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
                let open = || -> Result<_> {
                    let reader = bam::IndexedReader::from_path(run.bam_path)?;
                    let controls = run
                        .cfg
                        .controls
                        .iter()
                        .map(bam::IndexedReader::from_path)
                        .collect::<std::result::Result<Vec<_>, _>>()?;
                    Ok((reader, controls))
                };
                let (mut reader, mut controls) = match open() {
                    Ok(readers) => readers,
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
                        indel_model: run.indel_model,
                        indel_tests: run.ntests / 3 * indel_model::FAMILIES_PER_SITE,
                        depth_cap: run.depth_cap,
                    };
                    let result = process_chunk(&mut reader, &mut controls, &ctx, run.snv_model);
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

/// Call SNVs and optional short indels and write VCFv4.5 or BCF. `targets_path`
/// and `primers_path` are BED3 files with zero-based half-open coordinates;
/// in a primer interval, the bases of reads that start or end there are not
/// used, and no indel is called. The BAM must be coordinate sorted and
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
    let callable = count_callable_bases(&order, &reference, targets.as_ref());
    if callable == 0 {
        bail!("no callable A/C/G/T reference bases inside the target intervals");
    }
    let mut summary = CallSummary {
        callable_reference_bases: callable,
        ..Default::default()
    };
    let bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
    let header = checked_bam_header(&bam, &reference)?;
    for control in &cfg.controls {
        let reader = bam::IndexedReader::from_path(control)
            .with_context(|| format!("opening indexed control BAM {}", control.display()))?;
        checked_bam_header(&reader, &reference)
            .with_context(|| format!("control BAM {}", control.display()))?;
    }
    let stdout = output_path == Path::new("-");
    let (mut out, temporary_bcf) = open_output(output_path, cfg)?;
    let depth_profile = DepthProfile::build(bam_path, &order, &reference, &header, cfg)?;
    let train_cap = depth_profile.cap(TRAIN_MAX_DEPTH.min(cfg.max_depth));
    let call_cap = depth_profile.cap(cfg.max_depth);
    if call_cap.capped_bins > 0 {
        summary.depth_capping = Some(DepthCapSummary {
            cap: call_cap.target_depth,
            peak_raw_depth: call_cap.peak_raw_depth,
            capped_bins: call_cap.capped_bins,
        });
    }
    let chunks = plan_chunks(&order, &reference, &header, cfg, &depth_profile);
    if let Some(report) = progress {
        report(ProgressEvent::stage(Stage::CalibratingBaseQualities));
    }
    let (snv_model, calibration, context) =
        error_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg, &train_cap)?;
    summary.snv_calibration = Some(calibration);
    summary.snv_context_model = Some(context);
    // The indels the alignments show are needed even when none is called: they
    // say where reads may be misaligned.
    if let Some(report) = progress {
        report(ProgressEvent::stage(Stage::LearningIndelErrors));
    }
    let indel_model =
        indel_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg, &call_cap)?;
    // Only the bases deep enough to be called are tested, so only they are corrected for: a panel
    // that covers a tenth of the genome has a tenth of the tests.
    summary.tested_reference_bases = indel_model.tested_bases.clamp(1, callable);
    summary.dropouts = indel_model.dropouts.clone();
    let ntests = summary
        .tested_reference_bases
        .checked_mul(3)
        .ok_or_else(|| anyhow!("too many tests"))?;
    write_header(
        &mut out,
        &order,
        &reference,
        ntests,
        sample,
        cfg,
        summary.depth_capping,
    )?;
    if cfg.call_indels {
        summary.indel_model = Some(indel_model.summary.clone());
    }
    let run = Run {
        bam_path,
        chunks: &chunks,
        targets: targets.as_ref(),
        primers: &primers,
        cfg,
        ntests,
        snv_model: &snv_model,
        indel_model: &indel_model,
        depth_cap: &call_cap,
    };
    let processing = run_workers(&run, &mut out, &mut summary, progress);
    if let Err(error) = processing {
        drop(out);
        if !stdout && cfg.output_format != OutputFormat::Bcf {
            let _ = std::fs::remove_file(output_path);
        }
        return Err(error);
    }
    let validation: Result<()> = out.flush().map_err(Into::into);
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
            dispersion: summary
                .snv_context_model
                .as_ref()
                .map_or(0.0, |m| m.dispersion),
            site_limits: &summary.site_limits,
        });
    }
    Ok(summary)
}
