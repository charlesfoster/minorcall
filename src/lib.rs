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
pub mod platform;
mod header;
pub mod indel;
mod indel_caller;
mod indel_candidate;
mod indel_model;
mod linkage;
pub mod noise_floor;
mod pileup;
pub mod preflight;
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
pub use error_model::{ContextSummary, FactorSummary, SiteMixing};
pub use indel_model::{IndelModelSummary, FAMILIES_PER_SITE as INDEL_TESTS_PER_SITE};
pub use snv_model::{SnvCalibrationSummary, SnvErrorModel};
pub use summary::{CallSummary, DepthCapSummary};

use anyhow::{anyhow, bail, Context, Result};
use chunk::{process_chunk, Chunk, ChunkContext, ChunkOutput};
use depth_cap::{DepthCap, DepthProfile, DEPTH_BIN};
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

impl<'a> Run<'a> {
    fn context(&self, chunk: Chunk<'a>) -> ChunkContext<'a> {
        ChunkContext {
            chunk,
            targets: self.targets,
            primers: self.primers,
            cfg: self.cfg,
            ntests: self.ntests,
            indel_model: self.indel_model,
            indel_tests: self.ntests / 3 * indel_model::FAMILIES_PER_SITE,
            depth_cap: self.depth_cap,
        }
    }
}

fn validate_config(sample: &str, cfg: &CallerConfig) -> Result<()> {
    if !(cfg.alpha > 0.0 && cfg.alpha <= 1.0 && cfg.strand_alpha > 0.0 && cfg.strand_alpha <= 1.0)
        || cfg.min_depth == 0
        || cfg.min_alt_count == 0
        || cfg.max_depth == 1
        || cfg.max_depth > u32::MAX as usize
        || cfg.snv_train_depth == 1
        || cfg.snv_train_depth > u32::MAX as usize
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

/// A/C/G/T reference bases inside the targets, and those that are neither A/C/G/T nor N.
fn count_callable_bases(
    order: &[String],
    reference: &Reference,
    targets: Option<&Intervals>,
) -> (u64, u64) {
    let (mut callable, mut ambiguous) = (0, 0);
    for id in order {
        for (pos, &base) in reference[id].iter().enumerate() {
            if !targets.is_none_or(|x| x.contains(id, pos as u64)) {
                continue;
            }
            if is_acgt(base) {
                callable += 1;
            } else if !base.eq_ignore_ascii_case(&b'N') {
                ambiguous += 1;
            }
        }
    }
    (callable, ambiguous)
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
/// On multi-threaded short-read BAMs whose total covered span fits in fewer than `cfg.threads`
/// default chunks (amplicons, small genomes), each contig's covered region is split into sub-chunks so
/// workers parallelize across threads while keeping `[0, seq.len())` contiguous.
fn plan_chunks<'a>(
    order: &'a [String],
    reference: &'a Reference,
    header: &bam::HeaderView,
    cfg: &CallerConfig,
    profile: &DepthProfile,
) -> Vec<Chunk<'a>> {
    let mut covered_bp = 0usize;
    let mut any_covered = false;
    // (start, end, covered) of each contig's covered span.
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
            for (bi, &d) in bins.iter().enumerate() {
                if d > 0 {
                    first.get_or_insert(bi);
                    last = bi;
                    nonzero += 1;
                }
            }
            if let Some(f) = first {
                let s = (f * DEPTH_BIN).min(len);
                let e = ((last + 1) * DEPTH_BIN).min(len);
                covered_bp += nonzero * DEPTH_BIN;
                any_covered = true;
                contig_spans.push((s, e, true));
            } else {
                contig_spans.push((0, 0, false));
            }
        } else {
            contig_spans.push((0, 0, false));
        }
    }
    let default_chunks: usize = order
        .iter()
        .filter(|id| header.tid(id.as_bytes()).is_some())
        .map(|id| reference[id].len().div_ceil(cfg.chunk_size))
        .sum();
    let split_short_amplicon = cfg.reads == ReadKind::Short
        && cfg.threads > 1
        && any_covered
        && covered_bp.div_ceil(cfg.chunk_size) < cfg.threads;
    let split_small_genome = cfg.threads > 1 && default_chunks < cfg.threads;

    let mut chunks = Vec::new();
    for (ci, id) in order.iter().enumerate() {
        let Some(tid) = header.tid(id.as_bytes()) else {
            continue;
        };
        let seq = &reference[id];
        let (cov_start, cov_end, covered) = contig_spans[ci];
        let cov_len = cov_end.saturating_sub(cov_start);
        let (split_lo, split_hi, n_sub) = if (split_short_amplicon || split_small_genome)
            && covered
            && cov_len >= 250
        {
            (cov_start, cov_end, cfg.threads.min((cov_len / 250).max(1)))
        } else if split_small_genome && seq.len() >= 4_000 {
            (0, seq.len(), cfg.threads.min((seq.len() / 2_000).max(1)))
        } else {
            (0, 0, 1)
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
        if split_lo > 0 {
            push_range(&mut chunks, 0, split_lo);
        }
        let span = split_hi - split_lo;
        let base = span / n_sub;
        let rem = span % n_sub;
        let mut s = split_lo;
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
        if split_hi < seq.len() {
            push_range(&mut chunks, split_hi, seq.len());
        }
    }
    chunks
}

/// Benjamini-Hochberg adjusted p-values for sorted `p` (ascending) among `tests` tests, of which
/// the untested alleles (p = 1) rank last: `q` at rank `i` is the least of `p_j tests / j` for
/// `j >= i`, at most one.
fn bh_adjusted(sorted: &[f64], tests: u64) -> Vec<f64> {
    let m = tests.max(sorted.len() as u64) as f64;
    let mut out = vec![1.0; sorted.len()];
    let mut running = 1.0f64;
    for i in (0..sorted.len()).rev() {
        running = running.min(sorted[i] * m / (i + 1) as f64);
        out[i] = running;
    }
    out
}

/// `records` with a `QVAL` added to every SNV and indel record: its `PERR` among all the p-values
/// of its kind (see [`bh_adjusted`]). Records without a `PERR` are left as they are.
fn with_q_values(
    records: &[u8],
    snv_p: &[f64],
    snv_tests: u64,
    indel_p: &[f64],
    indel_tests: u64,
) -> Vec<u8> {
    // `PERR` is written to nine significant digits: rank the p-values as they were written, so
    // a record never lands below its own entry.
    let written = |x: f64| format!("{x:.8e}").parse::<f64>().unwrap_or(x);
    let family = |p: &[f64], tests: u64| {
        let mut sorted: Vec<f64> = p.iter().copied().map(written).collect();
        sorted.sort_by(f64::total_cmp);
        let adjusted = bh_adjusted(&sorted, tests);
        (sorted, adjusted)
    };
    let snv = family(snv_p, snv_tests);
    let indel = family(indel_p, indel_tests);
    let Ok(text) = std::str::from_utf8(records) else {
        return records.to_vec();
    };
    let mut out = String::with_capacity(text.len() + text.len() / 20);
    for line in text.split_inclusive('\n') {
        let body = line.strip_suffix('\n').unwrap_or(line);
        let fields: Vec<&str> = body.split('\t').collect();
        let perr = fields.get(7).and_then(|info| {
            info.split(';')
                .find_map(|f| f.strip_prefix("PERR=")?.parse::<f64>().ok())
        });
        match (fields.len() >= 8, perr) {
            (true, Some(p)) => {
                let is_snv = fields[3].len() == 1 && fields[4].len() == 1;
                let (sorted, adjusted) = if is_snv { &snv } else { &indel };
                let rank = sorted.partition_point(|&x| x <= p);
                let q = adjusted.get(rank.max(1) - 1).copied().unwrap_or(p);
                out.push_str(&fields[..7].join("\t"));
                out.push('\t');
                out.push_str(fields[7]);
                out.push_str(&format!(";QVAL={:.6e}", q.clamp(0.0, 1.0)));
                for rest in &fields[8..] {
                    out.push('\t');
                    out.push_str(rest);
                }
                if line.ends_with('\n') {
                    out.push('\n');
                }
            }
            _ => out.push_str(line),
        }
    }
    out.into_bytes()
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
            mpsc::sync_channel::<(usize, Result<ChunkOutput>)>(window.max(1));
        for _ in 0..workers {
            let rx = Arc::clone(&job_rx);
            let tx = result_tx.clone();
            scope.spawn(move || {
                let open = || -> Result<_> {
                    let mut reader = bam::IndexedReader::from_path(run.bam_path)?;
                    bam_io::set_extra_threads(&mut reader, workers);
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
                    let ctx = run.context(chunks[index]);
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
            let mut pending: BTreeMap<usize, ChunkOutput> = BTreeMap::new();
            // The records are held until every allele is tested: a q-value needs all the
            // p-values, and a long-read SNV below the linkage floor its whole contig.
            let mut held: Vec<Vec<snv_caller::RecordLine>> = Vec::with_capacity(chunks.len());
            let mut deferred: Vec<snv_caller::DeferredLinkage> = Vec::with_capacity(chunks.len());
            let mut next = 0;
            while next < chunks.len() {
                let (index, result) = result_rx
                    .recv()
                    .context("BAM worker stopped unexpectedly")?;
                pending.insert(index, result?);
                while let Some(output) = pending.remove(&next) {
                    held.push(output.records);
                    deferred.push(output.linkage);
                    summary.absorb(&output.summary);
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
            resolve_deferred_linkage(run, &mut held, deferred, summary)?;
            let mut buffered: Vec<u8> = Vec::new();
            for (_, _, _, line) in held.into_iter().flatten() {
                writeln!(buffered, "{line}")?;
            }
            out.write_all(&with_q_values(
                &buffered,
                &summary.snv_pvalues,
                run.ntests,
                &summary.indel_pvalues,
                run.ntests / 3 * indel_model::FAMILIES_PER_SITE,
            ))?;
            Ok(())
        })();
        drop(job_tx);
        drop(result_rx);
        result
    })
}

/// Resolve every deferred long-read SNV linkage test contig by contig, once every chunk is
/// called, and add each record to its chunk's records so output is invariant to chunk splits.
fn resolve_deferred_linkage(
    run: &Run,
    held: &mut [Vec<snv_caller::RecordLine>],
    mut deferred: Vec<snv_caller::DeferredLinkage>,
    summary: &mut CallSummary,
) -> Result<()> {
    if deferred.iter().all(|d| d.pending.is_empty()) {
        return Ok(());
    }
    let chunks = run.chunks;
    let mut bam = bam::IndexedReader::from_path(run.bam_path)?;
    let mut controls = run
        .cfg
        .controls
        .iter()
        .map(bam::IndexedReader::from_path)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    // A contig's chunks are consecutive and tile it.
    let mut first = 0;
    while first < chunks.len() {
        let tid = chunks[first].tid;
        let last = first + chunks[first..].iter().take_while(|c| c.tid == tid).count();
        let mut pending = Vec::new();
        for d in &mut deferred[first..last] {
            pending.append(&mut d.pending);
        }
        if !pending.is_empty() {
            let mut partners: Vec<u64> = pending.iter().map(snv_caller::PendingLongSnv::pos).collect();
            partners.sort_unstable();
            partners.dedup();
            let contig = Chunk {
                start: 0,
                end: chunks[first].seq.len() as u64,
                ..chunks[first]
            };
            let ctx = run.context(contig);
            let records = snv_caller::SnvCaller::resolve_deferred(
                &mut bam, &ctx, pending, &partners, summary,
            )?;
            let records = chunk::check_controls(records, &mut controls, &ctx, summary)?;
            let mut touched = Vec::new();
            for record in records {
                let pos = record.0 - 1;
                let i = first + chunks[first..last].partition_point(|c| c.end <= pos);
                held[i].push(record);
                touched.push(i);
            }
            touched.sort_unstable();
            touched.dedup();
            for i in touched {
                chunk::sort_records(&mut held[i]);
            }
        }
        first = last;
    }
    Ok(())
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
    let (callable, ambiguous) = count_callable_bases(&order, &reference, targets.as_ref());
    if callable == 0 {
        bail!("no callable A/C/G/T reference bases inside the target intervals");
    }
    let mut summary = CallSummary {
        callable_reference_bases: callable,
        ambiguous_reference_bases: ambiguous,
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
    // The indel model learns from the reads the calls use; the SNV model from at most
    // `snv_train_depth` of them (0: all). `--max-depth 0` keeps every read.
    let cap_at = |depth: usize| match depth {
        0 => DepthCap::default(),
        depth => depth_profile.cap(depth),
    };
    let call_cap = cap_at(cfg.max_depth);
    let snv_train_cap = match (cfg.snv_train_depth, cfg.max_depth) {
        (0, _) => call_cap.clone(),
        (train, 0) => cap_at(train),
        (train, calls) => cap_at(train.min(calls)),
    };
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
        error_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg, &snv_train_cap)?;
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
    summary.tested_reference_bases = indel_model.tested_bases.min(callable);
    summary.dropouts = indel_model.dropouts.clone();
    let header_tests = summary
        .tested_reference_bases
        .checked_mul(3)
        .ok_or_else(|| anyhow!("too many tests"))?;
    let ntests = summary
        .tested_reference_bases
        .max(1)
        .checked_mul(3)
        .ok_or_else(|| anyhow!("too many tests"))?;
    write_header(
        &mut out,
        &order,
        &reference,
        header_tests,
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
            site_mixing: summary.snv_context_model.as_ref().map(|m| &m.site_mixing),
            site_limits: &summary.site_limits,
        });
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::platform::PlatformTuning;
    use crate::preflight::{Chemistry, Platform};
    use rust_htslib::bam::{
        header::{Header, HeaderRecord},
        record::{Cigar, CigarString, Record},
        Format, Writer,
    };

    #[test]
    fn long_read_call_is_identical_across_thread_counts() {
        let dir = std::env::temp_dir().join(format!("minorcall_threads_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 9_700usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        // Pick two linked minor-strain SNVs straddling 9_700 * 3 / 4 = 7_275 (the -t 4 boundary),
        // while staying in the same chunk under chunk_size = 4_000 at -t 1 and -t 2.
        let p1 = 7_200usize;
        let p2 = 7_350usize;
        let alt_of = |b: u8| match b {
            b'A' => b'G',
            b'C' => b'T',
            b'G' => b'A',
            _ => b'C',
        };

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
        header.push_record(&sq);
        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            // Q13 reads with ~3.3% scattered mismatches give calibrated error ~1.1%/alt (~4.4/400),
            // so 10/400 (2.5%) fails ERROR_TEST alone and requires cross-chunk LINKX across p1<->p2.
            let qual = vec![13u8; contig_len];
            for i in 0..400usize {
                let mut seq = ref_seq.clone();
                for pos in 0..contig_len {
                    if pos != p1 && pos != p2 && (i * 7 + pos) % 30 == 0 {
                        let alts = match ref_seq[pos] {
                            b'A' => [b'C', b'G', b'T'],
                            b'C' => [b'G', b'T', b'A'],
                            b'G' => [b'T', b'A', b'C'],
                            _ => [b'A', b'C', b'G'],
                        };
                        seq[pos] = alts[(i + pos) % 3];
                    }
                }
                if i < 10 {
                    seq[p1] = alt_of(ref_seq[p1]);
                    seq[p2] = alt_of(ref_seq[p2]);
                }
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&cigar), &seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                if i % 2 == 1 {
                    rec.set_reverse();
                }
                writer.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let mut vcfs: Vec<(usize, String)> = Vec::new();
        for &threads in &[1usize, 2, 4, 8] {
            let vcf_path = dir.join(format!("calls_t{threads}.vcf"));
            let cfg = CallerConfig {
                reads: ReadKind::Long,
                min_baseq: 10,
                chunk_size: 4_000,
                threads,
                call_indels: false,
                tuning: PlatformTuning::new(ReadKind::Long, Platform::Nanopore, Chemistry::R9),
                ..CallerConfig::default()
            };
            call_to_vcf_with_progress(&ref_path, &bam_path, &vcf_path, None, None, "smp", &cfg, None)
                .unwrap();
            vcfs.push((threads, std::fs::read_to_string(&vcf_path).unwrap()));
        }

        let (_, baseline) = &vcfs[0];
        assert!(
            baseline.contains("LINKX="),
            "expected cross-chunk LINKX rescue in baseline VCF:\n{baseline}"
        );
        for &(threads, ref body) in &vcfs[1..] {
            assert_eq!(
                body, baseline,
                "VCF at -t {threads} differs from -t 1"
            );
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn chunk_boundary_indel_and_too_long_are_thread_invariant() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_boundary_indel_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 1_000usize;
        let mut ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        // Make bases around 500..506 non-homopolymer so POS=501 G->GAAA is crisp.
        ref_seq[498..508].copy_from_slice(b"ACGTCGATCG");
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">c\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "c").push_tag(b"LN", contig_len);
        header.push_record(&sq);

        let bam_path = dir.join("reads.bam");
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let qual30 = vec![30u8; contig_len];
            // 47 reads ending strictly at ref 500 (exclusive boundary of chunk 0..500 at -t 2).
            let cigar_end500 = CigarString(vec![Cigar::Match(500)]);
            for i in 0..47usize {
                let mut rec = Record::new();
                rec.set(
                    format!("e{i}").as_bytes(),
                    Some(&cigar_end500),
                    &ref_seq[..500],
                    &qual30[..500],
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
            // 47 reference reads spanning full contig.
            let cigar_full = CigarString(vec![Cigar::Match(contig_len as u32)]);
            for i in 0..47usize {
                let mut rec = Record::new();
                rec.set(
                    format!("f{i}").as_bytes(),
                    Some(&cigar_full),
                    &ref_seq,
                    &qual30,
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
            // 5 reads with 3-bp insertion at pos0=500 (VCF POS=501 G->GAAA).
            let mut ins_seq = Vec::with_capacity(contig_len + 3);
            ins_seq.extend_from_slice(&ref_seq[..501]);
            ins_seq.extend_from_slice(b"AAA");
            ins_seq.extend_from_slice(&ref_seq[501..]);
            let ins_qual = vec![30u8; ins_seq.len()];
            let cigar_ins = CigarString(vec![
                Cigar::Match(501),
                Cigar::Ins(3),
                Cigar::Match((contig_len - 501) as u32),
            ]);
            for i in 0..5usize {
                let mut rec = Record::new();
                rec.set(
                    format!("i{i}").as_bytes(),
                    Some(&cigar_ins),
                    &ins_seq,
                    &ins_qual,
                );
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                writer.write(&rec).unwrap();
            }
            // 1 spanning read carrying one overlength deletion (> max_indel_len=50) across 500.
            let del_len = 60usize;
            let mut del_seq = Vec::with_capacity(contig_len - del_len);
            del_seq.extend_from_slice(&ref_seq[..480]);
            del_seq.extend_from_slice(&ref_seq[480 + del_len..]);
            let cigar_del = CigarString(vec![
                Cigar::Match(480),
                Cigar::Del(del_len as u32),
                Cigar::Match((contig_len - 480 - del_len) as u32),
            ]);
            let mut rec = Record::new();
            rec.set(
                b"longdel0",
                Some(&cigar_del),
                &del_seq,
                &qual30[..del_seq.len()],
            );
            rec.set_tid(0);
            rec.set_pos(0);
            rec.set_mapq(60);
            writer.write(&rec).unwrap();
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let mut vcfs: Vec<(usize, String)> = Vec::new();
        let mut skipped: Vec<(usize, u64)> = Vec::new();
        for &threads in &[1usize, 2, 4, 8] {
            let vcf_path = dir.join(format!("calls_t{threads}.vcf"));
            let cfg = CallerConfig {
                reads: ReadKind::Short,
                chunk_size: 500,
                threads,
                ..CallerConfig::default()
            };
            let summary = call_to_vcf_with_progress(
                &ref_path,
                &bam_path,
                &vcf_path,
                None,
                None,
                "smp",
                &cfg,
                None,
            )
            .unwrap();
            vcfs.push((threads, std::fs::read_to_string(&vcf_path).unwrap()));
            skipped.push((threads, summary.indel_model.unwrap().skipped_long_events));
        }

        let (_, baseline) = &vcfs[0];
        assert!(
            baseline.lines().any(|l| {
                !l.starts_with('#')
                    && l.split('\t').nth(1) == Some("501")
                    && l.split('\t').nth(4) == Some("GAAA")
                    && l.split('\t').nth(6) == Some("PASS")
            }),
            "expected PASS insertion 501 G->GAAA in baseline VCF:\n{baseline}"
        );
        for &(threads, ref body) in &vcfs[1..] {
            assert_eq!(body, baseline, "VCF at -t {threads} differs from -t 1");
        }
        for &(threads, count) in &skipped {
            assert_eq!(count, 1, "skipped_long_events at -t {threads} was {count}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn zero_read_bam_reports_zero_tested_bases_and_bonferroni_tests() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_zero_bam_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        std::fs::write(&ref_path, ">c\nACGTACGTACGTACGTACGT\n").unwrap();
        let mut header = Header::new();
        let mut hd = HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "c").push_tag(b"LN", 20);
        header.push_record(&sq);
        let bam_path = dir.join("empty.bam");
        {
            let _writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let vcf_path = dir.join("out.vcf");
        let cfg = CallerConfig::default();
        let summary = call_to_vcf_with_progress(
            &ref_path,
            &bam_path,
            &vcf_path,
            None,
            None,
            "smp",
            &cfg,
            None,
        )
        .unwrap();
        assert_eq!(summary.tested_reference_bases, 0);
        let body = std::fs::read_to_string(&vcf_path).unwrap();
        assert!(body.contains("##minorcall_bonferroni_tests=0\n"));
        assert!(body.contains("##minorcall_indel_bonferroni_tests=0\n"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_qname_reads_at_same_start_preserve_full_depth_and_calls() {
        use rust_htslib::bam::record::Aux;
        let dir = std::env::temp_dir().join(format!(
            "minorcall_anon_qname_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 200usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let snv_pos = [30usize, 60, 120, 160];
        let mut alt_seq = ref_seq.clone();
        for &p in &snv_pos {
            alt_seq[p] = alt_of(ref_seq[p]);
        }

        let write_bam = |path: &std::path::Path, anonymous: bool| {
            let mut header = Header::new();
            let mut hd = HeaderRecord::new(b"HD");
            hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
            header.push_record(&hd);
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
            header.push_record(&sq);
            let mut writer = Writer::from_path(path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; contig_len];
            let cigar = CigarString(vec![Cigar::Match(contig_len as u32)]);
            for i in 0..64usize {
                let seq = if i < 32 { &ref_seq } else { &alt_seq };
                let rg = if i % 2 == 0 { "rg1" } else { "rg2" };
                let mut rec = Record::new();
                let qn = if anonymous {
                    b"*".to_vec()
                } else {
                    format!("r{i}").into_bytes()
                };
                rec.set(&qn, Some(&cigar), seq, &qual);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                if i % 2 == 1 {
                    rec.set_reverse();
                }
                rec.push_aux(b"RG", Aux::String(rg)).unwrap();
                writer.write(&rec).unwrap();
            }
            drop(writer);
            bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
        };

        let named_bam = dir.join("named.bam");
        let anon_bam = dir.join("anon.bam");
        write_bam(&named_bam, false);
        write_bam(&anon_bam, true);

        let named_vcf = dir.join("named.vcf");
        let anon_vcf = dir.join("anon.vcf");
        let cfg = CallerConfig {
            reads: ReadKind::Short,
            call_indels: false,
            ..CallerConfig::default()
        };
        call_to_vcf_with_progress(&ref_path, &named_bam, &named_vcf, None, None, "smp", &cfg, None)
            .unwrap();
        call_to_vcf_with_progress(&ref_path, &anon_bam, &anon_vcf, None, None, "smp", &cfg, None)
            .unwrap();

        let pass_records = |path: &std::path::Path| -> Vec<String> {
            std::fs::read_to_string(path)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| {
                    let cols: Vec<&str> = l.split('\t').collect();
                    format!("{}:{}:{}:{}:{}", cols[0], cols[1], cols[3], cols[4], cols[6])
                })
                .collect()
        };
        let named_recs = pass_records(&named_vcf);
        let anon_recs = pass_records(&anon_vcf);
        assert_eq!(named_recs.len(), 4);
        assert_eq!(anon_recs, named_recs);

        let anon_body = std::fs::read_to_string(&anon_vcf).unwrap();
        for l in anon_body.lines().filter(|l| !l.starts_with('#')) {
            assert!(l.contains("DP=64"), "expected DP=64, got: {l}");
            assert!(l.contains("64:32,32:"), "expected AD=32,32, got: {l}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn anonymous_proper_pairs_keep_exact_molecule_depth() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_anon_paired_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let contig_len = 300usize;
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(contig_len).collect();
        let ref_path = dir.join("ref.fa");
        std::fs::write(
            &ref_path,
            format!(">ctg\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();
        let alt_of = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let snv_pos = 45usize;
        let write_bam = |path: &std::path::Path, anonymous: bool| {
            let mut header = Header::new();
            let mut hd = HeaderRecord::new(b"HD");
            hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
            header.push_record(&hd);
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", "ctg").push_tag(b"LN", contig_len);
            header.push_record(&sq);
            let mut writer = Writer::from_path(path, &header, Format::Bam).unwrap();
            let qual = vec![30u8; 80];
            let cigar = CigarString(vec![Cigar::Match(80)]);
            let mut recs = Vec::new();
            for i in 0..32usize {
                let r1_pos = 10 + i;
                let r2_pos = 140 + i;
                let mut seq1 = ref_seq[r1_pos..r1_pos + 80].to_vec();
                if i >= 16 {
                    seq1[snv_pos - r1_pos] = alt_of(ref_seq[snv_pos]);
                }
                let seq2 = ref_seq[r2_pos..r2_pos + 80].to_vec();
                let qn = if anonymous {
                    b"*".to_vec()
                } else {
                    format!("pair{i}").into_bytes()
                };
                for (pos, mpos, seq, first) in [
                    (r1_pos, r2_pos, seq1, true),
                    (r2_pos, r1_pos, seq2, false),
                ] {
                    let mut rec = Record::new();
                    rec.set(&qn, Some(&cigar), &seq, &qual);
                    rec.set_tid(0);
                    rec.set_pos(pos as i64);
                    rec.set_mtid(0);
                    rec.set_mpos(mpos as i64);
                    rec.set_paired();
                    if first {
                        rec.set_first_in_template();
                    } else {
                        rec.set_last_in_template();
                    }
                    rec.set_mapq(60);
                    if i % 2 == 1 {
                        rec.set_reverse();
                    }
                    recs.push((pos, rec));
                }
            }
            recs.sort_by_key(|(pos, _)| *pos);
            for (_, rec) in recs {
                writer.write(&rec).unwrap();
            }
            drop(writer);
            bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
        };

        let named_bam = dir.join("named.bam");
        let anon_bam = dir.join("anon.bam");
        write_bam(&named_bam, false);
        write_bam(&anon_bam, true);

        let named_vcf = dir.join("named.vcf");
        let anon_vcf = dir.join("anon.vcf");
        let cfg = CallerConfig {
            reads: ReadKind::Short,
            call_indels: false,
            ..CallerConfig::default()
        };
        call_to_vcf_with_progress(&ref_path, &named_bam, &named_vcf, None, None, "smp", &cfg, None)
            .unwrap();
        call_to_vcf_with_progress(&ref_path, &anon_bam, &anon_vcf, None, None, "smp", &cfg, None)
            .unwrap();

        let extract = |path: &std::path::Path| -> Vec<String> {
            std::fs::read_to_string(path)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(str::to_owned)
                .collect()
        };
        let named_lines = extract(&named_vcf);
        let anon_lines = extract(&anon_vcf);
        assert_eq!(named_lines.len(), 1, "expected 1 PASS record: {named_lines:?}");
        assert_eq!(anon_lines, named_lines);
        assert!(anon_lines[0].contains("DP=32"), "expected DP=32: {}", anon_lines[0]);
        assert!(anon_lines[0].contains("32:16,16:"), "expected AD=16,16: {}", anon_lines[0]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
