//! One worker task: the pileup over a chunk of the reference.

use crate::config::CallerConfig;
use crate::control::{self, Finding};
use crate::error_model::ErrorModel;
use crate::indel_caller::call_indels;
use crate::indel_candidate::finish_indels;
use crate::indel_model::IndelModel;
use crate::reference::{is_acgt, Intervals};
use crate::snv_caller::{RecordLine, SnvCaller};
use crate::summary::CallSummary;
use anyhow::{bail, Context, Result};
use rust_htslib::{bam, bam::Read};
use std::ffi::CString;
use std::io::Write;

#[derive(Clone, Copy)]
pub(crate) struct Chunk<'a> {
    pub(crate) id: &'a str,
    pub(crate) seq: &'a [u8],
    pub(crate) tid: u32,
    pub(crate) start: u64,
    pub(crate) end: u64,
}

/// What the callers of one chunk share: the chunk and the run's fixed policy.
#[derive(Clone, Copy)]
pub(crate) struct ChunkContext<'a> {
    pub(crate) chunk: Chunk<'a>,
    pub(crate) targets: Option<&'a Intervals>,
    pub(crate) primers: &'a Intervals,
    pub(crate) cfg: &'a CallerConfig,
    pub(crate) ntests: u64,
    /// The sample's indel alleles and error model, and the number of indel tests.
    pub(crate) indel_model: &'a IndelModel,
    pub(crate) indel_tests: u64,
}

pub(crate) fn process_chunk(
    bam: &mut bam::IndexedReader,
    controls: &mut [bam::IndexedReader],
    ctx: &ChunkContext,
    snv_model: &ErrorModel,
) -> Result<(Vec<u8>, CallSummary)> {
    let ChunkContext {
        chunk,
        targets,
        cfg,
        ..
    } = *ctx;
    let Chunk { id, seq, tid, .. } = chunk;
    let reference_c = CString::new(seq).context("NUL byte in reference")?;
    bam.fetch((tid, chunk.start as i64, chunk.end as i64))
        .with_context(|| format!("fetching {id}:{}-{}", chunk.start, chunk.end))?;
    let mut pileups = bam.pileup();
    pileups.set_max_depth(cfg.max_depth as u32);
    let mut snv = SnvCaller::default();
    let mut summary = CallSummary::default();
    let mut records: Vec<RecordLine> = Vec::new();
    for pileup in pileups {
        let pileup = pileup.with_context(|| format!("reading pileup for {id}"))?;
        let pos = pileup.pos() as u64;
        if pos < chunk.start || pos >= chunk.end {
            continue;
        }
        if pos as usize >= seq.len() {
            bail!("BAM pileup outside FASTA contig {id}");
        }
        if pileup.depth() as usize >= cfg.max_depth {
            bail!(
                "pileup at {id}:{} reached the depth limit of {}; refusing to count a possibly truncated pileup. Subsample the BAM (for example with samtools view -s) and rerun",
                pos + 1,
                cfg.max_depth
            );
        }
        snv.expire(pos);
        let ref_base = seq[pos as usize];
        if !is_acgt(ref_base) || targets.is_some_and(|x| !x.contains(id, pos)) {
            continue;
        }
        snv.call_site(
            &pileup,
            ctx,
            &reference_c,
            snv_model,
            &mut summary,
            &mut records,
        )?;
    }
    if !controls.is_empty() {
        // Each SNV that passes in the sample is counted in the controls.
        let mut kept = Vec::with_capacity(records.len());
        for (pos, reference, alternate, mut line) in records {
            if line.split('\t').nth(6) == Some("PASS") {
                let primer = ctx.primers.interval(id, pos - 1);
                let mut seen = Vec::with_capacity(controls.len());
                for control in controls.iter_mut() {
                    seen.push(control::snv_counts(
                        control,
                        tid,
                        pos - 1,
                        alternate.as_bytes()[0],
                        primer,
                        cfg,
                    )?);
                }
                let field = |name: &str| -> usize {
                    line.split('\t')
                        .nth(7)
                        .and_then(|info| info.split(';').find_map(|f| f.strip_prefix(name)))
                        .and_then(|v| v.rsplit(',').next()?.parse().ok())
                        .unwrap_or(0)
                };
                let evidence = control::assess(cfg, (field("DP="), field("AD=")), seen.into_iter());
                summary.tally_control(evidence.finding);
                control::annotate(&mut line, &evidence);
                if evidence.finding == Finding::Present {
                    summary.pass_alleles -= 1;
                    if !cfg.emit_filtered {
                        continue;
                    }
                }
            }
            kept.push((pos, reference, alternate, line));
        }
        records = kept;
    }
    if cfg.call_indels {
        let tested = call_indels(bam, ctx, ctx.indel_model, &mut summary)?;
        finish_indels(bam, controls, ctx, tested, &mut summary, &mut records)?;
    }
    records.sort_by(|a, b| (&a.0, &a.1, &a.2).cmp(&(&b.0, &b.1, &b.2)));
    let mut out = Vec::new();
    for (_, _, _, line) in records {
        writeln!(out, "{line}")?;
    }
    Ok((out, summary))
}
