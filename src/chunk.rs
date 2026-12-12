//! One worker task: the pileup over a chunk of the reference.

use crate::config::{CallerConfig, ReadKind};
use crate::control::{self, Finding};
use crate::depth_cap::DepthCap;
use crate::error_model::ErrorModel;
use crate::indel_caller::call_indels;
use crate::indel_candidate::finish_indels;
use crate::indel_model::IndelModel;
use crate::pileup::ColumnPileup;
use crate::reference::{is_acgt, Intervals};
use crate::snv_caller::{DeferredLinkage, RecordLine, SnvCaller};
use crate::summary::CallSummary;
use anyhow::{bail, Context, Result};
use rust_htslib::bam;
use std::ffi::CString;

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
    /// Deterministic depth cap applied during calling and indel candidate discovery.
    pub(crate) depth_cap: &'a DepthCap,
}

/// A chunk's records, sorted, its summary, and the linkage it leaves to the end of the run.
pub(crate) struct ChunkOutput {
    pub(crate) records: Vec<RecordLine>,
    pub(crate) summary: CallSummary,
    pub(crate) linkage: DeferredLinkage,
}

pub(crate) fn sort_records(records: &mut [RecordLine]) {
    records.sort_by(|a, b| (&a.0, &a.1, &a.2).cmp(&(&b.0, &b.1, &b.2)));
}

pub(crate) fn process_chunk(
    bam: &mut bam::IndexedReader,
    controls: &mut [bam::IndexedReader],
    ctx: &ChunkContext,
    snv_model: &ErrorModel,
) -> Result<ChunkOutput> {
    let ChunkContext {
        chunk,
        targets,
        cfg,
        ..
    } = *ctx;
    let Chunk { id, seq, tid, .. } = chunk;
    let reference_c = CString::new(seq).context("NUL byte in reference")?;
    let mut pileups = ColumnPileup::new(
        bam,
        tid,
        chunk.start,
        chunk.end,
        false,
        cfg.reads == ReadKind::Long,
        cfg.min_mapq,
        cfg.exclude_duplicates,
        ctx.depth_cap,
    )?;
    let mut snv = SnvCaller::default();
    let mut summary = CallSummary::default();
    let mut records: Vec<RecordLine> = Vec::new();
    while let Some(pos) = pileups.next_column()? {
        if pos as usize >= seq.len() {
            bail!("BAM pileup outside FASTA contig {id}");
        }
        snv.expire(pos);
        let ref_base = seq[pos as usize];
        if !is_acgt(ref_base) || targets.is_some_and(|x| !x.contains(id, pos)) {
            continue;
        }
        snv.call_site(
            &pileups,
            ctx,
            &reference_c,
            snv_model,
            &mut summary,
            &mut records,
        )?;
    }
    drop(pileups);
    let linkage = snv.finish_chunk(bam, ctx, &mut summary, &mut records)?;
    let mut records = check_controls(records, controls, ctx, &mut summary)?;
    if cfg.call_indels {
        let tested = call_indels(bam, ctx, ctx.indel_model, &mut summary)?;
        finish_indels(bam, controls, ctx, tested, &mut summary, &mut records)?;
    }
    sort_records(&mut records);
    Ok(ChunkOutput {
        records,
        summary,
        linkage,
    })
}

/// Each SNV that passes in the sample is counted in the controls.
pub(crate) fn check_controls(
    records: Vec<RecordLine>,
    controls: &mut [bam::IndexedReader],
    ctx: &ChunkContext,
    summary: &mut CallSummary,
) -> Result<Vec<RecordLine>> {
    if controls.is_empty() {
        return Ok(records);
    }
    let (id, cfg) = (ctx.chunk.id, ctx.cfg);
    let mut kept = Vec::with_capacity(records.len());
    for (pos, reference, alternate, mut line) in records {
        if line.split('\t').nth(6) == Some("PASS") {
            let contig_primers = ctx.primers.of_contig(id);
            let mut seen = Vec::with_capacity(controls.len());
            for control in controls.iter_mut() {
                seen.push(control::snv_counts(
                    control,
                    id,
                    pos - 1,
                    alternate.as_bytes()[0],
                    contig_primers,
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
    Ok(kept)
}
