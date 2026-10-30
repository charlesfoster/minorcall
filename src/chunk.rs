//! One worker task: the pileup over a chunk of the reference.

use crate::calibration::IndelDispersion;
use crate::config::CallerConfig;
use crate::error_model::ErrorModel;
use crate::indel_caller::process_indel_site;
use crate::indel_candidate::finish_indels;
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

/// Exclusive end of the pileup range a chunk must scan for indel anchors.
///
/// An indel is reported at its left-normalized position, so one anchored at or
/// beyond `end` can still belong to a chunk ending at `end`. Normalizing an
/// event of length `L` that starts at interbase `s` left by at least `s - end`
/// bases needs `ref[i] == ref[i + L]` for every `i` in `[end, s)` for a
/// deletion, and for every `i` in `[end, s - L)` for an insertion (insertions
/// up to `L` bases past `end` can shift on their own sequence). So no event of
/// any length up to `max_indel_len` can reach back into the chunk from beyond
/// the largest `p_L + L`, where `p_L` is the first `i >= end` with
/// `ref[i] != ref[i + L]`. The result never exceeds the `max_indel_shift`
/// window, which bounds every allowed shift.
pub(crate) fn indel_fetch_end(seq: &[u8], end: u64, cfg: &CallerConfig) -> u64 {
    let end = end as usize;
    let limit = end.saturating_add(cfg.max_indel_shift + 1).min(seq.len());
    let mut reach = end;
    for length in 1..=cfg.max_indel_len {
        let mut i = end;
        while i < limit && i + length < seq.len() && seq[i].eq_ignore_ascii_case(&seq[i + length]) {
            i += 1;
        }
        reach = reach.max(i + length);
    }
    reach.min(limit) as u64
}

/// What the callers of one chunk share: the chunk and the run's fixed policy.
#[derive(Clone, Copy)]
pub(crate) struct ChunkContext<'a> {
    pub(crate) chunk: Chunk<'a>,
    pub(crate) targets: Option<&'a Intervals>,
    pub(crate) primers: &'a Intervals,
    pub(crate) cfg: &'a CallerConfig,
    pub(crate) ntests: u64,
    pub(crate) indel_dispersion: IndelDispersion,
}

pub(crate) fn process_chunk(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    snv_model: &ErrorModel,
) -> Result<(Vec<u8>, CallSummary)> {
    let ChunkContext {
        chunk,
        targets,
        primers,
        cfg,
        ..
    } = *ctx;
    let Chunk { id, seq, tid, .. } = chunk;
    let reference_c = CString::new(seq).context("NUL byte in reference")?;
    let fetch_end = if cfg.call_indels {
        indel_fetch_end(seq, chunk.end, cfg)
    } else {
        chunk.end
    };
    bam.fetch((tid, chunk.start as i64, fetch_end as i64))
        .with_context(|| format!("fetching {id}:{}-{}", chunk.start, chunk.end))?;
    let mut pileups = bam.pileup();
    pileups.set_max_depth(cfg.max_depth as u32);
    let mut snv = SnvCaller::default();
    let mut summary = CallSummary::default();
    let mut records: Vec<RecordLine> = Vec::new();
    let mut indel_candidates = Vec::new();
    for pileup in pileups {
        let pileup = pileup.with_context(|| format!("reading pileup for {id}"))?;
        let pos = pileup.pos() as u64;
        if pos < chunk.start || pos >= fetch_end {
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
        if cfg.call_indels && is_acgt(ref_base) {
            indel_candidates.extend(process_indel_site(&pileup, ctx, &mut summary)?);
        }
        if pos >= chunk.end {
            continue;
        }
        if !is_acgt(ref_base)
            || targets.is_some_and(|x| !x.contains(id, pos))
            || primers.contains(id, pos)
        {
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
    finish_indels(bam, ctx, indel_candidates, &mut summary, &mut records)?;
    records.sort_by(|a, b| (&a.0, &a.1, &a.2).cmp(&(&b.0, &b.1, &b.2)));
    let mut out = Vec::new();
    for (_, _, _, line) in records {
        writeln!(out, "{line}")?;
    }
    Ok((out, summary))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::indel;

    /// No indel anchored beyond the fetch window can normalize back into the
    /// chunk, for every event of every allowed length in repetitive sequence.
    #[test]
    fn indel_fetch_window_covers_every_event_that_can_shift_into_the_chunk() {
        let cfg = CallerConfig {
            max_indel_len: 4,
            ..Default::default()
        };
        let mut shifted_in = 0;
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for round in 0..12 {
            let alphabet: &[u8] = if round % 2 == 0 { b"AC" } else { b"ACGT" };
            let seq: Vec<u8> = (0..120)
                .map(|i| {
                    // Runs of a repeat unit make long left shifts possible.
                    if (i / 17) % 2 == 0 {
                        alphabet[(i % (1 + round % 3)) % alphabet.len()]
                    } else {
                        alphabet[(next() % alphabet.len() as u64) as usize]
                    }
                })
                .collect();
            for end in [10usize, 30, 47, 80] {
                let window = indel_fetch_end(&seq, end as u64, &cfg) as usize;
                assert!(window >= end && window <= seq.len());
                for start in end + 1..seq.len() - 7 {
                    for length in 1..=cfg.max_indel_len {
                        let mut events = vec![indel::Event {
                            start,
                            deleted: seq[start..start + length].to_vec(),
                            inserted: vec![],
                        }];
                        for code in 0..(alphabet.len().pow(length as u32)) {
                            let inserted = (0..length)
                                .map(|k| {
                                    alphabet[code / alphabet.len().pow(k as u32) % alphabet.len()]
                                })
                                .collect();
                            events.push(indel::Event {
                                start,
                                deleted: vec![],
                                inserted,
                            });
                        }
                        for event in events {
                            let Some(vcf) = indel::normalize(&event, &seq) else {
                                continue;
                            };
                            let output_pos0 = vcf.pos - 1;
                            if output_pos0 < end {
                                shifted_in += 1;
                                // Anchored at column start - 1, which must be scanned.
                                assert!(
                                    start - 1 < window,
                                    "round {round} end {end} start {start} {event:?} window {window}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(shifted_in > 100, "only {shifted_in} events shifted in");
    }
}
