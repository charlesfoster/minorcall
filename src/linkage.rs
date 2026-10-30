//! Haplotype linkage rescue for indels the error test rejected.

use crate::bam_io;
use crate::config::CallerConfig;
use crate::indel_caller::INDEL_WIDENING_MAX_AF;
use crate::indel_candidate::IndelCandidate;
use crate::stats;
use anyhow::Result;
use rust_htslib::bam::record::Cigar;
use rust_htslib::{bam, bam::Read};
use std::collections::HashMap;

/// Reads within this many bases of an indel are searched for linked SNVs.
const LINKAGE_WINDOW: i64 = 250;
/// Reads with the indel, and reads without it, each needed at one SNV.
const LINKAGE_MIN_READS: usize = 5;
/// Alternate reads needed before an indel is tried for linkage.
const LINKAGE_MIN_COUNT: usize = 10;
/// Allele fraction of the indel, and of its partner, below which linkage proves
/// little: errors cluster on damaged reads, so two noise alleles of a fraction
/// of a percent can share reads at any depth.
const LINKAGE_MIN_AF: f64 = 0.01;

/// An indel only the error test (or the incomplete-quality flag) stopped, below
/// the allele fraction at which the widening no longer applies.
pub(crate) fn linkage_eligible(c: &IndelCandidate) -> bool {
    !c.filters.is_empty()
        && c.filters
            .iter()
            .all(|f| matches!(*f, "ERROR_TEST" | "INDEL_QUALITY_INCOMPLETE"))
        && c.count >= LINKAGE_MIN_COUNT
        && c.count as f64 >= LINKAGE_MIN_AF * c.depth as f64
        && (c.count as f64) < INDEL_WIDENING_MAX_AF * c.depth as f64
}

/// Haplotype linkage: a real indel travels with the alleles of nearby variants
/// on the same haplotype, an error does not. Positions within the window where
/// a non-reference base has a similar allele fraction and enough reads are the
/// partners; for each, molecules with and without the indel are compared for
/// carrying that base (one-sided Fisher exact test). The best partner counts,
/// corrected for the partners examined and for the number of indel tests in the
/// genome. Partners come from the reads themselves, so the result does not
/// depend on how the genome is cut into chunks. Returns the LINK annotation
/// when the indel is rescued; absent or weak linkage never removes a call.
pub(crate) fn linkage_evidence(
    bam: &mut bam::IndexedReader,
    tid: u32,
    seq: &[u8],
    c: &IndelCandidate,
    cfg: &CallerConfig,
    indel_tests: u64,
) -> Result<Option<String>> {
    let anchor = c.raw_pos as i64 - 1;
    let size = c.reference.len().abs_diff(c.alternate.len()) as i64;
    let insertion = c.kind == "INS";
    let af = c.count as f64 / c.depth as f64;
    let lo = (anchor - LINKAGE_WINDOW).max(0);
    let hi = (anchor + LINKAGE_WINDOW + size + 2).min(seq.len() as i64);
    let width = (hi - lo) as usize;
    bam.fetch((tid, lo, hi))?;
    // Base codes per molecule and window position: 0 none, 1-4 ACGT, 5 mates disagree.
    struct Molecule {
        carrier: Option<bool>,
        conflict: bool,
        bases: Vec<u8>,
    }
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 0,
    };
    let mut molecules: HashMap<Vec<u8>, Molecule> = HashMap::new();
    for rec in bam.records() {
        let rec = rec?;
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
            continue;
        }
        let read_seq = rec.seq();
        let qualities = rec.qual();
        let (mut ref_pos, mut query_pos) = (rec.pos(), 0usize);
        let (mut covers, mut has_event) = (false, false);
        let mut bases = vec![0u8; width];
        for op in rec.cigar().iter() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    let n = n as i64;
                    if ref_pos <= anchor && anchor < ref_pos + n {
                        covers = true;
                    }
                    for p in ref_pos.max(lo)..(ref_pos + n).min(hi) {
                        let q = query_pos + (p - ref_pos) as usize;
                        if q < read_seq.len()
                            && q < qualities.len()
                            && qualities[q] >= cfg.min_baseq
                        {
                            bases[(p - lo) as usize] = code(read_seq[q]);
                        }
                    }
                    ref_pos += n;
                    query_pos += n as usize;
                }
                Cigar::Del(n) => {
                    if !insertion && n as i64 == size && (ref_pos - 1 - anchor).abs() <= 5 {
                        has_event = true;
                    }
                    ref_pos += n as i64;
                }
                Cigar::RefSkip(n) => ref_pos += n as i64,
                Cigar::Ins(n) => {
                    if insertion && n as i64 == size && (ref_pos - 1 - anchor).abs() <= 5 {
                        has_event = true;
                    }
                    query_pos += n as usize;
                }
                Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        if !covers && !has_event {
            continue;
        }
        let m = molecules
            .entry(rec.qname().to_vec())
            .or_insert_with(|| Molecule {
                carrier: None,
                conflict: false,
                bases: vec![0u8; width],
            });
        match m.carrier {
            None => m.carrier = Some(has_event),
            Some(previous) => m.conflict |= previous != has_event,
        }
        for (slot, &b) in m.bases.iter_mut().zip(&bases) {
            if b == 0 {
                continue;
            }
            *slot = match *slot {
                0 => b,
                x if x == b => x,
                _ => 5,
            };
        }
    }
    molecules.retain(|_, m| !m.conflict && m.carrier.is_some());
    // One pass over the molecules tallies every window position, so finding the
    // partners costs the same however many positions the window has.
    let mut tallies = vec![[0usize; 4]; width];
    for m in molecules.values() {
        for (tally, &b) in tallies.iter_mut().zip(&m.bases) {
            if (1..=4).contains(&b) {
                tally[usize::from(b - 1)] += 1;
            }
        }
    }
    let mut examined = 0u64;
    let mut best: Option<(f64, i64, [usize; 4])> = None;
    for (offset, tally) in tallies.iter().enumerate() {
        let p = lo + offset as i64;
        let d = p - anchor;
        if d >= -2 && d <= size + 2 {
            continue;
        }
        let ref_code = code(seq[p as usize]);
        let covered: usize = tally.iter().sum();
        if ref_code == 0 || covered == 0 {
            continue;
        }
        for alt in 1..=4u8 {
            let with_alt = tally[usize::from(alt - 1)];
            if alt == ref_code || with_alt < LINKAGE_MIN_COUNT {
                continue;
            }
            let f = with_alt as f64 / covered as f64;
            if f < (0.5 * af).max(LINKAGE_MIN_AF) || f > (2.0 * af).min(0.9) {
                continue;
            }
            let mut t = [0usize; 4];
            for m in molecules.values() {
                let base = m.bases[offset];
                if base == 0 || base == 5 {
                    continue;
                }
                let has = m.carrier == Some(true);
                t[usize::from(!has) * 2 + usize::from(base != alt)] += 1;
            }
            if t[0] + t[1] < LINKAGE_MIN_READS || t[2] + t[3] < LINKAGE_MIN_READS {
                continue;
            }
            examined += 1;
            let with = t[0] as f64 / (t[0] + t[1]) as f64;
            let without = t[2] as f64 / (t[2] + t[3]) as f64;
            if with <= without {
                continue;
            }
            let p_value = stats::fisher_upper(t[0], t[1], t[2], t[3]);
            if best.is_none_or(|b| p_value < b.0) {
                best = Some((p_value, p, t));
            }
        }
    }
    let Some((p, snv, t)) = best else {
        return Ok(None);
    };
    let corrected = p * examined as f64 * indel_tests as f64;
    if corrected > cfg.alpha {
        return Ok(None);
    }
    Ok(Some(format!(
        "{}:{}/{}:{}/{}:{corrected:.2e}",
        snv + 1,
        t[0],
        t[0] + t[1],
        t[2],
        t[2] + t[3]
    )))
}
