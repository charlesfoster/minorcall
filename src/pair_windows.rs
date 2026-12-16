//! Long reads, consensus only: stretches where most reads show a run of substitutions that the
//! aligner wrote as a deletion plus an insertion of the same length. The caller cannot call those
//! bases (it ignores bases beside alignment gaps), so the consensus would keep the reference there
//! and every later round, mapped to that consensus, would fail the same way. The consensus takes
//! the sequence the reads show there, read base for base.

use std::cmp::Reverse;
use std::collections::HashMap;

use anyhow::Result;
use rust_htslib::bam::{self, Read, Record};

/// A deletion and an insertion of equal length, at most [`PAIR_MAX_LEN`] bases each, with at most
/// [`PAIR_MAX_GAP`] aligned bases and nothing else between them.
const PAIR_MAX_LEN: u32 = 3;
const PAIR_MAX_GAP: u32 = 10;
/// A pair is recurrent when at least this many reads, and this share of the reads over it, show it
/// at the same reference span (either end within one base).
const PAIR_MIN_READS: u32 = 5;
const PAIR_MIN_SHARE: f64 = 0.5;
/// Reference bases kept on each side of a recurrent pair in its window.
const WINDOW_FLANK: u32 = 8;
/// Reads that must show a window position for their majority base to be taken there; elsewhere the
/// reference base stays.
const MIN_READS_PER_BASE: u32 = 3;

/// A stretch of reference (0-based start) and the sequence the reads show there, as long as it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PairWindow {
    pub(crate) start: usize,
    pub(crate) seq: Vec<u8>,
}

impl PairWindow {
    /// One past the last reference position of the window.
    pub(crate) fn end(&self) -> usize {
        self.start + self.seq.len()
    }
}

/// The length-neutral indel pairs of `record`: each pair's reference span `[start, end)` and the
/// CIGAR index of its first operation. Only pairs with an aligned operation on both sides count.
pub(crate) fn indel_pairs(record: &Record) -> Vec<(u32, u32, usize)> {
    let cigar = record.raw_cigar();
    let aligned = |op: u32| matches!(op & 0xf, 0 | 7 | 8);
    let mut out = Vec::new();
    let mut ref_pos = record.pos().max(0) as u32;
    let mut i = 0;
    while i < cigar.len() {
        let (kind, n) = (cigar[i] & 0xf, cigar[i] >> 4);
        let start = ref_pos;
        if matches!(kind, 1 | 2) && n <= PAIR_MAX_LEN && i > 0 && aligned(cigar[i - 1]) {
            let other = if kind == 1 { 2 } else { 1 };
            let (j, m) = match (cigar.get(i + 1), cigar.get(i + 2)) {
                (Some(&b), _) if b & 0xf == other => (i + 1, 0),
                (Some(&b), Some(&c)) if aligned(b) && b >> 4 <= PAIR_MAX_GAP && c & 0xf == other => {
                    (i + 2, b >> 4)
                }
                _ => (usize::MAX, 0),
            };
            if j != usize::MAX && cigar[j] >> 4 == n && cigar.get(j + 1).is_some_and(|&op| aligned(op)) {
                out.push((start, start + n + m, i));
                ref_pos += n + m;
                i = j + 1;
                continue;
            }
        }
        if matches!(kind, 0 | 2 | 3 | 7 | 8) {
            ref_pos += cigar[i] >> 4;
        }
        i += 1;
    }
    out
}

/// Whether the reference span `[s, e)` touches a short tandem repeat (period 1-6, at least two
/// units and 8 bp), where a real indel pair is as likely as a run of substitutions.
fn touches_tandem_repeat(seq: &[u8], s: usize, e: usize) -> bool {
    (1..=6usize).any(|p| {
        let same = |i: usize| i + p < seq.len() && seq[i].eq_ignore_ascii_case(&seq[i + p]);
        let mut i = s.saturating_sub(8);
        while i < e.min(seq.len()) {
            if !same(i) {
                i += 1;
                continue;
            }
            let a = i;
            while same(i) {
                i += 1;
            }
            let b = i + p;
            if b - a >= (2 * p).max(8) && a < e && b > s {
                return true;
            }
        }
        false
    })
}

/// Sorted reference spans of the recurrent pairs among `pairs` (reads per span), given the reads
/// over each position (`cover`).
pub(crate) fn recurrent_spans(pairs: &HashMap<(u32, u32), u32>, cover: &[u32], seq: &[u8]) -> Vec<(u32, u32)> {
    let mut spans: Vec<(u32, u32)> = pairs
        .keys()
        .filter(|&&(s, e)| {
            let n: u32 = (-1i64..=1)
                .flat_map(|ds| (-1i64..=1).map(move |de| (ds, de)))
                .filter_map(|(ds, de)| {
                    let k = (u32::try_from(i64::from(s) + ds).ok()?, u32::try_from(i64::from(e) + de).ok()?);
                    pairs.get(&k).copied()
                })
                .sum();
            let over = cover
                .get(s as usize..(e as usize).min(cover.len()))
                .and_then(|d| d.iter().copied().max())
                .unwrap_or(0);
            n >= PAIR_MIN_READS
                && f64::from(n) >= PAIR_MIN_SHARE * f64::from(over.max(1))
                && !touches_tandem_repeat(seq, s as usize, e as usize)
        })
        .copied()
        .collect();
    spans.sort_unstable();
    spans
}

/// The CIGAR of `record` as (operation, length, reference start, query start) per operation.
fn cigar_walk(record: &Record) -> Vec<(u32, u32, u32, usize)> {
    let (mut r, mut q) = (record.pos().max(0) as u32, 0usize);
    record
        .raw_cigar()
        .iter()
        .map(|&op| {
            let (kind, n) = (op & 0xf, op >> 4);
            let out = (kind, n, r, q);
            if matches!(kind, 0 | 2 | 3 | 7 | 8) {
                r += n;
            }
            if matches!(kind, 0 | 1 | 4 | 7 | 8) {
                q += n as usize;
            }
            out
        })
        .collect()
}

/// The query position aligned to reference position `p`, if a base of the read is aligned there.
fn query_at(ops: &[(u32, u32, u32, usize)], p: u32) -> Option<usize> {
    ops.iter()
        .find(|&&(kind, n, r, _)| matches!(kind, 0 | 7 | 8) && r <= p && p < r + n)
        .map(|&(_, _, r, q)| q + (p - r) as usize)
}

/// The bases `record` shows over the reference stretch [lo, hi) read base for base, when every
/// insertion and deletion there belongs to a length-neutral pair whose span is one of `keys` and lies
/// inside the stretch, and the read is aligned at lo and at hi - 1.
fn ungapped_bases(record: &Record, lo: u32, hi: u32, keys: &[(u32, u32)]) -> Option<Vec<u8>> {
    let ops = cigar_walk(record);
    let mut allowed: Vec<usize> = Vec::new();
    for (s, e, i) in indel_pairs(record) {
        if keys.binary_search(&(s, e)).is_ok() && lo <= s && e <= hi {
            let j = if matches!(ops.get(i + 1).map(|o| o.0), Some(1 | 2)) { i + 1 } else { i + 2 };
            allowed.extend([i, j]);
        }
    }
    for (k, &(kind, n, r, _)) in ops.iter().enumerate() {
        let inside = match kind {
            1 => lo < r && r < hi,
            2 | 3 => r < hi && r + n > lo,
            _ => false,
        };
        if inside && !allowed.contains(&k) {
            return None;
        }
    }
    let (qa, qb) = (query_at(&ops, lo)?, query_at(&ops, hi - 1)?);
    if qb < qa || qb - qa != (hi - 1 - lo) as usize {
        return None;
    }
    let seq = record.seq();
    Some((qa..=qb).map(|i| seq[i]).collect())
}

/// The windows of the recurrent pair spans `spans` (sorted) of contig `tid`: each span with
/// [`WINDOW_FLANK`] bases each side, overlapping ones merged. Only reads that read a window base for
/// base count there (their only indels in it are recurrent pairs; [`ungapped_bases`]). At each
/// position the window takes the base most of them show when it is at least `min_af` of them and
/// [`MIN_READS_PER_BASE`] reads, else the reference base. A window is kept when its sequence differs
/// from the reference and at least half of the reads covering it read it base for base. Also
/// returns, per kept window, how many reads cover it and how many read it base for base.
pub(crate) fn windows(
    bam: &mut bam::IndexedReader,
    tid: u32,
    spans: &[(u32, u32)],
    ref_seq: &[u8],
    min_mapq: u8,
    exclude_duplicates: bool,
    min_af: f64,
) -> Result<Vec<(PairWindow, u32, u32)>> {
    // (window start, window end, pair spans inside)
    type Group = (u32, u32, Vec<(u32, u32)>);
    let len = ref_seq.len() as u32;
    let mut groups: Vec<Group> = Vec::new();
    for &(s, e) in spans {
        let (lo, hi) = (s.saturating_sub(WINDOW_FLANK), (e + WINDOW_FLANK).min(len));
        match groups.last_mut() {
            Some(g) if lo < g.1 => {
                g.1 = g.1.max(hi);
                g.2.push((s, e));
            }
            _ => groups.push((lo, hi, vec![(s, e)])),
        }
    }
    let mut out = Vec::new();
    let mut rec = Record::new();
    for (lo, hi, mut keys) in groups {
        if lo >= hi {
            continue;
        }
        keys.sort_unstable();
        let mut counts = vec![[0u32; 4]; (hi - lo) as usize];
        let (mut covering, mut clean) = (0u32, 0u32);
        bam.fetch((tid, i64::from(lo), i64::from(hi)))?;
        while let Some(result) = bam.read(&mut rec) {
            result?;
            if crate::bam_io::is_unusable(&rec, min_mapq, exclude_duplicates)
                || rec.pos() > i64::from(lo)
                || rec.cigar().end_pos() < i64::from(hi)
            {
                continue;
            }
            covering += 1;
            if let Some(bases) = ungapped_bases(&rec, lo, hi, &keys) {
                clean += 1;
                for (c, &b) in counts.iter_mut().zip(&bases) {
                    if let Some(i) = b"ACGT".iter().position(|&x| x == b.to_ascii_uppercase()) {
                        c[i] += 1;
                    }
                }
            }
        }
        let reference = ref_seq[lo as usize..hi as usize].to_ascii_uppercase();
        let seq: Vec<u8> = reference
            .iter()
            .zip(&counts)
            .map(|(&r, c)| {
                let total: u32 = c.iter().sum();
                let (i, &n) = c.iter().enumerate().max_by_key(|&(i, &n)| (n, Reverse(i))).unwrap();
                if total >= MIN_READS_PER_BASE && n > 0 && f64::from(n) + 1e-9 >= min_af * f64::from(total) {
                    b"ACGT"[i]
                } else {
                    r
                }
            })
            .collect();
        if seq != reference && covering > 0 && 2 * clean >= covering {
            out.push((PairWindow { start: lo as usize, seq }, covering, clean));
        }
    }
    Ok(out)
}
