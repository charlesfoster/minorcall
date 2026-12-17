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
/// CIGAR indices of its two indel operations. Only pairs with an aligned operation on both sides count.
pub(crate) fn indel_pairs(record: &Record) -> Vec<(u32, u32, usize, usize)> {
    let cigar = record.raw_cigar();
    let aligned = |op: u32| matches!(op & 0xf, 0 | 7 | 8);
    let mut out = Vec::new();
    let mut ref_pos = record.pos().max(0) as u32;
    let mut i = 0;
    while i < cigar.len() {
        let (kind, n) = (cigar[i] & 0xf, cigar[i] >> 4);
        let start = ref_pos;
        if matches!(kind, 1 | 2) && n > 0 && n <= PAIR_MAX_LEN && i > 0 && aligned(cigar[i - 1]) {
            let other = if kind == 1 { 2 } else { 1 };
            let mut k = i + 1;
            let mut m = 0u32;
            while k < cigar.len() && aligned(cigar[k]) {
                m = m.saturating_add(cigar[k] >> 4);
                if m > PAIR_MAX_GAP {
                    break;
                }
                k += 1;
            }
            if m <= PAIR_MAX_GAP
                && cigar.get(k).is_some_and(|&op| op & 0xf == other && op >> 4 == n)
                && cigar.get(k + 1).is_some_and(|&op| aligned(op))
            {
                out.push((start, start + n + m, i, k));
                ref_pos += n + m;
                i = k + 1;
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

/// Length-neutral indel pairs of `record` outside `primer_mask` and inside `junction` `[jlo, jhi)`.
pub(crate) fn indel_pairs_filtered(
    record: &Record,
    primer_mask: (u64, u64),
    junction: (usize, usize),
) -> Vec<(u32, u32)> {
    let pairs = indel_pairs(record);
    if pairs.is_empty() {
        return Vec::new();
    }
    let cigar = record.raw_cigar();
    let mut op_q = Vec::with_capacity(cigar.len());
    let mut q = 0usize;
    for &op in cigar {
        op_q.push(q);
        if matches!(op & 0xf, 0 | 1 | 4 | 7 | 8) {
            q += (op >> 4) as usize;
        }
    }
    let (jlo, jhi) = junction;
    pairs
        .into_iter()
        .filter_map(|(s, e, i, j)| {
            if u64::from(s) < primer_mask.0 || u64::from(e) > primer_mask.1 {
                return None;
            }
            let qa = op_q[i];
            let j_len = if (cigar[j] & 0xf) == 1 { (cigar[j] >> 4) as usize } else { 0 };
            let qb = op_q[j] + j_len;
            (qa >= jlo && qb < jhi).then_some((s, e))
        })
        .collect()
}

/// Whether the reference span `[s, e)` touches a short tandem repeat (period 1-6, at least two
/// units and 8 bp), where a real indel pair is as likely as a run of substitutions.
fn touches_tandem_repeat(seq: &[u8], s: usize, e: usize) -> bool {
    (1..=6usize).any(|p| {
        let same = |i: usize| i + p < seq.len() && seq[i].eq_ignore_ascii_case(&seq[i + p]);
        let mut i = s.saturating_sub((2 * p).max(8));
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
            if touches_tandem_repeat(seq, s as usize, e as usize) {
                return false;
            }
            let n: u32 = (-1i64..=1)
                .flat_map(|ds| (-1i64..=1).map(move |de| (ds, de)))
                .filter_map(|(ds, de)| {
                    let ns = u32::try_from(i64::from(s) + ds).ok()?;
                    let ne = u32::try_from(i64::from(e) + de).ok()?;
                    let &cnt = pairs.get(&(ns, ne))?;
                    (!touches_tandem_repeat(seq, ns as usize, ne as usize)).then_some(cnt)
                })
                .sum();
            let over = cover
                .get(s as usize..(e as usize).min(cover.len()))
                .and_then(|d| d.iter().copied().max())
                .unwrap_or(0);
            n >= PAIR_MIN_READS && f64::from(n) >= PAIR_MIN_SHARE * f64::from(over.max(1))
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

/// Inclusive query-index bounds `(q_min, q_max)` of read bases falling inside reference `[lo, hi)`.
fn query_bounds(ops: &[(u32, u32, u32, usize)], lo: u32, hi: u32) -> Option<(usize, usize)> {
    let mut bounds: Option<(usize, usize)> = None;
    let mut extend = |a: usize, b: usize| {
        bounds = Some(match bounds {
            Some((mn, mx)) => (mn.min(a), mx.max(b)),
            None => (a, b),
        });
    };
    for &(kind, n, r, q) in ops {
        if n == 0 {
            continue;
        }
        if matches!(kind, 0 | 7 | 8) && r < hi && r + n > lo {
            let os = r.max(lo);
            let oe = (r + n).min(hi);
            extend(q + (os - r) as usize, q + (oe - 1 - r) as usize);
        } else if kind == 1 && lo < r && r < hi {
            extend(q, q + n as usize - 1);
        }
    }
    bounds
}

/// Filters and thresholds passed to [`windows`].
pub(crate) struct WindowOpts<'a> {
    pub(crate) cover: &'a [u32],
    pub(crate) primers: &'a [(u64, u64)],
    pub(crate) min_mapq: u8,
    pub(crate) min_baseq: u8,
    pub(crate) exclude_duplicates: bool,
    pub(crate) min_af: f64,
    pub(crate) iupac_min_af: Option<f64>,
    pub(crate) min_depth: usize,
}

/// The windows of the recurrent pair spans `spans` (sorted) of contig `tid`: each span with
/// [`WINDOW_FLANK`] bases each side, overlapping ones merged. Only reads that read a window base for
/// base count there (their only indels in it are recurrent pairs). At each position the window takes
/// the base most of them show when it is at least `min_af.max(0.5)` of them and [`MIN_READS_PER_BASE`]
/// reads (or an IUPAC ambiguity code when `iupac_min_af` is set), else the reference base. A window
/// is kept when its sequence differs from the reference, at least half of the reads covering the pair
/// span cover the window, at least half of those read it base for base, and no window position has an
/// unallowed non-pair indel in 25% or more of covering reads. Also returns, per kept window, how many reads
/// cover it and how many read it base for base.
pub(crate) fn windows(
    bam: &mut bam::IndexedReader,
    tid: u32,
    spans: &[(u32, u32)],
    ref_seq: &[u8],
    opts: &WindowOpts<'_>,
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
        let wlen = (hi - lo) as usize;
        let mut counts = vec![[0u32; 4]; wlen];
        let mut unallowed_at = vec![0u32; wlen];
        let mut bad_mask = vec![false; wlen];
        let (mut covering, mut clean) = (0u32, 0u32);
        bam.fetch((tid, i64::from(lo), i64::from(hi)))?;
        while let Some(result) = bam.read(&mut rec) {
            result?;
            if crate::bam_io::is_unusable(&rec, opts.min_mapq, opts.exclude_duplicates) {
                continue;
            }
            let span = crate::bam_io::aligned_span(&rec);
            if span.0 > u64::from(lo) || span.1 < u64::from(hi) {
                continue;
            }
            let pmask = crate::bam_io::primer_mask_for_record(opts.primers, &rec, span, true);
            if u64::from(lo) < pmask.0 || u64::from(hi) > pmask.1 {
                continue;
            }
            let ops = cigar_walk(&rec);
            let (jlo, jhi) = crate::bam_io::junction_bounds(&rec);
            if let Some((qmin, qmax)) = query_bounds(&ops, lo, hi) {
                if qmin < jlo || qmax >= jhi {
                    continue;
                }
            }
            covering += 1;
            let mut allowed: Vec<usize> = Vec::new();
            let mut any_pair: Vec<usize> = Vec::new();
            for (s, e, i, j) in indel_pairs(&rec) {
                if lo <= s && e <= hi {
                    any_pair.extend([i, j]);
                    if keys.binary_search(&(s, e)).is_ok() {
                        allowed.extend([i, j]);
                    }
                }
            }
            bad_mask.fill(false);
            let mut has_unallowed = false;
            for (k, &(kind, n, r, _)) in ops.iter().enumerate() {
                if allowed.contains(&k) {
                    continue;
                }
                let count_bad = !any_pair.contains(&k);
                match kind {
                    1 if lo < r && r < hi => {
                        has_unallowed = true;
                        if count_bad {
                            bad_mask[(r - 1 - lo) as usize] = true;
                            bad_mask[(r - lo) as usize] = true;
                        }
                    }
                    2 | 3 if r < hi && r + n > lo => {
                        has_unallowed = true;
                        if count_bad {
                            let bs = (r.max(lo) - lo) as usize;
                            let be = ((r + n).min(hi) - lo) as usize;
                            bad_mask[bs..be].fill(true);
                        }
                    }
                    _ => {}
                }
            }
            if has_unallowed {
                for (u, &b) in unallowed_at.iter_mut().zip(&bad_mask) {
                    if b {
                        *u += 1;
                    }
                }
                continue;
            }
            let Some(qa) = query_at(&ops, lo) else {
                continue;
            };
            let Some(qb) = query_at(&ops, hi - 1) else {
                continue;
            };
            if qb < qa || qb - qa != wlen - 1 || qa < jlo || qb >= jhi {
                continue;
            }
            clean += 1;
            let seq = rec.seq();
            let qual = rec.qual();
            for (idx, c) in counts.iter_mut().enumerate() {
                let qi = qa + idx;
                if qi < qual.len() && crate::bam_io::usable_bq(qual[qi], opts.min_baseq) {
                    if let Some(slot) = b"ACGT".iter().position(|&x| x == seq[qi].to_ascii_uppercase()) {
                        c[slot] += 1;
                    }
                }
            }
        }
        let pair_cover = keys
            .iter()
            .filter_map(|&(s, e)| {
                opts.cover
                    .get(s as usize..(e as usize).min(opts.cover.len()))
                    .and_then(|d| d.iter().copied().max())
            })
            .max()
            .unwrap_or(0);
        let max_unallowed = unallowed_at.iter().copied().max().unwrap_or(0);
        if covering < PAIR_MIN_READS
            || (covering as usize) < opts.min_depth
            || 2 * covering < pair_cover
            || 2 * clean < covering
            || 4 * max_unallowed >= covering
        {
            continue;
        }
        let eff_min_af = opts.min_af.max(0.5);
        let reference = ref_seq[lo as usize..hi as usize].to_ascii_uppercase();
        let seq: Vec<u8> = reference
            .iter()
            .zip(&counts)
            .map(|(&r, c)| {
                let total: u32 = c.iter().sum();
                if total < MIN_READS_PER_BASE {
                    return r;
                }
                if let Some(iupac_af) = opts.iupac_min_af {
                    let mut bitmask = 0u8;
                    for (i, &n) in c.iter().enumerate() {
                        if n > 0 && f64::from(n) + 1e-9 >= iupac_af * f64::from(total) {
                            bitmask |= 1u8 << i;
                        }
                    }
                    if bitmask.count_ones() >= 2 {
                        return crate::consensus::mask_to_iupac(bitmask);
                    }
                }
                let (i, &n) = c
                    .iter()
                    .enumerate()
                    .max_by_key(|&(i, &n)| (n, b"ACGT"[i] == r, Reverse(i)))
                    .unwrap();
                if n > 0 && f64::from(n) + 1e-9 >= eff_min_af * f64::from(total) {
                    b"ACGT"[i]
                } else {
                    r
                }
            })
            .collect();
        if seq != reference {
            out.push((PairWindow { start: lo as usize, seq }, covering, clean));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    #[test]
    fn indel_pairs_handles_eqx_cigar() {
        let m_cig = CigarString(vec![
            Cigar::Match(100),
            Cigar::Del(1),
            Cigar::Match(4),
            Cigar::Ins(1),
            Cigar::Match(95),
        ]);
        let eqx_cig = CigarString(vec![
            Cigar::Equal(100),
            Cigar::Del(1),
            Cigar::Equal(1),
            Cigar::Diff(2),
            Cigar::Equal(1),
            Cigar::Ins(1),
            Cigar::Equal(95),
        ]);
        let mut r_m = Record::new();
        r_m.set(b"m", Some(&m_cig), &[b'A'; 200], &[30u8; 200]);
        r_m.set_pos(0);
        let mut r_eqx = Record::new();
        r_eqx.set(b"e", Some(&eqx_cig), &[b'A'; 200], &[30u8; 200]);
        r_eqx.set_pos(0);

        let pm = indel_pairs(&r_m);
        let pe = indel_pairs(&r_eqx);
        assert_eq!(pm.len(), 1);
        assert_eq!(pe.len(), 1);
        assert_eq!((pm[0].0, pm[0].1), (100, 105));
        assert_eq!((pe[0].0, pe[0].1), (100, 105));
    }

    #[test]
    fn touches_tandem_repeat_catches_period6_before_start() {
        // Period-6 repeat "ACGTGCACGTGC" (12 bp) at [10, 22); pair span [20, 25) overlaps at 20..22.
        let seed = b"ACGTGCATGCTAGCATCGA";
        let mut seq: Vec<u8> = (0..50).map(|i| seed[i % seed.len()]).collect();
        seq[10..22].copy_from_slice(b"ACGTGCACGTGC");
        assert!(touches_tandem_repeat(&seq, 20, 25));

        // 1-read jittered neighbor [22, 27) just outside [10, 22) must not borrow counts from [21, 26).
        assert!(!touches_tandem_repeat(&seq, 22, 27));
        let mut pairs = HashMap::new();
        pairs.insert((21, 26), 10); // touches repeat -> excluded
        pairs.insert((22, 27), 1);  // only 1 read -> must not reach PAIR_MIN_READS
        let cover = vec![12u32; 50];
        assert!(recurrent_spans(&pairs, &cover, &seq).is_empty());
    }
}
