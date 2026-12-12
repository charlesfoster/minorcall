//! Which reads may be counted.

use rust_htslib::bam::record::Record;

/// A read that no count may include: unmapped, secondary, supplementary,
/// failing vendor QC, or (when `exclude_duplicates`) marked duplicate.
#[inline]
pub(crate) fn is_discarded(record: &Record, exclude_duplicates: bool) -> bool {
    record.is_unmapped()
        || record.is_secondary()
        || record.is_supplementary()
        || record.is_quality_check_failed()
        || (exclude_duplicates && record.is_duplicate())
}

/// A read that cannot contribute evidence: discarded, or with a mapping quality
/// that is unavailable (255) or below `min_mapq`.
#[inline]
pub(crate) fn is_unusable(record: &Record, min_mapq: u8, exclude_duplicates: bool) -> bool {
    is_discarded(record, exclude_duplicates) || record.mapq() == 255 || record.mapq() < min_mapq
}

/// Whether base quality `q` is present (not `255` / `*`) and at least `min_baseq`.
#[inline]
pub(crate) fn usable_bq(q: u8, min_baseq: u8) -> bool {
    q != 255 && q >= min_baseq
}

/// Long reads: aligned bases this close to the split of a split read are not used.
pub(crate) const JUNCTION_MARGIN: usize = 30;
/// A clip at least this long is where the rest of a split read went.
const JUNCTION_MIN_CLIP: u32 = 10;

/// Long reads: aligned bases within this distance of an alignment indel are not used for SNVs.
pub(crate) const LONG_SNV_INDEL_MARGIN: usize = 2;

fn call_indel_intervals(record: &Record, margin: usize, mut f: impl FnMut(usize, usize)) {
    let mut q = 0usize;
    let mut aligned = false;
    for &op in record.raw_cigar() {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                aligned = true;
                q += len;
            }
            1 => {
                if aligned {
                    f(q.saturating_sub(margin), q + len + margin);
                }
                q += len;
            }
            2 if aligned => {
                f(q.saturating_sub(margin), q + margin);
            }
            2 | 3 => {}
            4 => q += len,
            _ => {}
        }
    }
}

/// Sorted, merged half-open query intervals `[lo, hi)` within `margin` query bases of an internal indel.
pub(crate) fn indel_neighbor_intervals(record: &Record, margin: usize) -> Box<[(u32, u32)]> {
    if margin == 0 {
        return Box::new([]);
    }
    let len = record.seq_len();
    let mut intervals: Vec<(u32, u32)> = Vec::new();
    call_indel_intervals(record, margin, |lo, hi| {
        let lo = lo.min(len) as u32;
        let hi = hi.min(len) as u32;
        if lo < hi {
            if let Some(last) = intervals.last_mut() {
                if lo <= last.1 {
                    last.1 = last.1.max(hi);
                    return;
                }
            }
            intervals.push((lo, hi));
        }
    });
    intervals.into_boxed_slice()
}

/// Marks alignment quality slots within `margin` query bases of an internal indel as `sentinel`.
#[cfg(test)]
pub(crate) fn mask_indel_neighbors(record: &Record, errors: &mut [u16], sentinel: u16, margin: usize) {
    if margin == 0 {
        return;
    }
    let len = errors.len();
    call_indel_intervals(record, margin, |lo, hi| {
        for slot in &mut errors[lo.min(len)..hi.min(len)] {
            *slot = sentinel;
        }
    });
}

/// Extra BGZF decompression threads for each reader of a run with `workers` parallel workers:
/// what the cores leave over, at most three. Decompression is most of the time of a pass over a
/// BAM, and it does not change the records or their order.
pub(crate) fn extra_threads(workers: usize) -> usize {
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    (cores / workers.max(1)).saturating_sub(1).min(3)
}

/// Give `reader` the [`extra_threads`] of a run with `workers` workers. When the cores leave none
/// over it keeps the single-threaded reader: htslib panics on a thread count of zero.
pub(crate) fn set_extra_threads(reader: &mut impl rust_htslib::bam::Read, workers: usize) {
    let n = extra_threads(workers);
    if n > 0 {
        let _ = reader.set_threads(n);
    }
}

/// Whether `qpos` lies within `margin` query bases of an internal alignment indel.
pub(crate) fn beside_indel(record: &Record, qpos: usize, margin: usize) -> bool {
    if margin == 0 {
        return false;
    }
    let mut hit = false;
    call_indel_intervals(record, margin, |lo, hi| {
        if qpos >= lo && qpos < hi {
            hit = true;
        }
    });
    hit
}

/// Half-open query range `[lo, hi)` outside the [`JUNCTION_MARGIN`] bases beside
/// any split-read join (clip >= [`JUNCTION_MIN_CLIP`] with an `SA` tag).
/// A read without such a split returns `(0, record.seq_len())`.
pub(crate) fn junction_bounds(record: &Record) -> (usize, usize) {
    let cigar = record.raw_cigar();
    let clip = |ops: &mut dyn Iterator<Item = &u32>| {
        let (mut total, mut soft) = (0u32, 0u32);
        for op in ops {
            match op & 0xf {
                4 => {
                    total += op >> 4;
                    soft += op >> 4;
                }
                5 => total += op >> 4,
                _ => break,
            }
        }
        (total, soft as usize)
    };
    let len = record.seq_len();
    let (lead, lead_soft) = clip(&mut cigar.iter());
    let (trail, trail_soft) = clip(&mut cigar.iter().rev());
    if (lead < JUNCTION_MIN_CLIP && trail < JUNCTION_MIN_CLIP) || record.aux(b"SA").is_err() {
        return (0, len);
    }
    let lo = if lead >= JUNCTION_MIN_CLIP {
        lead_soft + JUNCTION_MARGIN
    } else {
        0
    };
    let hi = if trail >= JUNCTION_MIN_CLIP {
        len.saturating_sub(JUNCTION_MARGIN + trail_soft)
    } else {
        len
    };
    (lo, hi)
}

/// Whether read offset `qpos` lies within [`JUNCTION_MARGIN`] bases of the
/// point where a split read (one with a supplementary alignment) leaves this
/// alignment. The read is two or more molecules joined (a chimera, or amplicons
/// chained end to end), and the bases beside the join are the ends of those
/// molecules: primer, adapter, or the start of the next one that the aligner
/// ran into. They show as clustered minor alleles in every read that is split
/// there. A read that is merely clipped (a trimmed primer or adapter) has no
/// supplementary alignment and loses nothing.
pub(crate) fn beside_junction(record: &Record, qpos: usize) -> bool {
    let (lo, hi) = junction_bounds(record);
    qpos < lo || qpos >= hi
}

/// [`beside_junction`] for every offset of one record, with the clips and the supplementary
/// alignment looked up once (for walks over all bases of a long read).
pub(crate) fn junction_test(record: &Record) -> impl Fn(usize) -> bool {
    let (lo, hi) = junction_bounds(record);
    move |qpos| qpos < lo || qpos >= hi
}

/// An alignment that starts or ends this close outside a primer still counts
/// as starting or ending in it (ragged ends, a base of adapter).
const PRIMER_SLACK: u64 = 5;
/// A long read whose end is soft-clipped (adapter and barcode) can carry some of that sequence
/// aligned this far outside a primer. Read off the held-out variabel ARTIC runs (overhangs of 1 to
/// 25 bases); on the development ARTIC runs false SNVs fall with the slack up to 25 and are the
/// same at 60.
const LONG_READ_OVERHANG_SLACK: u64 = 25;

/// Aligned reference span `(start, exclusive_end)` of `record`.
#[inline]
pub(crate) fn aligned_span(record: &Record) -> (u64, u64) {
    let start = record.pos().max(0) as u64;
    let aligned: u64 = record
        .raw_cigar()
        .iter()
        .filter(|op| matches!(*op & 0xf, 0 | 2 | 3 | 7 | 8))
        .map(|op| u64::from(op >> 4))
        .sum();
    (start, start + aligned)
}

/// Clipped bases before the aligned part, reference bases, and clipped bases after it, of a CIGAR
/// given as BAM operation codes and lengths.
fn cigar_extent(ops: impl Iterator<Item = (u32, i64)>) -> (i64, i64, i64) {
    let (mut lead, mut len, mut trail, mut inside) = (0, 0, 0, false);
    for (op, n) in ops {
        match op {
            4 | 5 if inside => trail += n,
            4 | 5 => lead += n,
            _ => {
                inside = true;
                trail = 0;
                if matches!(op, 0 | 2 | 3 | 7 | 8) {
                    len += n;
                }
            }
        }
    }
    (lead, len, trail)
}

/// [`cigar_extent`] of a CIGAR string such as the `MC` tag's; `None` if it does not parse or
/// covers no reference.
fn text_cigar_extent(cigar: &str) -> Option<(i64, i64, i64)> {
    let mut ops = Vec::new();
    let mut n = 0i64;
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            n = n.checked_mul(10)?.checked_add(i64::from(c - b'0'))?;
        } else {
            let code = b"MIDNSHP=X".iter().position(|&o| o == c)? as u32;
            ops.push((code, n));
            n = 0;
        }
    }
    let extent = cigar_extent(ops.into_iter());
    (extent.1 > 0).then_some(extent)
}

/// The base a read was sequenced from, clipped bases included: the first of a forward read, the
/// last of a reverse one. Clipping a read after alignment moves its position, not this base.
fn five_prime(pos: i64, reverse: bool, (lead, len, trail): (i64, i64, i64)) -> i64 {
    if reverse {
        pos + len + trail - 1
    } else {
        pos - lead
    }
}

/// The fragment of a paired read whose mate is mapped to the same contig: from one mate's
/// sequenced 5' end to the other's (zero-based, half-open). Primer clipping after alignment can
/// leave TLEN and the mate's position and CIGAR (`MC`) as they were, but the two 5' ends stay
/// put, so both mates give the same span either way. `None` without an `MC` tag.
pub(crate) fn fragment_span(record: &Record) -> Option<(i64, i64)> {
    if !record.is_paired() || record.is_mate_unmapped() || record.mtid() != record.tid() {
        return None;
    }
    let Ok(rust_htslib::bam::record::Aux::String(mc)) = record.aux(b"MC") else {
        return None;
    };
    let mate = text_cigar_extent(mc)?;
    let own = cigar_extent(record.raw_cigar().iter().map(|&op| (op & 0xf, i64::from(op >> 4))));
    if own.1 == 0 {
        return None;
    }
    let a = five_prime(record.pos(), record.is_reverse(), own);
    let b = five_prime(record.mpos(), record.is_mate_reverse(), mate);
    Some((a.min(b), a.max(b) + 1))
}

/// Leading and trailing soft-clip lengths `(lead, trail)` of `record`.
#[inline]
pub(crate) fn soft_clip_ends(record: &Record) -> (u32, u32) {
    let cigar = record.raw_cigar();
    if cigar.is_empty() {
        return (0, 0);
    }
    let op_kind = |op: u32| op & 0xf;
    let op_len = |op: u32| op >> 4;
    let mut lead = 0u32;
    let mut lead_idx = None;
    for (idx, &op) in cigar.iter().enumerate() {
        match op_kind(op) {
            4 => {
                lead = op_len(op);
                lead_idx = Some(idx);
                break;
            }
            5 => {}
            _ => break,
        }
    }
    let mut trail = 0u32;
    for (idx, &op) in cigar.iter().enumerate().rev() {
        if lead_idx == Some(idx) {
            break;
        }
        match op_kind(op) {
            4 => {
                trail = op_len(op);
                break;
            }
            5 => {}
            _ => break,
        }
    }
    (lead, trail)
}

/// Reference mask `(mask_left_until, mask_right_from)` for a read with aligned `span` against
/// sorted non-overlapping `primers`: the primer the read starts or ends in, and the bases aligned
/// outside it, within [`PRIMER_SLACK`], or [`LONG_READ_OVERHANG_SLACK`] at an end with `overhang`
/// set (a long read's soft-clipped end).
#[inline]
pub(crate) fn primer_end_mask(
    primers: &[(u64, u64)],
    span: (u64, u64),
    overhang: (bool, bool),
) -> (u64, u64) {
    if primers.is_empty() || span.0 >= span.1 {
        return (0, u64::MAX);
    }
    // A read that starts where a primer ends (or ends where one starts) had that primer clipped
    // off: what follows is template, whatever primer lies a few bases further in.
    let trimmed_left = {
        let i = primers.partition_point(|&(_, e)| e <= span.0);
        i > 0 && primers[i - 1].1 + PRIMER_SLACK >= span.0
    };
    let trimmed_right = {
        let i = primers.partition_point(|&(s, _)| s < span.1);
        i < primers.len() && primers[i].0 <= span.1 + PRIMER_SLACK
    };
    let left = if let Some(p) = crate::reference::interval_in(primers, span.0) {
        p.1
    } else if trimmed_left {
        0
    } else {
        let slack = if overhang.0 {
            LONG_READ_OVERHANG_SLACK
        } else {
            PRIMER_SLACK
        };
        let idx = primers.partition_point(|&(s, _)| s <= span.0);
        if idx < primers.len() && primers[idx].0 <= span.0 + slack && span.1 > primers[idx].1 {
            primers[idx].1
        } else {
            0
        }
    };
    let right = if let Some(p) = crate::reference::interval_in(primers, span.1 - 1) {
        p.0
    } else if trimmed_right {
        u64::MAX
    } else {
        let slack = if overhang.1 {
            LONG_READ_OVERHANG_SLACK
        } else {
            PRIMER_SLACK
        };
        let idx = primers.partition_point(|&(_, e)| e <= span.1);
        if idx > 0 && primers[idx - 1].1 + slack >= span.1 && span.0 < primers[idx - 1].0 {
            primers[idx - 1].0
        } else {
            u64::MAX
        }
    };
    (left, right)
}

/// Whether `pos` lies inside a read's [`primer_end_mask`].
#[inline]
pub(crate) fn in_primer_mask(mask: (u64, u64), pos: u64) -> bool {
    pos < mask.0 || pos >= mask.1
}

/// Computes the [`primer_end_mask`] for `record` with precomputed aligned `span`; only long reads
/// get the overhang slack.
#[inline]
pub(crate) fn primer_mask_for_record(
    primers: &[(u64, u64)],
    record: &Record,
    span: (u64, u64),
    long_reads: bool,
) -> (u64, u64) {
    if primers.is_empty() {
        return (0, u64::MAX);
    }
    let overhang = if long_reads {
        let (lead, trail) = soft_clip_ends(record);
        (lead > 0, trail > 0)
    } else {
        (false, false)
    };
    primer_end_mask(primers, span, overhang)
}

/// Whether bases at `pos` of `record` (spanning `span`) lie in a primer or its overhang at its ends.
#[inline]
pub(crate) fn in_primer_end_rec(
    primers: &[(u64, u64)],
    record: &Record,
    span: (u64, u64),
    pos: u64,
    long_reads: bool,
) -> bool {
    !primers.is_empty()
        && in_primer_mask(primer_mask_for_record(primers, record, span, long_reads), pos)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    #[test]
    fn indel_neighbor_intervals_matches_dense_mask() {
        let cigar = CigarString(vec![
            Cigar::SoftClip(4),
            Cigar::Ins(2), // before any aligned base -> not internal
            Cigar::Match(10),
            Cigar::Ins(3),
            Cigar::Match(8),
            Cigar::Del(4),
            Cigar::Match(3),
            Cigar::Ins(1),
            Cigar::Match(7),
            Cigar::SoftClip(5),
        ]);
        let qlen: usize = cigar
            .iter()
            .filter_map(|op| match *op {
                Cigar::Match(n)
                | Cigar::Equal(n)
                | Cigar::Diff(n)
                | Cigar::Ins(n)
                | Cigar::SoftClip(n) => Some(n as usize),
                _ => None,
            })
            .sum();
        let mut rec = Record::new();
        rec.set(b"r", Some(&cigar), &vec![b'A'; qlen], &vec![30u8; qlen]);
        rec.set_pos(0);

        let sentinel = u16::MAX - 1;
        let mut dense = vec![0u16; qlen];
        mask_indel_neighbors(&rec, &mut dense, sentinel, LONG_SNV_INDEL_MARGIN);
        let intervals = indel_neighbor_intervals(&rec, LONG_SNV_INDEL_MARGIN);
        let in_intervals = |q: usize| {
            let q = q as u32;
            let i = intervals.partition_point(|&(lo, _)| lo <= q);
            i > 0 && q < intervals[i - 1].1
        };
        for (q, &val) in dense.iter().enumerate() {
            assert_eq!(in_intervals(q), val == sentinel, "mismatch at qpos={q}");
        }
    }

    #[test]
    fn primer_end_mask_catches_soft_clipped_overhangs_past_primers() {
        let primers = [(30u64, 55u64), (350u64, 375u64)];
        // Overhang read starting 3 bp left of 30..55 with 45 bp leading adapter soft-clip.
        let mut left_ov = Record::new();
        let left_cig = CigarString(vec![Cigar::SoftClip(45), Cigar::Match(380)]);
        left_ov.set(b"left_ov", Some(&left_cig), &vec![b'A'; 425], &vec![30u8; 425]);
        left_ov.set_pos(27);
        let mask_l = primer_mask_for_record(&primers, &left_ov, aligned_span(&left_ov), true);
        assert!(in_primer_mask(mask_l, 27));
        assert!(in_primer_mask(mask_l, 29));
        assert!(in_primer_mask(mask_l, 54));
        assert!(!in_primer_mask(mask_l, 55));

        // Overhang read ending 4 bp right of 350..375 with 48 bp trailing adapter soft-clip.
        let mut right_ov = Record::new();
        let right_cig = CigarString(vec![Cigar::Match(350), Cigar::SoftClip(48)]);
        right_ov.set(b"right_ov", Some(&right_cig), &vec![b'A'; 398], &vec![30u8; 398]);
        right_ov.set_pos(29);
        let mask_r = primer_mask_for_record(&primers, &right_ov, aligned_span(&right_ov), true);
        assert!(!in_primer_mask(mask_r, 349));
        assert!(in_primer_mask(mask_r, 350));
        assert!(in_primer_mask(mask_r, 376));

        // Interior read running through 350..375 into 450 is template there (not masked).
        let mut interior = Record::new();
        let int_cig = CigarString(vec![Cigar::Match(250)]);
        interior.set(b"int", Some(&int_cig), &vec![b'A'; 250], &vec![30u8; 250]);
        interior.set_pos(200);
        let mask_i = primer_mask_for_record(&primers, &interior, aligned_span(&interior), true);
        assert!(!in_primer_mask(mask_i, 360));
    }

    #[test]
    fn trimmed_primer_read_skips_overhang_slack_for_nearby_pool_primer() {
        // Two pools with adjacent primers only 10 bp apart (within LONG_READ_OVERHANG_SLACK = 25).
        let primers = [(30u64, 55u64), (65u64, 90u64), (320u64, 345u64), (355u64, 380u64)];
        // A primer-trimmed read starts right at 55 (or 58, within PRIMER_SLACK = 5) and ends at 355
        // even with >=10 bp soft-clipped adapter sequence. Slack must NOT mask (65, 90) or (320, 345).
        for start_pos in [55i64, 58i64] {
            let match_len = (355 - start_pos) as u32;
            let qlen = 45 + match_len as usize + 45;
            let mut clipped = Record::new();
            let cig = CigarString(vec![
                Cigar::SoftClip(45),
                Cigar::Match(match_len),
                Cigar::SoftClip(45),
            ]);
            clipped.set(b"clipped", Some(&cig), &vec![b'A'; qlen], &vec![30u8; qlen]);
            clipped.set_pos(start_pos);
            let mask = primer_mask_for_record(&primers, &clipped, aligned_span(&clipped), true);
            assert_eq!(mask, (0, u64::MAX));
            assert!(!in_primer_mask(mask, start_pos as u64));
            assert!(!in_primer_mask(mask, 70));
            assert!(!in_primer_mask(mask, 330));
            assert!(!in_primer_mask(mask, 354));
        }

        // Unclipped overhang read starting 10 bp before primer (30, 55) still gets masked through 55.
        let mut unclipped = Record::new();
        let uc_cig = CigarString(vec![Cigar::SoftClip(45), Cigar::Match(250)]);
        unclipped.set(b"unclipped", Some(&uc_cig), &vec![b'A'; 295], &vec![30u8; 295]);
        unclipped.set_pos(20);
        let uc_mask = primer_mask_for_record(&primers, &unclipped, aligned_span(&unclipped), true);
        assert!(in_primer_mask(uc_mask, 20));
        assert!(in_primer_mask(uc_mask, 54));
        assert!(!in_primer_mask(uc_mask, 55));
        // Short reads keep the 5-base slack: 10 bases outside the primer is template.
        let sr_mask = primer_mask_for_record(&primers, &unclipped, aligned_span(&unclipped), false);
        assert_eq!(sr_mask.0, 0);
    }
}
