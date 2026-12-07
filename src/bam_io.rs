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

/// Whether bases at `pos` of a read spanning `span` lie in a primer at its ends.
#[inline]
pub(crate) fn in_primer_end(primers: &[(u64, u64)], span: (u64, u64), pos: u64) -> bool {
    !primers.is_empty()
        && crate::reference::interval_in(primers, pos)
            .is_some_and(|primer| from_primer_span(span, primer))
}

#[inline]
pub(crate) fn from_primer_span((start, end): (u64, u64), primer: (u64, u64)) -> bool {
    (start + PRIMER_SLACK >= primer.0 && start < primer.1)
        || (end <= primer.1 + PRIMER_SLACK && end > primer.0)
}

/// Whether the bases of `record` inside the primer interval `primer` are the
/// primer itself: the alignment starts or ends in the primer, so the read is a
/// copy of that amplicon's end. A read that runs through the interval from
/// outside (the neighbouring amplicon of a tiled scheme) is template there.
pub(crate) fn from_primer(record: &Record, primer: (u64, u64)) -> bool {
    from_primer_span(aligned_span(record), primer)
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
}
