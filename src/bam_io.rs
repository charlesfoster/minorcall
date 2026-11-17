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

/// Long reads: aligned bases this close to the split of a split read are not used.
pub(crate) const JUNCTION_MARGIN: usize = 30;
/// A clip at least this long is where the rest of a split read went.
const JUNCTION_MIN_CLIP: u32 = 10;

/// Whether read offset `qpos` lies within [`JUNCTION_MARGIN`] bases of the
/// point where a split read (one with a supplementary alignment) leaves this
/// alignment. The read is two or more molecules joined (a chimera, or amplicons
/// chained end to end), and the bases beside the join are the ends of those
/// molecules: primer, adapter, or the start of the next one that the aligner
/// ran into. They show as clustered minor alleles in every read that is split
/// there. A read that is merely clipped (a trimmed primer or adapter) has no
/// supplementary alignment and loses nothing.
pub(crate) fn beside_junction(record: &Record, qpos: usize) -> bool {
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
    let (lead, lead_soft) = clip(&mut cigar.iter());
    let (trail, trail_soft) = clip(&mut cigar.iter().rev());
    ((lead >= JUNCTION_MIN_CLIP && qpos < lead_soft + JUNCTION_MARGIN)
        || (trail >= JUNCTION_MIN_CLIP && qpos + JUNCTION_MARGIN + trail_soft >= record.seq_len()))
        && record.aux(b"SA").is_ok()
}

/// [`beside_junction`] for every offset of one record, with the clips and the supplementary
/// alignment looked up once (for walks over all bases of a long read).
pub(crate) fn junction_test(record: &Record) -> impl Fn(usize) -> bool {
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
    let (lead, lead_soft) = clip(&mut cigar.iter());
    let (trail, trail_soft) = clip(&mut cigar.iter().rev());
    let split =
        (lead >= JUNCTION_MIN_CLIP || trail >= JUNCTION_MIN_CLIP) && record.aux(b"SA").is_ok();
    let len = record.seq_len();
    move |qpos| {
        split
            && ((lead >= JUNCTION_MIN_CLIP && qpos < lead_soft + JUNCTION_MARGIN)
                || (trail >= JUNCTION_MIN_CLIP && qpos + JUNCTION_MARGIN + trail_soft >= len))
    }
}

/// An alignment that starts or ends this close outside a primer still counts
/// as starting or ending in it (ragged ends, a base of adapter).
const PRIMER_SLACK: u64 = 5;

/// Whether the bases of `record` inside the primer interval `primer` are the
/// primer itself: the alignment starts or ends in the primer, so the read is a
/// copy of that amplicon's end. A read that runs through the interval from
/// outside (the neighbouring amplicon of a tiled scheme) is template there.
pub(crate) fn from_primer(record: &Record, primer: (u64, u64)) -> bool {
    let start = record.pos().max(0) as u64;
    let aligned: u64 = record
        .raw_cigar()
        .iter()
        .filter(|op| matches!(*op & 0xf, 0 | 2 | 3 | 7 | 8))
        .map(|op| u64::from(op >> 4))
        .sum();
    let end = start + aligned;
    (start + PRIMER_SLACK >= primer.0 && start < primer.1)
        || (end <= primer.1 + PRIMER_SLACK && end > primer.0)
}
