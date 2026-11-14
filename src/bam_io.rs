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
