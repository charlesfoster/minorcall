//! Indel alleles: one insertion or deletion against the reference, its
//! left-aligned form, the stretch of reference it can slide over, and the
//! haplotype it makes.

use crate::reference::is_acgt;
use crate::stats::phred_error;
use rust_htslib::bam::record::Record;

#[derive(Clone, Debug, Eq, Hash, PartialEq, Ord, PartialOrd)]
pub struct Event {
    /// Zero-based interbase coordinate: insertion starts here; deletion
    /// consumes reference bases beginning here.
    pub start: usize,
    pub deleted: Vec<u8>,
    pub inserted: Vec<u8>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VcfAlleles {
    /// One-based VCF position.
    pub pos: usize,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
}

pub(crate) fn mapping_error(q: u8) -> f64 {
    if q == 0 {
        0.5
    } else {
        phred_error(q)
    }
}

impl Event {
    pub(crate) fn is_insertion(&self) -> bool {
        self.deleted.is_empty()
    }

    /// The inserted or deleted bases.
    pub(crate) fn bases(&self) -> &[u8] {
        if self.is_insertion() {
            &self.inserted
        } else {
            &self.deleted
        }
    }

    /// Exclusive end of the reference bases a deletion removes (the start for an insertion).
    pub(crate) fn end(&self) -> usize {
        self.start + self.deleted.len()
    }

    /// Exclusive end of the reference stretch this left-aligned event can occupy:
    /// every equivalent placement of it lies inside `[start, span_end)`.
    pub(crate) fn span_end(&self, reference: &[u8]) -> usize {
        let len = self.bases().len();
        let mut k = 0;
        if self.is_insertion() {
            while self.start + k < reference.len()
                && reference[self.start + k].eq_ignore_ascii_case(&self.inserted[k % len])
            {
                k += 1;
            }
            self.start + k
        } else {
            while self.start + len + k < reference.len()
                && reference[self.start + k].eq_ignore_ascii_case(&reference[self.start + len + k])
            {
                k += 1;
            }
            self.start + len + k
        }
    }

    /// Two events that can sit on one molecule: their reference stretches do not touch.
    pub(crate) fn compatible(&self, other: &Event) -> bool {
        self.end() < other.start || other.end() < self.start
    }
}

/// Like [`cigar_events`], also passing the event's query offset in `record`.
pub(crate) fn cigar_events_at(
    record: &Record,
    reference: &[u8],
    max_len: usize,
    too_long: &mut u64,
    emit: impl FnMut(Event, usize),
) {
    cigar_events_in(record, reference, max_len, None, too_long, emit);
}

pub(crate) fn cigar_events_in(
    record: &Record,
    reference: &[u8],
    max_len: usize,
    too_long_window: Option<std::ops::Range<usize>>,
    too_long: &mut u64,
    mut emit: impl FnMut(Event, usize),
) {
    let cigar = record.raw_cigar();
    let aligned = |op: u32| matches!(op & 0xf, 0 | 7 | 8);
    let mut sequence: Option<Vec<u8>> = None;
    let (mut ref_pos, mut query_pos) = (record.pos().max(0) as usize, 0usize);
    for (i, &op) in cigar.iter().enumerate() {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                ref_pos += len;
                query_pos += len;
            }
            1 | 2 => {
                let insertion = op & 0xf == 1;
                let flanked =
                    i > 0 && i + 1 < cigar.len() && aligned(cigar[i - 1]) && aligned(cigar[i + 1]);
                if flanked && len > max_len {
                    if too_long_window.as_ref().is_none_or(|w| w.contains(&ref_pos)) {
                        *too_long += 1;
                    }
                } else if flanked && insertion {
                    let bases = sequence.get_or_insert_with(|| record.seq().as_bytes());
                    if let Some(inserted) = bases.get(query_pos..query_pos + len) {
                        if inserted.iter().all(|&b| is_acgt(b)) && ref_pos <= reference.len() {
                            emit(
                                Event {
                                    start: ref_pos,
                                    deleted: vec![],
                                    inserted: inserted.to_ascii_uppercase(),
                                },
                                query_pos,
                            );
                        }
                    }
                } else if flanked {
                    if let Some(deleted) = reference.get(ref_pos..ref_pos + len) {
                        if deleted.iter().all(|&b| is_acgt(b)) {
                            emit(
                                Event {
                                    start: ref_pos,
                                    deleted: deleted.to_ascii_uppercase(),
                                    inserted: vec![],
                                },
                                query_pos,
                            );
                        }
                    }
                }
                if insertion {
                    query_pos += len;
                } else {
                    ref_pos += len;
                }
            }
            3 => ref_pos += len,
            4 => query_pos += len,
            _ => (),
        }
    }
}

/// The indels a read's CIGAR shows, each as written by the aligner (not
/// left-aligned), skipping any beside a clip or the read's end, with non-ACGT
/// bases, or longer than `max_len`; those too long are counted in `too_long`.
pub(crate) fn cigar_events(
    record: &Record,
    reference: &[u8],
    max_len: usize,
    too_long: &mut u64,
    mut emit: impl FnMut(Event),
) {
    cigar_events_at(record, reference, max_len, too_long, |e, _| emit(e));
}

/// The same event at its leftmost equivalent position. `None` when it is not a
/// pure insertion or deletion of the reference it names.
pub fn left_aligned(event: &Event, reference: &[u8]) -> Option<Event> {
    if event.deleted.is_empty() == event.inserted.is_empty() {
        return None;
    }
    let end = event.start.checked_add(event.deleted.len())?;
    if end > reference.len()
        || reference[event.start..end]
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .ne(event.deleted.iter().map(u8::to_ascii_uppercase))
    {
        return None;
    }
    let mut start = event.start;
    let (mut deleted, mut inserted) = (event.deleted.clone(), event.inserted.clone());
    while start > 0
        && deleted
            .last()
            .or(inserted.last())
            .copied()
            .map(|b| b.to_ascii_uppercase())
            == Some(reference[start - 1].to_ascii_uppercase())
    {
        let prev = reference[start - 1].to_ascii_uppercase();
        if !deleted.is_empty() {
            deleted.rotate_right(1);
            deleted[0] = prev;
        }
        if !inserted.is_empty() {
            inserted.rotate_right(1);
            inserted[0] = prev;
        }
        start -= 1;
    }
    Some(Event {
        start,
        deleted,
        inserted,
    })
}

/// VCF alleles of a left-aligned event, padded with the preceding base, or with
/// the following one when the event starts the contig.
pub fn vcf_alleles(event: &Event, reference: &[u8]) -> Option<VcfAlleles> {
    if event.start > 0 {
        let pad = reference[event.start - 1].to_ascii_uppercase();
        let mut r = vec![pad];
        r.extend(&event.deleted);
        let mut a = vec![pad];
        a.extend(&event.inserted);
        Some(VcfAlleles {
            pos: event.start,
            reference: r,
            alternate: a,
        })
    } else {
        let pad = reference.get(event.deleted.len())?.to_ascii_uppercase();
        let mut r = event.deleted.clone();
        r.push(pad);
        let mut a = event.inserted.clone();
        a.push(pad);
        Some(VcfAlleles {
            pos: 1,
            reference: r,
            alternate: a,
        })
    }
}

/// Left-align an event and spell it as VCF alleles.
pub fn normalize(event: &Event, reference: &[u8]) -> Option<VcfAlleles> {
    vcf_alleles(&left_aligned(event, reference)?, reference)
}

/// The sequence of reference `[lo, hi)` on a molecule carrying `events`
/// (sorted by start, mutually compatible, each starting at or after `lo`), and
/// the reference position of each of its bases (`u32::MAX` for inserted ones).
pub(crate) fn haplotype(
    reference: &[u8],
    lo: usize,
    hi: usize,
    events: &[&Event],
) -> (Vec<u8>, Vec<u32>) {
    let mut bases = Vec::with_capacity(hi - lo + 8);
    let mut positions = Vec::with_capacity(hi - lo + 8);
    let copy = |bases: &mut Vec<u8>, positions: &mut Vec<u32>, from: usize, to: usize| {
        bases.extend(reference[from..to].iter().map(u8::to_ascii_uppercase));
        positions.extend(from as u32..to as u32);
    };
    let mut at = lo;
    for event in events {
        if event.start < at || event.start > hi {
            continue;
        }
        copy(&mut bases, &mut positions, at, event.start);
        bases.extend(&event.inserted);
        positions.extend(std::iter::repeat_n(u32::MAX, event.inserted.len()));
        at = event.end().min(hi);
    }
    copy(&mut bases, &mut positions, at, hi);
    (bases, positions)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn insertion(start: usize, bases: &[u8]) -> Event {
        Event {
            start,
            deleted: vec![],
            inserted: bases.to_vec(),
        }
    }

    fn deletion(start: usize, bases: &[u8]) -> Event {
        Event {
            start,
            deleted: bases.to_vec(),
            inserted: vec![],
        }
    }

    #[test]
    fn left_normalizes_repeat_and_vcf_pads_at_contig_start() {
        let v = normalize(&insertion(2, b"A"), b"AAAA").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"A".to_vec(), b"AA".to_vec())
        );
        let v = normalize(&insertion(0, b"C"), b"ACGT").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"A".to_vec(), b"CA".to_vec())
        );
    }

    #[test]
    fn deletion_normalization_and_reference_validation() {
        let e = deletion(2, b"A");
        let v = normalize(&e, b"AAAA").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"AA".to_vec(), b"A".to_vec())
        );
        assert!(normalize(&e, b"CCCC").is_none());
        let v = normalize(&deletion(0, b"A"), b"ACGT").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"AC".to_vec(), b"C".to_vec())
        );
        let v = normalize(&insertion(4, b"AT"), b"ATATG").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"A".to_vec(), b"ATA".to_vec())
        );
    }

    #[test]
    fn span_covers_every_equivalent_placement_and_haplotypes_apply_events() {
        let reference = b"GCAAAATCTCTG";
        let a = left_aligned(&deletion(4, b"A"), reference).unwrap();
        assert_eq!((a.start, a.span_end(reference)), (2, 6));
        let ct = left_aligned(&insertion(11, b"CT"), reference).unwrap();
        assert_eq!((ct.start, ct.span_end(reference)), (6, 11));
        let novel = insertion(1, b"T");
        assert_eq!(novel.span_end(reference), 1);
        let (bases, positions) = haplotype(reference, 0, 12, &[&a, &ct]);
        assert_eq!(bases, b"GCAAATCTCTCTG");
        assert_eq!(positions[..7], [0, 1, 3, 4, 5, u32::MAX, u32::MAX]);
        assert_eq!(positions[7..], [6, 7, 8, 9, 10, 11]);
        assert_eq!(haplotype(reference, 1, 8, &[&novel, &a]).0, b"TCAAATC");
        assert!(a.compatible(&ct) && !a.compatible(&deletion(3, b"A")));
    }
}
