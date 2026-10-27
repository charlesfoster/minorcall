//! Conservative short-indel primitives. Evidence comes from the pileup
//! anchor and LoFreq BI/BD plus ai/ad indel/alignment quality tags.

use rust_htslib::bam::record::{Aux, Record};

#[derive(Clone, Debug, Eq, Hash, PartialEq, Ord, PartialOrd)]
pub struct Event {
    /// Zero-based interbase coordinate: insertion starts here; deletion
    /// consumes reference bases beginning here.
    pub start: usize,
    pub deleted: Vec<u8>,
    pub inserted: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct Observation {
    pub event: Option<Event>,
    /// False when the event was scored from BI/BD and MAPQ alone; then
    /// `alignment_quality` is zero and carries no information.
    pub alignment_scored: bool,
    pub indel_quality: u8,
    pub alignment_quality: u8,
    pub mapping_quality: u8,
    pub error_probability: f64,
    pub reverse: bool,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Kind {
    Insertion,
    Deletion,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VcfAlleles {
    /// One-based VCF position.
    pub pos: usize,
    /// Zero-based interbase start after left normalization.
    pub normalized_start: usize,
    pub reference: Vec<u8>,
    pub alternate: Vec<u8>,
}

fn phred_error(q: u8) -> f64 {
    10f64.powf(-(q as f64) / 10.0)
}
fn mapping_error(q: u8) -> f64 {
    if q == 0 {
        0.5
    } else {
        phred_error(q)
    }
}
fn acgt(b: &u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// Read one phred+33 value from per-anchor tags at `qpos`. Missing or malformed
/// tags abstain. Validates the whole tag without copying it, because this runs
/// for every read at every pileup column.
fn indel_quality_at(r: &Record, tag: &[u8], qpos: usize) -> Option<u8> {
    let Aux::String(s) = r.aux(tag).ok()? else {
        return None;
    };
    let bytes = s.as_bytes();
    if bytes.len() != r.seq_len() || !bytes.iter().all(|b| (33..=126).contains(b)) {
        return None;
    }
    bytes.get(qpos).map(|b| b - 33)
}

/// Error probability for an eligible read at an indel anchor, whether or not
/// it carries an event. The BI/BD tag is required for the respective test.
pub fn baseline_error(r: &Record, qpos: usize, kind: Kind) -> Option<(u8, f64)> {
    if r.mapq() == 255 {
        return None;
    }
    let tag: &[u8] = match kind {
        Kind::Insertion => b"BI",
        Kind::Deletion => b"BD",
    };
    let q = indel_quality_at(r, tag, qpos)?;
    let p = 1.0 - (1.0 - phred_error(q)) * (1.0 - mapping_error(r.mapq()));
    Some((q, p.clamp(0.0, 1.0)))
}

/// Derive the CIGAR event after pileup column `ref_pos` from the read and
/// reference alone, without consulting any quality tag. `qpos` is the anchor
/// base before the event. Returns `None` when the event cannot be spelled as an
/// unambiguous ACGT allele.
pub fn event_at(
    r: &Record,
    reference: &[u8],
    ref_pos: usize,
    qpos: usize,
    indel: i32,
) -> Option<Event> {
    if indel == 0 || qpos >= r.seq_len() {
        return None;
    }
    let start = ref_pos.checked_add(1)?;
    if indel > 0 {
        let n = indel as usize;
        let sequence = r.seq().as_bytes();
        let seq = sequence.get(qpos.checked_add(1)?..qpos.checked_add(1)?.checked_add(n)?)?;
        if seq.is_empty() || !seq.iter().all(acgt) || start > reference.len() {
            return None;
        }
        Some(Event {
            start,
            deleted: vec![],
            inserted: seq.iter().map(u8::to_ascii_uppercase).collect(),
        })
    } else {
        let n = indel.unsigned_abs() as usize;
        let end = start.checked_add(n)?;
        let deleted = reference.get(start..end)?;
        if deleted.is_empty() || !deleted.iter().all(acgt) {
            return None;
        }
        Some(Event {
            start,
            deleted: deleted.iter().map(u8::to_ascii_uppercase).collect(),
            inserted: vec![],
        })
    }
}

/// Construct one pileup-alignment observation. `ref_pos` is the zero-based
/// pileup column, `qpos` its query anchor, and `indel` is pileup's signed
/// indel length (positive insertion, negative deletion, zero reference).
/// BI/BD and ai/ad are read at qpos, the base before the event. `ai/ad` encode
/// alignment uncertainty. Mapping, indel, and alignment errors are merged as
/// independent opportunities; base quality is not consulted. An event longer
/// than `max_aligned_event` whose ai/ad is Q0 was never scored by the
/// generator, so it abstains rather than counting as a certain error.
pub fn observe_alignment(
    r: &Record,
    reference: &[u8],
    ref_pos: usize,
    qpos: usize,
    indel: i32,
    max_aligned_event: usize,
) -> Option<Observation> {
    if indel == 0 || r.mapq() == 255 || qpos >= r.seq_len() {
        return None;
    }
    let (iq_tag, aq_tag) = if indel > 0 {
        (b"BI".as_slice(), b"ai".as_slice())
    } else {
        (b"BD".as_slice(), b"ad".as_slice())
    };
    let iq = indel_quality_at(r, iq_tag, qpos)?;
    let aq = indel_quality_at(r, aq_tag, qpos)?;
    if aq == 0 && indel.unsigned_abs() as usize > max_aligned_event {
        return None;
    }
    let event = event_at(r, reference, ref_pos, qpos, indel)?;
    let mapping_error = mapping_error(r.mapq());
    let error_probability =
        1.0 - (1.0 - phred_error(iq)) * (1.0 - mapping_error) * (1.0 - phred_error(aq));
    Some(Observation {
        event: Some(event),
        alignment_scored: true,
        indel_quality: iq,
        alignment_quality: aq,
        mapping_quality: r.mapq(),
        error_probability: error_probability.clamp(0.0, 1.0),
        reverse: r.is_reverse(),
    })
}

/// Like [`observe_alignment`] but without any ai/ad term: the error
/// probability combines only BI/BD and mapping quality. This is optimistic, so
/// callers must label the result as lacking alignment quality.
pub fn observe_without_alignment_quality(
    r: &Record,
    reference: &[u8],
    ref_pos: usize,
    qpos: usize,
    indel: i32,
) -> Option<Observation> {
    if indel == 0 || r.mapq() == 255 || qpos >= r.seq_len() {
        return None;
    }
    let iq_tag: &[u8] = if indel > 0 { b"BI" } else { b"BD" };
    let iq = indel_quality_at(r, iq_tag, qpos)?;
    let event = event_at(r, reference, ref_pos, qpos, indel)?;
    let error_probability = 1.0 - (1.0 - phred_error(iq)) * (1.0 - mapping_error(r.mapq()));
    Some(Observation {
        event: Some(event),
        alignment_scored: false,
        indel_quality: iq,
        alignment_quality: 0,
        mapping_quality: r.mapq(),
        error_probability: error_probability.clamp(0.0, 1.0),
        reverse: r.is_reverse(),
    })
}

/// Canonicalize an insertion/deletion and create VCF padded alleles. Left
/// rotation is performed against the reference; position zero is represented
/// with the following base as padding, as required when no preceding base exists.
pub fn normalize(event: &Event, reference: &[u8]) -> Option<VcfAlleles> {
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
    if start > 0 {
        let pad = reference[start - 1].to_ascii_uppercase();
        let mut r = vec![pad];
        r.extend(deleted);
        let mut a = vec![pad];
        a.extend(inserted);
        Some(VcfAlleles {
            pos: start,
            normalized_start: start,
            reference: r,
            alternate: a,
        })
    } else {
        let pad = reference
            .get(start.checked_add(deleted.len())?)?
            .to_ascii_uppercase();
        let mut r = deleted;
        r.push(pad);
        let mut a = inserted;
        a.push(pad);
        Some(VcfAlleles {
            pos: 1,
            normalized_start: 0,
            reference: r,
            alternate: a,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn left_normalizes_repeat_and_vcf_pads_at_contig_start() {
        let e = Event {
            start: 2,
            deleted: vec![],
            inserted: b"A".to_vec(),
        };
        let v = normalize(&e, b"AAAA").unwrap();
        assert_eq!(v.pos, 1);
        assert_eq!(v.reference, b"A");
        assert_eq!(v.alternate, b"AA");
        let e = Event {
            start: 0,
            deleted: vec![],
            inserted: b"C".to_vec(),
        };
        let v = normalize(&e, b"ACGT").unwrap();
        assert_eq!(v.pos, 1);
        assert_eq!(v.reference, b"A");
        assert_eq!(v.alternate, b"CA");
    }
    #[test]
    fn deletion_normalization_and_reference_validation() {
        let e = Event {
            start: 2,
            deleted: b"A".to_vec(),
            inserted: vec![],
        };
        let v = normalize(&e, b"AAAA").unwrap();
        assert_eq!(v.pos, 1);
        assert_eq!(v.reference, b"AA");
        assert_eq!(v.alternate, b"A");
        assert!(normalize(&e, b"CCCC").is_none());
        let at_start = Event {
            start: 0,
            deleted: b"A".to_vec(),
            inserted: vec![],
        };
        let v = normalize(&at_start, b"ACGT").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"AC".to_vec(), b"C".to_vec())
        );
        let tandem = Event {
            start: 4,
            deleted: vec![],
            inserted: b"AT".to_vec(),
        };
        let v = normalize(&tandem, b"ATATG").unwrap();
        assert_eq!(
            (v.pos, v.reference, v.alternate),
            (1, b"A".to_vec(), b"ATA".to_vec())
        );
    }

    #[test]
    fn anchor_tags_required_and_error_terms_are_combined() {
        let mut r = Record::new();
        use rust_htslib::bam::record::{Cigar, CigarString};
        let cigar = CigarString(vec![Cigar::Match(1), Cigar::Ins(1)]);
        r.set(b"read", Some(&cigar), b"AC", &[40, 40]);
        r.set_mapq(30);
        r.push_aux(b"BI", Aux::String("I!")).unwrap();
        r.push_aux(b"ai", Aux::String("I!")).unwrap();
        let o = observe_alignment(&r, b"ACGT", 0, 0, 1, 16).unwrap();
        assert_eq!(o.event.unwrap().inserted, b"C");
        assert!((o.error_probability - (1.0 - 0.9999 * 0.999 * 0.9999)).abs() < 1e-9);
        r.set_mapq(0);
        let o = observe_alignment(&r, b"ACGT", 0, 0, 1, 16).unwrap();
        assert!((o.error_probability - (1.0 - 0.9999 * 0.5 * 0.9999)).abs() < 1e-9);
        r.remove_aux(b"ai").unwrap();
        assert!(observe_alignment(&r, b"ACGT", 0, 0, 1, 16).is_none());
    }
}
