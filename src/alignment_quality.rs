//! Native base and indel alignment qualities for BAM records.
//!
//! This is an independent Rust implementation of the banded glocal
//! forward/backward model and event-posterior construction described by
//! LoFreq 2.1.5 (`kprobaln_ext.c` and `bam_md_ext.c`). The state transition
//! parameters are LoFreq's Illumina defaults. No LoFreq executable or C source
//! is linked. The generated `lb`, `ai`, and `ad` tags are Phred+33 strings in
//! BAM query order; indel qualities are stored at the query base before the
//! CIGAR event. BI/BD are separate sequencing-error qualities.

use anyhow::{bail, Result};
use rust_htslib::bam::record::{Aux, Cigar, Record};

// The upstream HMM stores these parameters and the base-error lookup as f32.
const OPEN: f64 = 0.00001_f32 as f64;
const EXTEND: f64 = 0.4_f32 as f64;
const INSERT_EMISSION: f64 = 0.25;
const MISMATCH_EMISSION: f64 = 0.33333333333;
const INITIAL_BAND: usize = 7;
/// Longest CIGAR event for which LoFreq computes `ai`/`ad`. Selecting it with
/// `--max-aligned-event 16` reproduces LoFreq's tags.
pub const LOFREQ_MAX_EVENT: usize = 16;
/// Default longest event scored. On simulated reads the quality of true gaps up
/// to 50 bp matches that of 8-16 bp gaps and mis-placed gaps score Q0
/// (docs/dev_validation.md), so the default covers everything callable.
pub const DEFAULT_MAX_EVENT: usize = 50;
const MAX_PHRED: u8 = 93;

/// Effects of processing one alignment. A skipped read keeps its original
/// tags; a caller must not interpret absent tags as high confidence.
#[derive(Clone, Copy, Debug, Default)]
pub struct AnnotationSummary {
    pub lb_added: bool,
    pub ai_added: bool,
    pub ad_added: bool,
    pub unsupported_events: u64,
    pub skipped_missing_base_qualities: bool,
    pub skipped_unresolved_alignment: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct Cell {
    matched: f64,
    inserted: f64,
    deleted: f64,
}

impl Cell {
    fn scale(&mut self, factor: f64) {
        self.matched *= factor;
        self.inserted *= factor;
        self.deleted *= factor;
    }
}

struct Posterior {
    rows: Vec<Vec<Cell>>,
    band: usize,
    ref_len: usize,
    states: Vec<Option<(usize, bool)>>,
    state_quality: Vec<u8>,
}

impl Posterior {
    fn cell(&self, query: usize, reference: usize) -> Cell {
        self.rows
            .get(query)
            .and_then(|row| band_index(query, reference, self.band, row.len()).map(|i| row[i]))
            .unwrap_or_default()
    }
}

fn band_index(query: usize, reference: usize, band: usize, width: usize) -> Option<usize> {
    let start = query.saturating_sub(band);
    let column = reference as isize - start as isize + 1;
    (column >= 0 && (column as usize) < width).then_some(column as usize)
}

fn at(rows: &[Vec<Cell>], query: usize, reference: usize, band: usize) -> Cell {
    rows.get(query)
        .and_then(|row| band_index(query, reference, band, row.len()).map(|i| row[i]))
        .unwrap_or_default()
}

fn residue(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn emission(reference: u8, query: u8, error: f64) -> f64 {
    if reference > 3 || query > 3 {
        1.0
    } else if reference == query {
        1.0 - error
    } else {
        error * MISMATCH_EMISSION
    }
}

/// Forward/backward posterior under a glocal model. Rows are scaled separately
/// to keep long-read products representable; only the diagonal band is stored.
fn glocal(
    reference: &[u8],
    query: &[u8],
    qualities: &[u8],
    requested_band: usize,
) -> Option<Posterior> {
    let (lr, lq) = (reference.len(), query.len());
    if lr == 0 || lq == 0 || lq != qualities.len() {
        return None;
    }
    let band = requested_band.min(lr.max(lq)).max(lr.abs_diff(lq));
    let width = 2 * band + 3;
    let cells = (lq + 1).checked_mul(width)?;
    // A malformed CIGAR or very long read must not allocate unbounded HMM
    // state. The caller reports unresolved alignment evidence in that case.
    if cells > 500_000 {
        return None;
    }
    let mut forward = vec![vec![Cell::default(); width]; lq + 1];
    let mut backward = vec![vec![Cell::default(); width]; lq + 1];
    let mut scale = vec![0.0; lq + 2];
    let error: Vec<f64> = qualities
        .iter()
        .map(|&q| (10f64.powf(-(q as f64) / 10.0) as f32) as f64)
        .collect();
    let reference: Vec<u8> = reference.iter().map(|&b| residue(b)).collect();
    let query: Vec<u8> = query.iter().map(|&b| residue(b)).collect();
    let stop = 1.0 / (2 * lq + 2) as f64;
    let start_match = (1.0 - OPEN) / lr as f64;
    let start_insert = OPEN / lr as f64;
    let mm = (1.0 - 2.0 * OPEN) * (1.0 - stop);
    let mi = OPEN * (1.0 - stop);
    let md = mi;
    let im = (1.0 - EXTEND) * (1.0 - stop);
    let ii = EXTEND * (1.0 - stop);
    let dm = 1.0 - EXTEND;
    let dd = EXTEND;
    scale[0] = 1.0;

    let first_end = lr.min(band + 1);
    let mut first_sum = 0.0;
    for k in 1..=first_end {
        let idx = band_index(1, k, band, width)?;
        let value = Cell {
            matched: emission(reference[k - 1], query[0], error[0]) * start_match,
            inserted: INSERT_EMISSION * start_insert,
            deleted: 0.0,
        };
        first_sum += value.matched + value.inserted;
        forward[1][idx] = value;
    }
    if !(first_sum > 0.0 && first_sum.is_finite()) {
        return None;
    }
    scale[1] = first_sum;
    for cell in &mut forward[1] {
        cell.scale(1.0 / first_sum);
    }

    for i in 2..=lq {
        let beg = 1.max(i.saturating_sub(band));
        let end = lr.min(i.saturating_add(band));
        if beg > end {
            return None;
        }
        let mut sum = 0.0;
        for k in beg..=end {
            let diagonal = at(&forward, i - 1, k - 1, band);
            let up = at(&forward, i - 1, k, band);
            let left = at(&forward, i, k - 1, band);
            let value = Cell {
                matched: emission(reference[k - 1], query[i - 1], error[i - 1])
                    * (mm * diagonal.matched + im * diagonal.inserted + dm * diagonal.deleted),
                inserted: INSERT_EMISSION * (mi * up.matched + ii * up.inserted),
                deleted: md * left.matched + dd * left.deleted,
            };
            sum += value.matched + value.inserted + value.deleted;
            let idx = band_index(i, k, band, width)?;
            forward[i][idx] = value;
        }
        if !(sum > 0.0 && sum.is_finite()) {
            return None;
        }
        scale[i] = sum;
        for cell in &mut forward[i] {
            cell.scale(1.0 / sum);
        }
    }
    let mut end_sum = 0.0;
    for k in 1..=lr {
        let cell = at(&forward, lq, k, band);
        end_sum += (cell.matched + cell.inserted) * stop;
    }
    if !(end_sum > 0.0 && end_sum.is_finite()) {
        return None;
    }
    scale[lq + 1] = end_sum;

    for k in 1..=lr {
        if let Some(idx) = band_index(lq, k, band, width) {
            backward[lq][idx] = Cell {
                matched: stop / scale[lq] / end_sum,
                inserted: stop / scale[lq] / end_sum,
                deleted: 0.0,
            };
        }
    }
    for i in (1..lq).rev() {
        let beg = 1.max(i.saturating_sub(band));
        let end = lr.min(i.saturating_add(band));
        for k in (beg..=end).rev() {
            let diagonal = at(&backward, i + 1, k + 1, band);
            let up = at(&backward, i + 1, k, band);
            let right = at(&backward, i, k + 1, band);
            let matched_next = if k >= lr {
                0.0
            } else {
                emission(reference[k], query[i], error[i]) * diagonal.matched
            };
            let value = Cell {
                matched: matched_next * mm
                    + INSERT_EMISSION * mi * up.inserted
                    + md * right.deleted,
                inserted: matched_next * im + INSERT_EMISSION * ii * up.inserted,
                deleted: if i > 1 {
                    matched_next * dm + dd * right.deleted
                } else {
                    0.0
                },
            };
            let idx = band_index(i, k, band, width)?;
            backward[i][idx] = value;
        }
        for cell in &mut backward[i] {
            cell.scale(1.0 / scale[i]);
        }
    }

    let mut posterior = vec![vec![Cell::default(); width]; lq + 1];
    let mut states = vec![None; lq];
    let mut state_quality = vec![0; lq];
    for i in 1..=lq {
        let beg = 1.max(i.saturating_sub(band));
        let end = lr.min(i.saturating_add(band));
        let mut sum = 0.0;
        let mut best = 0.0;
        for k in beg..=end {
            let idx = band_index(i, k, band, width)?;
            let f = forward[i][idx];
            let b = backward[i][idx];
            let m = f.matched * b.matched;
            let ins = f.inserted * b.inserted;
            let del = f.deleted * b.deleted;
            posterior[i][idx] = Cell {
                matched: m * scale[i],
                inserted: ins * scale[i],
                deleted: del * scale[i],
            };
            sum += m + ins;
            if m > best {
                best = m;
                states[i - 1] = Some((k - 1, false));
            }
            if ins > best {
                best = ins;
                states[i - 1] = Some((k - 1, true));
            }
        }
        if !(sum > 0.0 && sum.is_finite()) {
            return None;
        }
        let confidence = (best / sum).clamp(0.0, 1.0);
        let error_prob = (1.0 - confidence).max(f64::MIN_POSITIVE);
        state_quality[i - 1] =
            ((-4.343 * error_prob.ln() + 0.499).floor() as i32).clamp(0, 99) as u8;
    }
    Some(Posterior {
        rows: posterior,
        band,
        ref_len: lr,
        states,
        state_quality,
    })
}

struct Window {
    start: usize,
    end: usize,
    band: usize,
}

/// Select the same local reference span around the aligned match blocks used
/// by LoFreq's extended realignment code. The returned interval is bounded by
/// the supplied contig and includes soft-clipped query ends when possible.
fn window(record: &Record, reference_len: usize) -> Option<Window> {
    if record.pos() < 0 {
        return None;
    }
    let mut x = record.pos() as usize;
    let mut y = 0usize;
    let (mut first_x, mut first_y, mut last_x, mut last_y) = (None, None, 0, 0);
    for op in &record.cigar() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                first_x.get_or_insert(x);
                first_y.get_or_insert(y);
                x = x.checked_add(n as usize)?;
                y = y.checked_add(n as usize)?;
                last_x = x;
                last_y = y;
            }
            Cigar::Ins(n) | Cigar::SoftClip(n) => y = y.checked_add(n as usize)?,
            Cigar::Del(n) | Cigar::RefSkip(n) => x = x.checked_add(n as usize)?,
            Cigar::HardClip(_) | Cigar::Pad(_) => (),
        }
    }
    let (first_x, first_y) = (first_x?, first_y?);
    if y != record.seq_len() || last_x > reference_len {
        return None;
    }
    let mut band = INITIAL_BAND;
    let difference = (last_x - first_x).abs_diff(last_y - first_y);
    if difference > band {
        band = difference + 3;
    }
    let mut start = first_x.saturating_sub(first_y + band / 2);
    let mut end = last_x
        .saturating_add(record.seq_len() - last_y + band / 2)
        .min(reference_len);
    if end <= start {
        return None;
    }
    let extra = (end - start).saturating_sub(record.seq_len());
    if extra > band {
        let shift = (extra - band) / 2;
        start += shift;
        end -= shift;
    }
    (end > start).then_some(Window { start, end, band })
}

/// A copy of `record` without the soft-clipped query bases that hang off either
/// end of the contig, with the number of bases removed from each end.
///
/// The extended BAQ model aligns soft-clipped ends too. A clip that overhangs
/// the contig (a read running into a UTR the reference record lacks) has no
/// reference to align to, so the model cannot place the read and gives every
/// aligned base a quality of zero. Returns `None` when nothing overhangs.
pub fn trim_overhang(record: &Record, reference_len: usize) -> Option<(Record, usize, usize)> {
    let cigar = record.cigar();
    let ops: Vec<Cigar> = cigar
        .iter()
        .copied()
        .filter(|op| !matches!(op, Cigar::HardClip(_)))
        .collect();
    if ops.len() < 2 || record.pos() < 0 {
        return None;
    }
    let clip = |op: &Cigar| match *op {
        Cigar::SoftClip(n) => n as usize,
        _ => 0,
    };
    let (lead, trail) = (clip(&ops[0]), clip(&ops[ops.len() - 1]));
    let room_before = record.pos() as usize;
    let room_after = reference_len.saturating_sub(cigar.end_pos() as usize);
    let lead_trim = lead - lead.min(room_before);
    let trail_trim = trail - trail.min(room_after);
    if lead_trim == 0 && trail_trim == 0 {
        return None;
    }
    let mut trimmed_ops = ops.clone();
    let last = trimmed_ops.len() - 1;
    if lead_trim > 0 {
        trimmed_ops[0] = Cigar::SoftClip((lead - lead_trim) as u32);
    }
    if trail_trim > 0 {
        trimmed_ops[last] = Cigar::SoftClip((trail - trail_trim) as u32);
    }
    trimmed_ops.retain(|op| !matches!(op, Cigar::SoftClip(0)));
    let sequence = record.seq().as_bytes();
    let qualities = record.qual();
    let keep = lead_trim..sequence.len().checked_sub(trail_trim)?;
    let mut trimmed = Record::new();
    trimmed.set(
        record.qname(),
        Some(&rust_htslib::bam::record::CigarString(trimmed_ops)),
        &sequence[keep.clone()],
        &qualities[keep],
    );
    trimmed.set_tid(record.tid());
    trimmed.set_pos(record.pos());
    trimmed.set_flags(record.flags());
    trimmed.set_mapq(record.mapq());
    Some((trimmed, lead_trim, trail_trim))
}

fn pad_tag(tag: Vec<u8>, lead: usize, trail: usize, fill: impl Fn(usize) -> u8) -> Vec<u8> {
    let tail = lead + tag.len();
    let mut padded: Vec<u8> = (0..lead).map(&fill).collect();
    padded.extend(tag);
    padded.extend((0..trail).map(|i| fill(tail + i)));
    padded
}

/// Length of the longest CIGAR insertion or deletion on the record.
pub fn longest_event(record: &Record) -> usize {
    record
        .cigar()
        .iter()
        .map(|op| match *op {
            Cigar::Ins(n) | Cigar::Del(n) => n as usize,
            _ => 0,
        })
        .max()
        .unwrap_or(0)
}

fn tag_valid(record: &Record, tag: &[u8]) -> bool {
    matches!(record.aux(tag), Ok(Aux::String(s))
        if s.len() == record.seq_len() && s.as_bytes().iter().all(|b| (33..=126).contains(b)))
}

/// Whether a supported CIGAR event lacks a valid native/LoFreq ai or ad tag.
pub fn has_missing_event_tags(record: &Record, max_event: usize) -> bool {
    let mut query = 0usize;
    for op in &record.cigar() {
        match *op {
            Cigar::Ins(n) if n as usize <= max_event && query > 0 => {
                if !tag_valid(record, b"ai") {
                    return true;
                }
                query += n as usize;
            }
            Cigar::Ins(n)
            | Cigar::SoftClip(n)
            | Cigar::Match(n)
            | Cigar::Equal(n)
            | Cigar::Diff(n) => {
                query += n as usize;
            }
            Cigar::Del(n) if n as usize <= max_event && query > 0 => {
                if !tag_valid(record, b"ad") {
                    return true;
                }
            }
            Cigar::Del(_) | Cigar::RefSkip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => (),
        }
    }
    false
}

fn quality_char(error: f64) -> u8 {
    let phred = if !error.is_finite() || error >= 1.0 {
        0
    } else if error <= f64::EPSILON {
        MAX_PHRED
    } else {
        (-10.0 * error.log10()).floor().clamp(0.0, MAX_PHRED as f64) as u8
    };
    phred + 33
}

fn extended_baq(record: &Record, posterior: &Posterior, reference_start: usize) -> Vec<u8> {
    let mut qualities: Vec<u8> = record.qual().iter().map(|&q| q.min(MAX_PHRED)).collect();
    let mut x = record.pos() as usize;
    let mut y = 0usize;
    for op in &record.cigar() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                let len = n as usize;
                if len > 0 && y + len <= qualities.len() {
                    let mut left = vec![0u8; len];
                    let mut right = vec![0u8; len];
                    for offset in 0..len {
                        let qpos = y + offset;
                        let expected = x + offset - reference_start;
                        qualities[qpos] = if posterior.states[qpos] == Some((expected, false)) {
                            posterior.state_quality[qpos]
                        } else {
                            0
                        };
                        left[offset] =
                            qualities[qpos].max(if offset > 0 { left[offset - 1] } else { 0 });
                    }
                    for offset in (0..len).rev() {
                        right[offset] = qualities[y + offset].max(if offset + 1 < len {
                            right[offset + 1]
                        } else {
                            0
                        });
                    }
                    for offset in 0..len {
                        qualities[y + offset] = left[offset].min(right[offset]).min(MAX_PHRED);
                    }
                }
                x += len;
                y += len;
            }
            Cigar::Ins(n) | Cigar::SoftClip(n) => y += n as usize,
            Cigar::Del(n) | Cigar::RefSkip(n) => x += n as usize,
            Cigar::HardClip(_) | Cigar::Pad(_) => (),
        }
    }
    qualities.into_iter().map(|q| q + 33).collect()
}

/// Phred+33 'Q0' written at the anchor of an event the model does not score.
/// Q0 is an error probability of one, so it carries no confidence and a caller
/// can treat it as "not computed" for events beyond the generator limit.
const UNSCORED_ANCHOR: u8 = b'!';

fn event_tags(
    record: &Record,
    reference: &[u8],
    region: &Window,
    posterior: &Posterior,
    max_event: usize,
) -> (Option<Vec<u8>>, Option<Vec<u8>>, u64) {
    let mut insertion = vec![b'~'; record.seq_len()];
    let mut deletion = vec![b'~'; record.seq_len()];
    let read = record.seq().as_bytes();
    let mut x = record.pos() as usize;
    let mut y = 0usize;
    let (mut has_insertion, mut has_deletion, mut unsupported) = (false, false, 0u64);
    for op in &record.cigar() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                x += n as usize;
                y += n as usize;
            }
            Cigar::Ins(n) => {
                let n = n as usize;
                if n > max_event || y == 0 || y + n > read.len() {
                    unsupported += 1;
                    if y > 0 && y <= read.len() {
                        insertion[y - 1] = UNSCORED_ANCHOR;
                        has_insertion = true;
                    }
                    y += n;
                    continue;
                }
                has_insertion = true;
                let inserted = &read[y..y + n];
                let mut repeat = 0usize;
                while x + repeat < region.end
                    && reference[x + repeat].eq_ignore_ascii_case(&inserted[repeat % n])
                {
                    repeat += 1;
                }
                let mut support = 0.0;
                for shift in 0..=repeat {
                    let row = y + shift + 1;
                    if row > read.len() {
                        break;
                    }
                    let reference_index = x - region.start + shift;
                    support += posterior.cell(row, reference_index).inserted;
                }
                insertion[y - 1] = quality_char(1.0 - support.clamp(0.0, 1.0));
                y += n;
            }
            Cigar::Del(n) => {
                let n = n as usize;
                if n > max_event || y == 0 || x + n > reference.len() {
                    unsupported += 1;
                    if y > 0 && y <= read.len() {
                        deletion[y - 1] = UNSCORED_ANCHOR;
                        has_deletion = true;
                    }
                    x += n;
                    continue;
                }
                has_deletion = true;
                let deleted = &reference[x..x + n];
                let mut repeat = 0usize;
                while x + n + repeat < region.end
                    && reference[x + n + repeat].eq_ignore_ascii_case(&deleted[repeat % n])
                {
                    repeat += 1;
                }
                let mut support = 0.0;
                for shift in 0..=repeat {
                    let row = y + shift;
                    if row > read.len() {
                        break;
                    }
                    let reference_index = x - region.start + 1 + shift;
                    support += posterior.cell(row, reference_index).deleted;
                }
                deletion[y - 1] = quality_char(1.0 - support.clamp(0.0, 1.0));
                x += n;
            }
            Cigar::SoftClip(n) => y += n as usize,
            Cigar::RefSkip(n) => x += n as usize,
            Cigar::HardClip(_) | Cigar::Pad(_) => (),
        }
    }
    (
        // Anchors the model does not score hold Q0 rather than the '~' (Q93)
        // fill, so a mixed read never carries placeholder confidence.
        has_insertion.then_some(insertion),
        has_deletion.then_some(deletion),
        unsupported,
    )
}

fn put_tag(record: &mut Record, tag: &[u8], value: &[u8]) -> Result<()> {
    if record.aux(tag).is_ok() {
        record.remove_aux(tag)?;
    }
    let value = std::str::from_utf8(value)?;
    record.push_aux(tag, Aux::String(value))?;
    Ok(())
}

/// Compute missing alignment-quality tags in place. `redo` recomputes selected
/// tags. `include_lb` enables LoFreq-style extended BAQ; ai/ad are considered
/// whenever supported CIGAR events occur. Existing valid tags are preserved
/// unless `redo` is set. Events longer than `max_event` get Q0 at their anchor
/// while the read's other events keep their scores. Missing base qualities or
/// an unresolved HMM leave needed tags absent so a caller can abstain instead
/// of inventing confidence.
pub fn annotate_record(
    record: &mut Record,
    reference: &[u8],
    redo: bool,
    include_lb: bool,
    max_event: usize,
) -> Result<AnnotationSummary> {
    let mut summary = AnnotationSummary::default();
    if record.is_unmapped() || record.tid() < 0 || record.seq_len() == 0 {
        return Ok(summary);
    }
    if record.pos() < 0 || record.cigar().end_pos() as usize > reference.len() {
        bail!(
            "alignment lies outside reference for read {}",
            String::from_utf8_lossy(record.qname())
        );
    }
    let need_lb = include_lb && (redo || !tag_valid(record, b"lb"));
    let need_idaq = redo || has_missing_event_tags(record, max_event);
    if !need_lb && !need_idaq {
        return Ok(summary);
    }
    if record.qual().len() != record.seq_len() || record.qual().contains(&255) {
        summary.skipped_missing_base_qualities = true;
        return Ok(summary);
    }
    // Model the read without clipped bases that lie beyond the contig ends;
    // those bases keep their original qualities and carry no event tags.
    let trimmed = trim_overhang(record, reference.len());
    let (model, lead, trail) = match &trimmed {
        Some((copy, lead, trail)) => (copy, *lead, *trail),
        None => (&*record, 0, 0),
    };
    let Some(region) = window(model, reference.len()) else {
        summary.skipped_unresolved_alignment = true;
        return Ok(summary);
    };
    let query = model.seq().as_bytes();
    let Some(posterior) = glocal(
        &reference[region.start..region.end],
        &query,
        model.qual(),
        region.band,
    ) else {
        summary.skipped_unresolved_alignment = true;
        return Ok(summary);
    };
    debug_assert_eq!(posterior.ref_len, region.end - region.start);
    let lb = need_lb.then(|| {
        let original = record.qual();
        let lb = extended_baq(model, &posterior, region.start);
        pad_tag(lb, lead, trail, |i| original[i].min(MAX_PHRED) + 33)
    });
    let events = need_idaq.then(|| event_tags(model, reference, &region, &posterior, max_event));
    if let Some(lb) = lb {
        put_tag(record, b"lb", &lb)?;
        summary.lb_added = true;
    }
    if let Some((ai, ad, unsupported)) = events {
        summary.unsupported_events = unsupported;
        let pad = |tag: Option<Vec<u8>>| tag.map(|t| pad_tag(t, lead, trail, |_| b'~'));
        let (ai, ad) = (pad(ai), pad(ad));
        if let Some(ai) = ai {
            if redo || !tag_valid(record, b"ai") {
                put_tag(record, b"ai", &ai)?;
                summary.ai_added = true;
            }
        } else if redo && record.aux(b"ai").is_ok() {
            record.remove_aux(b"ai")?;
        }
        if let Some(ad) = ad {
            if redo || !tag_valid(record, b"ad") {
                put_tag(record, b"ad", &ad)?;
                summary.ad_added = true;
            }
        } else if redo && record.aux(b"ad").is_ok() {
            record.remove_aux(b"ad")?;
        }
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    use rust_htslib::bam::{self, Read};

    fn read(cigar: Vec<Cigar>, sequence: &[u8], reverse: bool) -> Record {
        let mut r = Record::new();
        r.set(
            b"r",
            Some(&CigarString(cigar)),
            sequence,
            &vec![40; sequence.len()],
        );
        r.set_tid(0);
        r.set_pos(0);
        r.set_mapq(60);
        if reverse {
            r.set_reverse();
        }
        r
    }

    #[test]
    fn tags_query_anchor_on_both_strands() -> Result<()> {
        let reference = b"ACGTACGTACGTACGTACGT";
        for reverse in [false, true] {
            let mut ins = read(
                vec![Cigar::Match(5), Cigar::Ins(1), Cigar::Match(5)],
                b"ACGTATCGTAC",
                reverse,
            );
            let summary = annotate_record(&mut ins, reference, false, true, LOFREQ_MAX_EVENT)?;
            assert!(summary.lb_added && summary.ai_added && !summary.ad_added);
            let Aux::String(ai) = ins.aux(b"ai")? else {
                panic!("string tag")
            };
            assert_eq!(ai.len(), ins.seq_len());
            assert_ne!(ai.as_bytes()[4], b'~');
            let mut del = read(
                vec![Cigar::Match(5), Cigar::Del(1), Cigar::Match(5)],
                b"ACGTAGTACG",
                reverse,
            );
            let summary = annotate_record(&mut del, reference, false, true, LOFREQ_MAX_EVENT)?;
            assert!(summary.lb_added && summary.ad_added && !summary.ai_added);
            let Aux::String(ad) = del.aux(b"ad")? else {
                panic!("string tag")
            };
            assert_eq!(ad.len(), del.seq_len());
            assert_ne!(ad.as_bytes()[4], b'~');
        }
        Ok(())
    }

    const CDS: &[u8] = b"ATGAATCCAAACCAAAAGATAATAACCATTGGTTCGGTCTGCATGACAATTGGAATGGCTAACTTAATATTAC";

    fn lb_of(record: &Record) -> Vec<u8> {
        let Aux::String(lb) = record.aux(b"lb").expect("lb tag") else {
            panic!("string tag")
        };
        lb.as_bytes().to_vec()
    }

    #[test]
    fn clip_beyond_contig_start_does_not_zero_the_read() -> Result<()> {
        // 12 bases of UTR missing from the reference precede the CDS.
        let mut sequence = b"GAGCAAAAGCAG".to_vec();
        sequence.extend_from_slice(&CDS[..50]);
        let mut r = read(
            vec![Cigar::SoftClip(12), Cigar::Match(50)],
            &sequence,
            false,
        );
        let summary = annotate_record(&mut r, CDS, false, true, LOFREQ_MAX_EVENT)?;
        assert!(summary.lb_added);
        let lb = lb_of(&r);
        assert_eq!(lb.len(), sequence.len());
        // Clipped bases keep their base qualities; aligned bases stay confident.
        assert!(lb[..12].iter().all(|&q| q == 40 + 33));
        assert!(lb[12..].iter().all(|&q| q >= 30 + 33), "{lb:?}");
        Ok(())
    }

    #[test]
    fn clip_beyond_contig_end_does_not_zero_the_read() -> Result<()> {
        let tail = &CDS[CDS.len() - 40..];
        let mut sequence = tail.to_vec();
        sequence.extend_from_slice(b"TTTGGCCAAT");
        let mut r = read(
            vec![Cigar::Match(40), Cigar::SoftClip(10)],
            &sequence,
            false,
        );
        r.set_pos((CDS.len() - 40) as i64);
        annotate_record(&mut r, CDS, false, true, LOFREQ_MAX_EVENT)?;
        let lb = lb_of(&r);
        assert_eq!(lb.len(), sequence.len());
        assert!(lb[..40].iter().all(|&q| q >= 30 + 33), "{lb:?}");
        assert!(lb[40..].iter().all(|&q| q == 40 + 33));
        Ok(())
    }

    #[test]
    fn trim_overhang_only_removes_what_hangs_off_the_contig() {
        let sequence = vec![b'A'; 30];
        let mut r = read(
            vec![Cigar::SoftClip(10), Cigar::Match(20)],
            &sequence,
            false,
        );
        // Fully inside the contig: nothing to remove.
        r.set_pos(10);
        assert!(trim_overhang(&r, 100).is_none());
        // Four of the ten clipped bases lie before the contig start.
        r.set_pos(6);
        let (copy, lead, trail) = trim_overhang(&r, 100).expect("overhang");
        assert_eq!((lead, trail), (4, 0));
        assert_eq!(copy.seq_len(), 26);
        assert_eq!(copy.cigar().to_string(), "6S20M");
        assert_eq!(copy.pos(), 6);
    }

    #[test]
    fn missing_quality_and_existing_tags() -> Result<()> {
        let reference = b"ACGTACGTACGTACGTACGT";
        let mut r = read(
            vec![Cigar::Match(5), Cigar::Ins(1), Cigar::Match(5)],
            b"ACGTATCGTAC",
            false,
        );
        r.push_aux(b"ai", Aux::String("IIIIIIIIIII"))?;
        let summary = annotate_record(&mut r, reference, false, false, LOFREQ_MAX_EVENT)?;
        assert!(!summary.ai_added);
        let Aux::String(ai) = r.aux(b"ai")? else {
            panic!("string tag")
        };
        assert_eq!(ai, "IIIIIIIIIII");
        let mut no_q = Record::new();
        no_q.set(
            b"r",
            Some(&CigarString(vec![
                Cigar::Match(5),
                Cigar::Ins(1),
                Cigar::Match(5),
            ])),
            b"ACGTATCGTAC",
            &[255; 11],
        );
        no_q.set_tid(0);
        no_q.set_pos(0);
        no_q.set_mapq(60);
        let summary = annotate_record(&mut no_q, reference, false, false, LOFREQ_MAX_EVENT)?;
        assert!(summary.skipped_missing_base_qualities);
        assert!(no_q.aux(b"ai").is_err());
        Ok(())
    }

    /// Deterministic non-repetitive reference so events are unambiguous.
    fn unique_reference(len: usize) -> Vec<u8> {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn long_events_get_q0_anchors_and_short_events_keep_their_scores() -> Result<()> {
        let reference = unique_reference(120);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // 25M 17I 25M 1I 25M: the anchors are query indexes 24 and 66.
        let mut sequence = reference[0..25].to_vec();
        sequence.extend(b"GATTACAGATTACAGAT");
        sequence.extend(&reference[25..50]);
        sequence.push(other(reference[50]));
        sequence.extend(&reference[50..75]);
        let cigar = vec![
            Cigar::Match(25),
            Cigar::Ins(17),
            Cigar::Match(25),
            Cigar::Ins(1),
            Cigar::Match(25),
        ];
        let mut insertion = read(cigar.clone(), &sequence, false);
        let summary = annotate_record(&mut insertion, &reference, false, true, LOFREQ_MAX_EVENT)?;
        assert_eq!(summary.unsupported_events, 1);
        assert!(summary.ai_added);
        let Aux::String(ai) = insertion.aux(b"ai")? else {
            panic!("string tag")
        };
        let ai = ai.as_bytes().to_vec();
        // The unscored anchor holds Q0; the short event keeps a real score;
        // nothing carries the '~' (Q93) placeholder.
        assert_eq!(ai[24], b'!');
        assert!(ai[66] > b'!' && ai[66] != b'~', "{}", ai[66] as char);

        // The same read with a higher limit scores the long event.
        let mut raised = read(cigar, &sequence, false);
        let summary = annotate_record(&mut raised, &reference, false, true, 20)?;
        assert_eq!(summary.unsupported_events, 0);
        let Aux::String(ai) = raised.aux(b"ai")? else {
            panic!("string tag")
        };
        assert!(ai.as_bytes()[24] > b'!');

        // Redo replaces a stale tag rather than keeping it.
        insertion.remove_aux(b"ai")?;
        insertion.push_aux(b"ai", Aux::String(&"I".repeat(sequence.len())))?;
        annotate_record(&mut insertion, &reference, true, false, LOFREQ_MAX_EVENT)?;
        let Aux::String(ai) = insertion.aux(b"ai")? else {
            panic!("string tag")
        };
        assert_eq!(ai.as_bytes()[24], b'!');

        // 25M 17D 25M 1D 25M: anchors at query indexes 24 and 49.
        let mut kept = reference[0..25].to_vec();
        kept.extend(&reference[42..67]);
        kept.extend(&reference[68..93]);
        let mut deletion = read(
            vec![
                Cigar::Match(25),
                Cigar::Del(17),
                Cigar::Match(25),
                Cigar::Del(1),
                Cigar::Match(25),
            ],
            &kept,
            false,
        );
        let summary = annotate_record(&mut deletion, &reference, false, false, LOFREQ_MAX_EVENT)?;
        assert_eq!(summary.unsupported_events, 1);
        assert!(summary.ad_added);
        let Aux::String(ad) = deletion.aux(b"ad")? else {
            panic!("string tag")
        };
        assert_eq!(ad.as_bytes()[24], b'!');
        assert!(ad.as_bytes()[49] > b'!' && ad.as_bytes()[49] != b'~');
        Ok(())
    }

    /// Opt-in differential check against an externally prepared LoFreq BAM.
    /// Run with MINORCALL_ALNQUAL_COMPARE_BAM and _FASTA to inspect exact tag
    /// agreement without requiring LoFreq in a normal crate test environment.
    #[test]
    fn optional_lofreq_tag_differential() -> Result<()> {
        let Ok(path) = std::env::var("MINORCALL_ALNQUAL_COMPARE_BAM") else {
            return Ok(());
        };
        let fasta = std::env::var("MINORCALL_ALNQUAL_COMPARE_FASTA")?;
        let sequence: Vec<u8> = std::fs::read_to_string(fasta)?
            .lines()
            .filter(|line| !line.starts_with('>'))
            .flat_map(|line| line.as_bytes().iter().copied())
            .collect();
        let mut reader = bam::Reader::from_path(path)?;
        let limit: usize = std::env::var("MINORCALL_ALNQUAL_COMPARE_LIMIT")
            .ok()
            .and_then(|value| value.parse().ok())
            .unwrap_or(1_000);
        let (mut tested, mut exact_lb, mut exact_ai, mut exact_ad, mut mismatch_shown) =
            (0, 0, 0, 0, 0);
        let (mut total_lb, mut total_ai, mut total_ad) = (0, 0, 0);
        for original in reader.records() {
            if tested >= limit {
                break;
            }
            let original = original?;
            if original.is_unmapped() {
                continue;
            }
            let mut native = original.clone();
            annotate_record(&mut native, &sequence, true, true, LOFREQ_MAX_EVENT)?;
            tested += 1;
            for (tag, counter, total) in [
                (b"lb".as_slice(), &mut exact_lb, &mut total_lb),
                (b"ai".as_slice(), &mut exact_ai, &mut total_ai),
                (b"ad".as_slice(), &mut exact_ad, &mut total_ad),
            ] {
                if let (Ok(Aux::String(old)), Ok(Aux::String(new))) =
                    (original.aux(tag), native.aux(tag))
                {
                    *total += 1;
                    if old == new {
                        *counter += 1;
                    } else if mismatch_shown < 5 {
                        eprintln!(
                            "mismatch {} {} old={} native={}",
                            String::from_utf8_lossy(original.qname()),
                            String::from_utf8_lossy(tag),
                            old,
                            new
                        );
                        mismatch_shown += 1;
                    }
                }
            }
        }
        eprintln!("LoFreq differential: tested={tested} exact lb={exact_lb}/{total_lb} ai={exact_ai}/{total_ai} ad={exact_ad}/{total_ad}");
        assert_eq!(
            exact_ai, total_ai,
            "native ai differs from LoFreq on this sample"
        );
        assert_eq!(
            exact_ad, total_ad,
            "native ad differs from LoFreq on this sample"
        );
        Ok(())
    }
}
