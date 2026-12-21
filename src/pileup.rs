//! Safe streaming BAM column pileup with pre-buffer molecule subsampling.

use crate::bam_io;
use crate::depth_cap::DepthCap;
use crate::read_identity::molecule_key_at;
use anyhow::{Context, Result};
use rust_htslib::{bam, bam::Read};

/// Reference-consuming state of the CIGAR operation currently covering the column.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OpKind {
    Match,
    Del,
    Skip,
}

/// Computes `(aligned_end_pos, lead_hard_clip, trail_hard_clip)` in a single pass over CIGAR.
#[inline]
fn span_and_hard_clips(rec: &bam::Record) -> (i64, u32, u32) {
    let mut end_pos = rec.pos();
    let (mut lead, mut trail, mut aligned) = (0u32, 0u32, false);
    for &op in rec.raw_cigar() {
        let len = op >> 4;
        match op & 0xf {
            0 | 2 | 3 | 7 | 8 => {
                end_pos += i64::from(len);
                aligned = true;
            }
            5 if aligned => trail += len,
            5 => lead += len,
            _ => {}
        }
    }
    (end_pos, lead, trail)
}

struct PendingRead {
    rec: bam::Record,
    voff: i64,
    end_pos: i64,
    lead_hard_clip: u32,
    trail_hard_clip: u32,
}

/// Active alignment record paired with a monotonic CIGAR cursor over reference coordinates.
struct ActiveRead {
    uid: u64,
    /// [`molecule_key`] of the record, computed once when the read enters the pileup.
    molecule: u128,
    rec: bam::Record,
    end_pos: i64,
    lead_hard_clip: u32,
    trail_hard_clip: u32,
    junction: (usize, usize),
    indel_mask: Box<[(u32, u32)]>,
    mask_idx: usize,
    op_idx: usize,
    op_ref_start: i64,
    op_ref_end: i64,
    op_q_start: usize,
    op_kind: OpKind,
    next_ref: i64,
    next_q: usize,
}

impl ActiveRead {
    fn new(
        uid: u64,
        molecule: u128,
        rec: bam::Record,
        end_pos: i64,
        lead_hard_clip: u32,
        trail_hard_clip: u32,
        long_masks: bool,
    ) -> Self {
        let start = rec.pos();
        let (junction, indel_mask) = if long_masks {
            let has_indel = rec.raw_cigar().iter().any(|op| matches!(op & 0xf, 1 | 2));
            let mask = if has_indel {
                bam_io::indel_neighbor_intervals(&rec, bam_io::LONG_SNV_INDEL_MARGIN)
            } else {
                Box::new([])
            };
            (bam_io::junction_bounds(&rec), mask)
        } else {
            ((0, usize::MAX), Box::new([]) as Box<[(u32, u32)]>)
        };
        Self {
            uid,
            molecule,
            rec,
            end_pos,
            lead_hard_clip,
            trail_hard_clip,
            junction,
            indel_mask,
            mask_idx: 0,
            op_idx: 0,
            op_ref_start: start,
            op_ref_end: start,
            op_q_start: 0,
            op_kind: OpKind::Skip,
            next_ref: start,
            next_q: 0,
        }
    }

    /// Advances the CIGAR cursor to `col`, returning `(qpos, is_del, junction_masked, indel_masked)`
    /// if covering `col`, or `None` if inside a `RefSkip` (`N`) operation or past the alignment end.
    fn state_at(&mut self, col: i64) -> Option<(Option<usize>, bool, bool, bool)> {
        if col >= self.op_ref_end {
            let cigar = self.rec.raw_cigar();
            while self.op_idx < cigar.len() {
                let op = cigar[self.op_idx];
                self.op_idx += 1;
                let len = (op >> 4) as usize;
                match op & 0xf {
                    0 | 7 | 8 => {
                        let ref_end = self.next_ref + len as i64;
                        let q_start = self.next_q;
                        self.op_ref_start = self.next_ref;
                        self.op_ref_end = ref_end;
                        self.op_q_start = q_start;
                        self.op_kind = OpKind::Match;
                        self.next_ref = ref_end;
                        self.next_q = q_start + len;
                        if ref_end > col {
                            break;
                        }
                    }
                    2 => {
                        let ref_end = self.next_ref + len as i64;
                        self.op_ref_start = self.next_ref;
                        self.op_ref_end = ref_end;
                        self.op_q_start = self.next_q;
                        self.op_kind = OpKind::Del;
                        self.next_ref = ref_end;
                        if ref_end > col {
                            break;
                        }
                    }
                    3 => {
                        let ref_end = self.next_ref + len as i64;
                        self.op_ref_start = self.next_ref;
                        self.op_ref_end = ref_end;
                        self.op_q_start = self.next_q;
                        self.op_kind = OpKind::Skip;
                        self.next_ref = ref_end;
                        if ref_end > col {
                            break;
                        }
                    }
                    1 | 4 => self.next_q += len,
                    _ => {}
                }
            }
        }
        if col < self.op_ref_start || col >= self.op_ref_end {
            return None;
        }
        match self.op_kind {
            OpKind::Match => {
                let qpos = self.op_q_start + (col - self.op_ref_start) as usize;
                let junction_masked = qpos < self.junction.0 || qpos >= self.junction.1;
                let indel_masked = if self.indel_mask.is_empty() {
                    false
                } else {
                    let q = qpos as u32;
                    while self.mask_idx < self.indel_mask.len()
                        && self.indel_mask[self.mask_idx].1 <= q
                    {
                        self.mask_idx += 1;
                    }
                    self.mask_idx < self.indel_mask.len() && q >= self.indel_mask[self.mask_idx].0
                };
                Some((Some(qpos), false, junction_masked, indel_masked))
            }
            OpKind::Del => Some((None, true, false, false)),
            OpKind::Skip => None,
        }
    }
}

/// One alignment's observation at the current reference column.
pub(crate) struct PileupEntry<'a> {
    pub(crate) uid: u64,
    /// [`molecule_key`] of `record`.
    pub(crate) molecule: u128,
    pub(crate) record: &'a bam::Record,
    pub(crate) qpos: Option<usize>,
    pub(crate) is_del: bool,
    pub(crate) end_pos: u64,
    pub(crate) lead_hard_clip: u32,
    pub(crate) trail_hard_clip: u32,
    pub(crate) junction_masked: bool,
    pub(crate) indel_masked: bool,
}

/// Streaming coordinate-ordered pileup over `[start, end)` applying [`DepthCap`] before buffering.
pub(crate) struct ColumnPileup<'r, 'c> {
    reader: &'r mut bam::IndexedReader,
    tid: u32,
    start: i64,
    end: i64,
    cur_pos: i64,
    skip_unusable: bool,
    long_masks: bool,
    min_mapq: u8,
    exclude_duplicates: bool,
    cap: &'c DepthCap,
    cap_scratch: Vec<u8>,
    rec_buf: bam::Record,
    pending: Option<PendingRead>,
    next_uid: u64,
    active: Vec<ActiveRead>,
    column: Vec<(usize, Option<usize>, bool, bool, bool)>,
    current_pos: u64,
}

impl<'r, 'c> ColumnPileup<'r, 'c> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        reader: &'r mut bam::IndexedReader,
        tid: u32,
        start: u64,
        end: u64,
        skip_unusable: bool,
        long_masks: bool,
        min_mapq: u8,
        exclude_duplicates: bool,
        cap: &'c DepthCap,
    ) -> Result<Self> {
        reader
            .fetch((tid, start as i64, end as i64))
            .with_context(|| format!("fetching pileup tid {tid}:{start}-{end}"))?;
        let mut pileup = Self {
            reader,
            tid,
            start: start as i64,
            end: end as i64,
            cur_pos: start as i64,
            skip_unusable,
            long_masks,
            min_mapq,
            exclude_duplicates,
            cap,
            cap_scratch: Vec::new(),
            rec_buf: bam::Record::new(),
            pending: None,
            next_uid: 0,
            active: Vec::new(),
            column: Vec::new(),
            current_pos: start,
        };
        pileup.pull_next()?;
        Ok(pileup)
    }

    fn pull_next(&mut self) -> Result<()> {
        let discard_mask = if self.exclude_duplicates {
            0x704u16
        } else {
            0x304u16
        };
        while let Some(res) = self.reader.read(&mut self.rec_buf) {
            res.with_context(|| format!("reading pileup tid {}", self.tid))?;
            let voff = self.reader.tell();
            if self.rec_buf.is_unmapped() || self.rec_buf.pos() < 0 {
                continue;
            }
            if self.rec_buf.pos() >= self.end {
                self.pending = None;
                return Ok(());
            }
            if self.skip_unusable {
                if bam_io::is_unusable(&self.rec_buf, self.min_mapq, self.exclude_duplicates) {
                    continue;
                }
            } else if self.rec_buf.flags() & discard_mask != 0 {
                continue;
            }
            let (end_pos, lead_hard_clip, trail_hard_clip) = span_and_hard_clips(&self.rec_buf);
            if end_pos <= self.rec_buf.pos() || end_pos <= self.start {
                continue;
            }
            if !self.cap.keep_record_at(&self.rec_buf, Some(voff), &mut self.cap_scratch) {
                continue;
            }
            let rec = std::mem::replace(&mut self.rec_buf, bam::Record::new());
            self.pending = Some(PendingRead {
                rec,
                voff,
                end_pos,
                lead_hard_clip,
                trail_hard_clip,
            });
            return Ok(());
        }
        self.pending = None;
        Ok(())
    }

    /// Advances to the next covered reference column in `[start, end)`, returning its 0-based position.
    pub(crate) fn next_column(&mut self) -> Result<Option<u64>> {
        loop {
            if self.cur_pos >= self.end {
                return Ok(None);
            }
            if self.active.is_empty() {
                let Some(next) = self.pending.as_ref() else {
                    return Ok(None);
                };
                self.cur_pos = self.cur_pos.max(next.rec.pos());
                if self.cur_pos >= self.end {
                    return Ok(None);
                }
            }
            while self.pending.as_ref().is_some_and(|r| r.rec.pos() <= self.cur_pos) {
                let p = self.pending.take().expect("checked");
                let uid = self.next_uid;
                self.next_uid += 1;
                let molecule = molecule_key_at(&mut self.cap_scratch, &p.rec, Some(p.voff));
                self.active.push(ActiveRead::new(
                    uid,
                    molecule,
                    p.rec,
                    p.end_pos,
                    p.lead_hard_clip,
                    p.trail_hard_clip,
                    self.long_masks,
                ));
                self.pull_next()?;
            }
            self.active.retain(|r| r.end_pos > self.cur_pos);
            self.column.clear();
            for (idx, r) in self.active.iter_mut().enumerate() {
                if let Some((qpos, is_del, junction_masked, indel_masked)) =
                    r.state_at(self.cur_pos)
                {
                    self.column
                        .push((idx, qpos, is_del, junction_masked, indel_masked));
                }
            }
            let emitted = self.cur_pos as u64;
            self.cur_pos += 1;
            if !self.column.is_empty() {
                self.current_pos = emitted;
                return Ok(Some(emitted));
            }
        }
    }

    #[inline]
    pub(crate) fn pos(&self) -> u64 {
        self.current_pos
    }

    #[inline]
    pub(crate) fn entries(&self) -> impl Iterator<Item = PileupEntry<'_>> {
        self.column
            .iter()
            .map(|&(idx, qpos, is_del, junction_masked, indel_masked)| {
                let r = &self.active[idx];
                PileupEntry {
                    uid: r.uid,
                    molecule: r.molecule,
                    record: &r.rec,
                    qpos,
                    is_del,
                    end_pos: r.end_pos as u64,
                    lead_hard_clip: r.lead_hard_clip,
                    trail_hard_clip: r.trail_hard_clip,
                    junction_masked,
                    indel_masked,
                }
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::depth_cap::DepthProfile;
    use rust_htslib::bam::{
        header::{Header, HeaderRecord},
        record::{Cigar, CigarString, Record},
        Format, Writer,
    };
    use std::collections::BTreeMap;

    #[test]
    fn column_pileup_matches_htslib_across_cigar_ops_and_chunks() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_plp_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("test.bam");
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 200);
        header.push_record(&sq);

        let write_rec = |w: &mut Writer, name: &str, pos: i64, cigar: Vec<Cigar>| {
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
            rec.set(
                name.as_bytes(),
                Some(&CigarString(cigar)),
                &vec![b'A'; qlen],
                &vec![30u8; qlen],
            );
            rec.set_tid(0);
            rec.set_pos(pos);
            rec.set_mapq(60);
            w.write(&rec).unwrap();
        };

        {
            let mut w = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            // Sorted by pos: cover chunks [20, 60) and gap 75..90.
            write_rec(&mut w, "r1_span", 5, vec![Cigar::SoftClip(3), Cigar::Match(25), Cigar::Ins(2), Cigar::Match(20)]);
            write_rec(&mut w, "r2_del", 18, vec![Cigar::Match(5), Cigar::Del(4), Cigar::Equal(10), Cigar::Diff(2), Cigar::Match(10)]);
            write_rec(&mut w, "r3_hard", 25, vec![Cigar::HardClip(4), Cigar::Match(10), Cigar::RefSkip(5), Cigar::Match(15)]);
            write_rec(&mut w, "r4_pad", 30, vec![Cigar::Match(10), Cigar::Pad(3), Cigar::Match(20)]);
            write_rec(&mut w, "r5_right", 92, vec![Cigar::Match(20)]);
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let uncapped = DepthCap::default();
        type PileupCols = BTreeMap<u64, Vec<(Vec<u8>, Option<usize>, bool)>>;
        for (chunk_s, chunk_e) in [(20u64, 60u64), (60, 120), (0, 200)] {
            let mut r_hts = bam::IndexedReader::from_path(&bam_path).unwrap();
            r_hts.fetch((0, chunk_s as i64, chunk_e as i64)).unwrap();
            let mut expected: PileupCols = BTreeMap::new();
            for p in r_hts.pileup() {
                let p = p.unwrap();
                let pos = u64::from(p.pos());
                if pos < chunk_s || pos >= chunk_e {
                    continue;
                }
                let entries: Vec<_> = p
                    .alignments()
                    .filter(|a| !a.is_refskip() && (a.qpos().is_some() || a.is_del()))
                    .map(|a| (a.record().qname().to_vec(), a.qpos(), a.is_del()))
                    .collect();
                if !entries.is_empty() {
                    expected.insert(pos, entries);
                }
            }

            let mut r_col = bam::IndexedReader::from_path(&bam_path).unwrap();
            let mut col_plp = ColumnPileup::new(
                &mut r_col, 0, chunk_s, chunk_e, false, false, 20, true, &uncapped,
            )
            .unwrap();
            let mut observed: PileupCols = BTreeMap::new();
            while let Some(pos) = col_plp.next_column().unwrap() {
                observed.insert(
                    pos,
                    col_plp
                        .entries()
                        .map(|e| (e.record.qname().to_vec(), e.qpos, e.is_del))
                        .collect(),
                );
            }
            assert_eq!(observed, expected, "mismatch on chunk [{chunk_s}, {chunk_e})");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn column_pileup_caps_deep_pileup_without_error() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_plp_cap_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("deep.bam");
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 120);
        header.push_record(&sq);
        {
            let mut w = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let seq = vec![b'A'; 80];
            let qual = vec![30u8; 80];
            for i in 0..1_000usize {
                let mut rec = Record::new();
                rec.set(
                    format!("r_{i}").as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(80)])),
                    &seq,
                    &qual,
                );
                rec.set_tid(0);
                rec.set_pos(10);
                rec.set_mapq(60);
                w.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let profile = DepthProfile::from_bins_for_test(vec![vec![1_000u32; 2]]);
        let cap = profile.cap(100);
        let run = || {
            let mut r = bam::IndexedReader::from_path(&bam_path).unwrap();
            let mut p =
                ColumnPileup::new(&mut r, 0, 0, 120, false, false, 20, true, &cap).unwrap();
            let mut depths = Vec::new();
            while p.next_column().unwrap().is_some() {
                depths.push(p.entries().count());
            }
            depths
        };
        let d1 = run();
        let d2 = run();
        assert_eq!(d1, d2);
        assert_eq!(d1.len(), 80);
        assert!(d1.iter().all(|&d| (60..=145).contains(&d)), "depths: {:?}", &d1[..5]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn column_pileup_long_masks_and_geometry_match_helpers() {
        use crate::artifact::{ReadEvidence, ReadGeometry};
        use rust_htslib::bam::record::Aux;
        let dir = std::env::temp_dir().join(format!(
            "minorcall_plp_masks_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let bam_path = dir.join("masks.bam");
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", 300);
        header.push_record(&sq);

        {
            let mut w = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let cigar = CigarString(vec![
                Cigar::HardClip(5),
                Cigar::SoftClip(12),
                Cigar::Match(12),
                Cigar::Ins(3),
                Cigar::Match(10),
                Cigar::Del(4),
                Cigar::Match(45),
                Cigar::SoftClip(15),
                Cigar::HardClip(7),
            ]);
            let qlen = 12 + 12 + 3 + 10 + 45 + 15;
            let mut rec = Record::new();
            rec.set(b"split_read", Some(&cigar), &vec![b'A'; qlen], &vec![30u8; qlen]);
            rec.set_tid(0);
            rec.set_pos(20);
            rec.set_mapq(60);
            rec.push_aux(b"SA", Aux::String("ctg,150,+,40M,60,0;")).unwrap();
            w.write(&rec).unwrap();
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let uncapped = DepthCap::default();
        let primers = [(0u64, 25u64), (100, 120)];
        let mut r = bam::IndexedReader::from_path(&bam_path).unwrap();
        let mut p =
            ColumnPileup::new(&mut r, 0, 0, 300, true, true, 20, true, &uncapped).unwrap();
        let mut seen = 0usize;
        while p.next_column().unwrap().is_some() {
            for e in p.entries() {
                if let Some(qpos) = e.qpos {
                    seen += 1;
                    assert_eq!(
                        e.junction_masked,
                        bam_io::beside_junction(e.record, qpos),
                        "junction mask mismatch at qpos={qpos}"
                    );
                    assert_eq!(
                        e.indel_masked,
                        bam_io::beside_indel(e.record, qpos, bam_io::LONG_SNV_INDEL_MARGIN),
                        "indel mask mismatch at qpos={qpos}"
                    );
                    let geom = ReadGeometry::from_record_with_span(
                        e.record,
                        e.end_pos as i64,
                        e.lead_hard_clip,
                        e.trail_hard_clip,
                        &primers,
                    );
                    assert_eq!(
                        geom.at(qpos),
                        ReadEvidence::from_record(e.record, qpos, &primers),
                        "geometry mismatch at qpos={qpos}"
                    );
                }
            }
        }
        assert_eq!(seen, 12 + 10 + 45);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
