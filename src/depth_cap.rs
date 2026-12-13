//! Deterministic local depth estimation, and molecule subsampling for BAMs deeper than `--max-depth`.

use crate::bam_io;
use crate::config::CallerConfig;
use crate::read_identity::molecule_key_at;
use crate::reference::Reference;
use anyhow::{Context, Result};
use rust_htslib::{bam, bam::Read};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Reference bin size (bp) for local depth tracking and capping.
pub(crate) const DEPTH_BIN: usize = 64;

/// Per-contig binned fragment depth, for the depth cap and for planning chunks on the covered span.
#[derive(Clone, Debug, Default)]
pub(crate) struct DepthProfile {
    bins: Vec<Vec<u32>>,
    pub(crate) peak_raw_depth: u64,
}

/// Deterministic molecule subsampling policy derived from a [`DepthProfile`] and target depth.
#[derive(Clone, Debug, Default)]
pub(crate) struct DepthCap {
    thresholds: Vec<Vec<u64>>,
    pub(crate) target_depth: usize,
    pub(crate) peak_raw_depth: u64,
    pub(crate) capped_bins: u64,
}

impl DepthProfile {
    /// Profiles every contig with mapped reads; contigs without leave empty bin vectors. On six
    /// development samples, profiling every contig and splitting any covered span (see
    /// `plan_chunks`) was within 1% of the fastest of that, a 20,000-read threshold, and never
    /// splitting, which was up to 87% slower.
    pub(crate) fn build(
        bam_path: &Path,
        order: &[String],
        reference: &Reference,
        header: &bam::HeaderView,
        cfg: &CallerConfig,
    ) -> Result<Self> {
        let n_tids = header.target_count() as usize;
        let mut bins = vec![Vec::new(); n_tids];
        let mut reader = bam::IndexedReader::from_path(bam_path)
            .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
        let stats_ok = reader.index_stats().ok();
        let mut mapped_by_tid = vec![u64::MAX; n_tids];
        if let Some(stats) = stats_ok {
            mapped_by_tid.fill(0);
            for (tid, _, mapped, _) in stats {
                if let Ok(t) = usize::try_from(tid) {
                    if t < n_tids {
                        mapped_by_tid[t] = mapped;
                    }
                }
            }
        }

        let mut deep_tids: Vec<(u32, usize)> = Vec::new();
        for id in order {
            let Some(tid) = header.tid(id.as_bytes()) else {
                continue;
            };
            let t = tid as usize;
            if mapped_by_tid[t] > 0 {
                let len = reference[id].len();
                if len > 0 && !deep_tids.iter().any(|&(existing, _)| existing == tid) {
                    deep_tids.push((tid, len));
                }
            }
        }
        if deep_tids.is_empty() {
            return Ok(Self {
                bins,
                peak_raw_depth: 0,
            });
        }

        let next = AtomicUsize::new(0);
        let workers = cfg.threads.clamp(1, deep_tids.len());
        let scanned: Vec<(usize, Vec<u32>, u64)> = std::thread::scope(|scope| -> Result<_> {
            let handles: Vec<_> = (0..workers)
                .map(|_| {
                    let next = &next;
                    let deep_tids = &deep_tids;
                    scope.spawn(move || -> Result<Vec<(usize, Vec<u32>, u64)>> {
                        let mut r = bam::IndexedReader::from_path(bam_path)
                            .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
                        bam_io::set_extra_threads(&mut r, workers);
                        let mut mine = Vec::new();
                        loop {
                            let i = next.fetch_add(1, Ordering::Relaxed);
                            let Some(&(tid, len)) = deep_tids.get(i) else {
                                break;
                            };
                            let (contig_bins, peak) =
                                scan_contig_bins(&mut r, tid, len, cfg.min_mapq, cfg.exclude_duplicates)?;
                            mine.push((tid as usize, contig_bins, peak));
                        }
                        Ok(mine)
                    })
                })
                .collect();
            let mut all = Vec::new();
            for handle in handles {
                all.extend(handle.join().expect("depth profile worker panicked")?);
            }
            Ok(all)
        })?;

        let mut peak_raw_depth = 0u64;
        for (tid, contig_bins, peak) in scanned {
            bins[tid] = contig_bins;
            peak_raw_depth = peak_raw_depth.max(peak);
        }
        Ok(Self {
            bins,
            peak_raw_depth,
        })
    }

    /// Derives a deterministic subsampling cap keeping local depth near `target_depth`.
    pub(crate) fn cap(&self, target_depth: usize) -> DepthCap {
        let mut thresholds = vec![Vec::new(); self.bins.len()];
        let mut capped_bins = 0u64;
        for (tid, contig_bins) in self.bins.iter().enumerate() {
            if contig_bins.is_empty() {
                continue;
            }
            let exceeds = contig_bins.iter().any(|&d| (d as usize) > target_depth);
            if !exceeds {
                continue;
            }
            let mut tbl = Vec::with_capacity(contig_bins.len());
            for &d in contig_bins {
                if (d as usize) <= target_depth {
                    tbl.push(u64::MAX);
                } else {
                    capped_bins += 1;
                    let frac = (target_depth as f64 / f64::from(d)).clamp(0.0, 1.0);
                    tbl.push((frac * (u64::MAX as f64)) as u64);
                }
            }
            thresholds[tid] = tbl;
        }
        DepthCap {
            thresholds,
            target_depth,
            peak_raw_depth: self.peak_raw_depth,
            capped_bins,
        }
    }

    /// Binned fragment depths for `tid`, if scanned.
    pub(crate) fn covered_bins(&self, tid: u32) -> Option<&[u32]> {
        self.bins.get(tid as usize).filter(|b| !b.is_empty()).map(Vec::as_slice)
    }

    #[cfg(test)]
    pub(crate) fn from_bins_for_test(bins: Vec<Vec<u32>>) -> Self {
        let peak_raw_depth = bins
            .iter()
            .flatten()
            .copied()
            .map(u64::from)
            .max()
            .unwrap_or(0);
        Self {
            bins,
            peak_raw_depth,
        }
    }
}

fn scan_contig_bins(
    reader: &mut bam::IndexedReader,
    tid: u32,
    contig_len: usize,
    min_mapq: u8,
    exclude_duplicates: bool,
) -> Result<(Vec<u32>, u64)> {
    let n_bins = contig_len.div_ceil(DEPTH_BIN).max(1);
    let mut diff = vec![0i64; n_bins + 1];
    reader
        .fetch(tid)
        .with_context(|| format!("fetching tid {tid} for depth profile"))?;
    let mut rec = bam::Record::new();
    let mut pairs = crate::read_identity::AnonymousPairs::default();
    while let Some(result) = reader.read(&mut rec) {
        result?;
        pairs.observe(&rec)?;
        if rec.tid() < 0 || bam_io::is_unusable(&rec, min_mapq, exclude_duplicates) {
            continue;
        }
        // A fragment counts once, through its first read, over the span both mates decide on.
        // (Not through its leftmost one: positions can predate primer clipping, and then each
        // mate may think the other is leftmost.)
        if has_mate_span(&rec) && rec.is_last_in_template() && !rec.is_first_in_template() {
            continue;
        }
        let (start, end) = record_span(&rec);
        let (start, end) = (start.min(contig_len), end.min(contig_len));
        if end <= start {
            continue;
        }
        let b0 = start / DEPTH_BIN;
        let b1 = (end - 1) / DEPTH_BIN;
        diff[b0] += 1;
        diff[b1 + 1] -= 1;
    }
    let mut bins = Vec::with_capacity(n_bins);
    let mut acc = 0i64;
    let mut peak = 0u64;
    for &delta in &diff[..n_bins] {
        acc += delta;
        let d = acc.max(0) as u64;
        peak = peak.max(d);
        bins.push(d.min(u64::from(u32::MAX)) as u32);
    }
    Ok((bins, peak))
}

/// A paired read whose mate is mapped to the same contig.
#[inline]
fn has_mate_span(rec: &bam::Record) -> bool {
    rec.is_paired() && !rec.is_mate_unmapped() && rec.mtid() == rec.tid() && rec.mpos() >= 0
}

/// Reference span evaluated for [`DepthCap::keep_record`]: for paired alignments with a mapped
/// same-contig mate, both mates evaluate the exact same fragment span so they always agree (from
/// the two sequenced 5' ends with the mate's CIGAR, else from the leftmost position and TLEN).
#[inline]
fn record_span(rec: &bam::Record) -> (usize, usize) {
    if let Some((lo, hi)) = bam_io::fragment_span(rec) {
        let lo = lo.max(0) as usize;
        return (lo, (hi.max(0) as usize).max(lo + 1));
    }
    let (start_u64, end_u64) = bam_io::aligned_span(rec);
    let pos = start_u64 as usize;
    let end = end_u64 as usize;
    if has_mate_span(rec) {
        let mpos = rec.mpos() as usize;
        let tlen = rec.insert_size();
        let lo = pos.min(mpos);
        // Without TLEN each mate could only guess the other's end from its own length, and the
        // two guesses differ: decide on the leftmost position, which both mates know.
        let hi = if tlen != 0 {
            lo.saturating_add(tlen.unsigned_abs() as usize)
        } else {
            lo.saturating_add(1)
        };
        (lo, hi.max(lo))
    } else {
        (pos, end)
    }
}

impl DepthCap {
    /// Deterministic hash decision on `rec`. Molecules spanning any uncapped bin keep 100% of
    /// reads (`max` over overlapped bins); paired mates share `molecule_key` across passes.
    #[inline]
    pub(crate) fn keep_record_at(
        &self,
        rec: &bam::Record,
        record_offset: Option<i64>,
        scratch: &mut Vec<u8>,
    ) -> bool {
        let Ok(tid) = usize::try_from(rec.tid()) else {
            return true;
        };
        let Some(tbl) = self.thresholds.get(tid).filter(|t| !t.is_empty()) else {
            return true;
        };
        let (start, end) = record_span(rec);
        let b0 = (start / DEPTH_BIN).min(tbl.len() - 1);
        let b1 = (end.saturating_sub(1).max(start) / DEPTH_BIN).min(tbl.len() - 1);
        let thresh = tbl[b0..=b1].iter().copied().max().unwrap_or(u64::MAX);
        if thresh == u64::MAX {
            return true;
        }
        (molecule_key_at(scratch, rec, record_offset) as u64) <= thresh
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn keep_record(&self, rec: &bam::Record, scratch: &mut Vec<u8>) -> bool {
        self.keep_record_at(rec, None, scratch)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    fn dummy_read(qname: &[u8], pos: i64, len: u32, paired: bool, first: bool) -> Record {
        let mut rec = Record::new();
        let seq = vec![b'A'; len as usize];
        let qual = vec![30u8; len as usize];
        rec.set(qname, Some(&CigarString(vec![Cigar::Match(len)])), &seq, &qual);
        rec.set_tid(0);
        rec.set_pos(pos);
        rec.set_mapq(60);
        if paired {
            rec.set_paired();
            if first {
                rec.set_first_in_template();
            } else {
                rec.set_last_in_template();
            }
        }
        rec
    }

    #[test]
    fn shallow_neighbor_keeps_all_reads_while_deep_region_caps() {
        // Bins 0..5 (pos 0..320) at 100x; bins 5..15 (pos 320..960) at 100_000x; target 1_000x.
        let mut bins = vec![100u32; 5];
        bins.extend(std::iter::repeat_n(100_000u32, 10));
        let profile = DepthProfile::from_bins_for_test(vec![bins]);
        let cap = profile.cap(1_000);
        assert_eq!(cap.capped_bins, 10);
        assert_eq!(cap.peak_raw_depth, 100_000);

        let mut scratch = Vec::new();
        // Read strictly in shallow region keeps 100%.
        for i in 0..500usize {
            let r = dummy_read(format!("s_{i}").as_bytes(), 10, 60, false, false);
            assert!(cap.keep_record(&r, &mut scratch));
        }
        // Read spanning shallow bin 4 and deep bin 5 keeps 100% because max(tbl) == u64::MAX.
        for i in 0..500usize {
            let r = dummy_read(format!("bridge_{i}").as_bytes(), 280, 100, false, false);
            assert!(cap.keep_record(&r, &mut scratch));
        }
        // Deep-region reads stay near 1,000 / 100,000 = 1% kept and are deterministic.
        let mut kept_pass1 = 0usize;
        let mut kept_pass2 = 0usize;
        for i in 0..50_000usize {
            let r = dummy_read(format!("d_{i}").as_bytes(), 400, 100, false, false);
            let k1 = cap.keep_record(&r, &mut scratch);
            let k2 = cap.keep_record(&r, &mut scratch);
            assert_eq!(k1, k2);
            kept_pass1 += usize::from(k1);
            kept_pass2 += usize::from(k2);
        }
        assert_eq!(kept_pass1, kept_pass2);
        assert!((400..=620).contains(&kept_pass1), "kept {kept_pass1} of 50k (~500 expected)");
    }

    #[test]
    fn paired_mates_in_deep_region_agree_on_keep_decision() {
        let profile = DepthProfile::from_bins_for_test(vec![vec![50_000u32; 20]]);
        let cap = profile.cap(1_000);
        let mut scratch = Vec::new();
        for i in 0..5_000usize {
            let qname = format!("pair_{i}");
            let r1 = dummy_read(qname.as_bytes(), 100, 150, true, true);
            let r2 = dummy_read(qname.as_bytes(), 250, 150, true, false);
            assert_eq!(
                cap.keep_record(&r1, &mut scratch),
                cap.keep_record(&r2, &mut scratch),
                "mate disagreement for {qname}"
            );
        }
    }
}
