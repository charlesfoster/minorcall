//! Base qualities rebuilt from the alignment, for reads whose qualities are constant.
//!
//! Public archives often replace Nanopore qualities with one value. The calls then lose what the
//! base-quality threshold and the quality cells of the error model normally use: which bases are
//! doubtful. Most doubtful bases can be told from the alignment alone. On reads with real
//! qualities, three in four bases next to an indel are below Q20 (R9.4.1; one in four elsewhere),
//! as are bases beside a sporadic mismatch or sporadic indel and bases of reads with many sporadic
//! differences. Each base gets Q10 when it sits in or beside a sporadic indel (within [`INDEL_REACH`]),
//! within [`MISMATCH_REACH`] of another base's sporadic mismatch, or in a read with more than
//! [`MAX_READ_DIFFERENCES`] sporadic mismatches or indels per aligned base; otherwise Q30. A mismatch
//! or indel is sporadic when under [`SPORADIC_SHARE`] of the reads at its position show it, so true
//! variants and divergent strains, even clustered minor ones, do not mark their reads or neighbours.
//! Short reads keep both classes (their base-quality threshold is Q10), and the error model learns the
//! two classes' rates from the sample. Long reads keep only the Q30 class: their threshold is Q20, so
//! the doubtful bases are left out of the counts, which is how the rebuild was validated (README,
//! "Constant base qualities").

use crate::reference::{read_fasta, Reference};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

const INDEL_REACH: usize = 3;
const MISMATCH_REACH: usize = 2;
const MAX_READ_DIFFERENCES: f64 = 0.06;
const SPORADIC_SHARE: f64 = 0.05;
const LOW: u8 = 10;
const HIGH: u8 = 30;

/// A BAM with rebuilt qualities and its index, removed when dropped.
pub struct RequalifiedBam {
    pub path: PathBuf,
}

impl Drop for RequalifiedBam {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
        let _ = std::fs::remove_file(format!("{}.bai", self.path.display()));
    }
}

/// Mismatch and indel counts per position and contig.
struct Tally {
    depth: Vec<u32>,
    alt: Vec<[u32; 4]>,
    /// Primary-alignment indels: `(ref_pos, is_deletion, len) -> read count`.
    indels: HashMap<(usize, bool, usize), u32>,
}

fn base_slot(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn has_qualities(rec: &bam::Record) -> bool {
    let q = rec.qual();
    !q.is_empty() && !q.iter().all(|&v| v == 255)
}

fn usable(rec: &bam::Record) -> bool {
    !rec.is_unmapped() && rec.seq_len() > 0 && has_qualities(rec)
}

/// Writes `bam` with qualities rebuilt from the alignment to a temporary BAM, indexed.
pub fn requalify(reference: &Path, bam_path: &Path, threads: usize) -> Result<RequalifiedBam> {
    let (_, sequences) = read_fasta(reference)?;
    let mut reader = bam::Reader::from_path(bam_path)?;
    reader.set_threads(threads.max(1))?;
    let names: Vec<String> = reader
        .header()
        .target_names()
        .iter()
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .collect();
    let contig = |tid: i32, sequences: &Reference| -> Option<Vec<u8>> {
        names.get(usize::try_from(tid).ok()?).and_then(|n| sequences.get(n)).cloned()
    };
    let refs: Vec<Option<Vec<u8>>> = (0..names.len() as i32).map(|t| contig(t, &sequences)).collect();
    let mut tallies: Vec<Tally> = refs
        .iter()
        .map(|r| {
            let n = r.as_ref().map_or(0, Vec::len);
            Tally {
                depth: vec![0; n],
                alt: vec![[0; 4]; n],
                indels: HashMap::new(),
            }
        })
        .collect();
    // Pass 1: depth, mismatching bases and indels per position, primary alignments with qualities.
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r?;
        if !usable(&rec) || rec.is_secondary() || rec.is_supplementary() {
            continue;
        }
        let tid = rec.tid() as usize;
        let Some(reference) = refs.get(tid).and_then(Option::as_ref) else { continue };
        let tally = &mut tallies[tid];
        let seq = rec.seq().as_bytes();
        walk(
            &rec,
            |q, p| {
                if let (Some(&rb), Some(&qb)) = (reference.get(p), seq.get(q)) {
                    tally.depth[p] += 1;
                    if qb.to_ascii_uppercase() != rb {
                        if let Some(s) = base_slot(qb.to_ascii_uppercase()) {
                            tally.alt[p][s] += 1;
                        }
                    }
                }
            },
            |p, is_del, len| {
                *tally.indels.entry((p, is_del, len)).or_default() += 1;
            },
        );
    }
    // Pass 2: rewrite reads that carry qualities; leave `*` (255) records untouched.
    let now = SystemTime::now().duration_since(UNIX_EPOCH).context("system clock")?.as_nanos();
    let path = std::env::temp_dir().join(format!("minorcall-requal-{}-{now}.bam", std::process::id()));
    let out = RequalifiedBam { path };
    let mut reader = bam::Reader::from_path(bam_path)?;
    reader.set_threads(threads.max(1))?;
    let header = bam::Header::from_template(reader.header());
    let mut writer = bam::Writer::from_path(&out.path, &header, bam::Format::Bam)?;
    writer.set_threads(threads.max(1))?;
    while let Some(r) = reader.read(&mut rec) {
        r?;
        if usable(&rec) {
            let tid = rec.tid() as usize;
            if let Some(reference) = refs.get(tid).and_then(Option::as_ref) {
                let qual = rebuilt(&rec, reference, &tallies[tid]);
                let qname = rec.qname().to_vec();
                let cigar = rec.cigar().take();
                let seq = rec.seq().as_bytes();
                rec.set(&qname, Some(&cigar), &seq, &qual);
            }
        }
        writer.write(&rec)?;
    }
    drop(writer);
    if let Err(e) = bam::index::build(&out.path, None, bam::index::Type::Bai, threads.max(1) as u32) {
        bail!("indexing the BAM with rebuilt qualities: {e}");
    }
    Ok(out)
}

/// Calls `on_base(query, ref_pos)` for aligned bases and `on_indel(ref_pos, is_del, len)` for indels.
fn walk(
    rec: &bam::Record,
    mut on_base: impl FnMut(usize, usize),
    mut on_indel: impl FnMut(usize, bool, usize),
) {
    let (mut q, mut p) = (0usize, rec.pos().max(0) as usize);
    for op in rec.raw_cigar() {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                for i in 0..len {
                    on_base(q + i, p + i);
                }
                q += len;
                p += len;
            }
            1 => {
                on_indel(p, false, len);
                q += len;
            }
            2 => {
                on_indel(p, true, len);
                p += len;
            }
            4 => q += len,
            3 => p += len,
            _ => {}
        }
    }
}

/// Distance from each index to the nearest marked index other than itself.
fn distances(marks: &[bool]) -> Vec<usize> {
    let n = marks.len();
    let mut d = vec![usize::MAX; n];
    let mut last: Option<usize> = None;
    for i in 0..n {
        if let Some(l) = last {
            d[i] = i - l;
        }
        if marks[i] {
            last = Some(i);
        }
    }
    let mut next: Option<usize> = None;
    for i in (0..n).rev() {
        if let Some(l) = next {
            d[i] = d[i].min(l - i);
        }
        if marks[i] {
            next = Some(i);
        }
    }
    d
}

fn is_sporadic_indel(tally: &Tally, p: usize, is_del: bool, len: usize) -> bool {
    let count = tally.indels.get(&(p, is_del, len)).copied().unwrap_or(0);
    let depth = tally
        .depth
        .get(p)
        .copied()
        .unwrap_or(0)
        .max(tally.depth.get(p.saturating_sub(1)).copied().unwrap_or(0))
        .max(count);
    (count as f64) < SPORADIC_SHARE * depth as f64
}

fn rebuilt(rec: &bam::Record, reference: &[u8], tally: &Tally) -> Vec<u8> {
    let seq = rec.seq().as_bytes();
    let n = seq.len();
    let (mut indel, mut sporadic) = (vec![false; n], vec![false; n]);
    let (mut aligned, mut differences) = (0usize, 0usize);
    let (mut q, mut p) = (0usize, rec.pos().max(0) as usize);
    for op in rec.raw_cigar() {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                for i in 0..len {
                    let (qi, pi) = (q + i, p + i);
                    let (Some(&rb), Some(&qb)) = (reference.get(pi), seq.get(qi)) else { continue };
                    let qb = qb.to_ascii_uppercase();
                    if qb != rb {
                        let same = base_slot(qb).map_or(0, |s| tally.alt[pi][s]);
                        if (same as f64) < SPORADIC_SHARE * tally.depth[pi] as f64 {
                            sporadic[qi] = true;
                            differences += 1;
                        }
                    }
                }
                q += len;
                p += len;
                aligned += len;
            }
            1 => {
                if is_sporadic_indel(tally, p, false, len) {
                    for flag in &mut indel[q.saturating_sub(1)..(q + len + 1).min(n)] {
                        *flag = true;
                    }
                    differences += 1;
                }
                q += len;
            }
            2 => {
                if is_sporadic_indel(tally, p, true, len) {
                    for i in [q.wrapping_sub(1), q] {
                        if i < n {
                            indel[i] = true;
                        }
                    }
                    differences += 1;
                }
                p += len;
            }
            4 => q += len,
            3 => p += len,
            _ => {}
        }
    }
    let rate = (differences as f64 / aligned.max(1) as f64).clamp(1e-3, 0.3);
    let (near_indel, near_mismatch) = (distances(&indel), distances(&sporadic));
    (0..n)
        .map(|i| {
            let low = rate > MAX_READ_DIFFERENCES
                || indel[i]
                || near_indel[i] <= INDEL_REACH
                || near_mismatch[i] <= MISMATCH_REACH;
            if low {
                LOW
            } else {
                HIGH
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    #[test]
    fn divergent_strain_and_common_indels_keep_high_quality() {
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        // 52 bp reference; inject 10% shared substitutions + a 40% insertion at pos 26.
        let mut alt_seq = ref_seq.clone();
        for pos in [2, 6, 10, 14, 18, 22] {
            alt_seq[pos] = if alt_seq[pos] == b'A' { b'G' } else { b'A' };
        }
        let n_bases = ref_seq.len();
        let mut tally = Tally {
            depth: vec![100; n_bases],
            alt: vec![[0; 4]; n_bases],
            indels: HashMap::new(),
        };
        for pos in [2, 6, 10, 14, 18, 22] {
            tally.alt[pos][base_slot(alt_seq[pos]).unwrap()] = 50;
        }
        tally.indels.insert((26, false, 1), 40);
        let mut rec = bam::Record::new();
        let mut with_ins = alt_seq[..26].to_vec();
        with_ins.push(b'C');
        with_ins.extend_from_slice(&alt_seq[26..]);
        let cigar = CigarString(vec![
            Cigar::Match(26),
            Cigar::Ins(1),
            Cigar::Match((n_bases - 26) as u32),
        ]);
        rec.set(b"strain_b", Some(&cigar), &with_ins, &vec![20; with_ins.len()]);
        rec.set_pos(0);
        let q = rebuilt(&rec, &ref_seq, &tally);
        assert!(q.iter().all(|&b| b == HIGH), "{q:?}");
        // Missing-quality record is not usable and thus never overwritten.
        let mut missing = bam::Record::new();
        missing.set(
            b"no_qual",
            Some(&CigarString(vec![Cigar::Match(n_bases as u32)])),
            &ref_seq,
            &vec![255; n_bases],
        );
        assert!(!usable(&missing));
    }
}
