//! Base qualities rebuilt from the alignment, for reads whose qualities are constant.
//!
//! Public archives often replace Nanopore qualities with one value. The calls then lose what the
//! base-quality threshold and the quality cells of the error model normally use: which bases are
//! doubtful. Most doubtful bases can be told from the alignment alone. On reads with real
//! qualities, three in four bases next to an indel are below Q20 (R9.4.1; one in four elsewhere),
//! as are bases next to a sporadic mismatch and bases of reads with many differences. Each base
//! gets Q10 when it sits in or beside an indel (within [`INDEL_REACH`]), within [`MISMATCH_REACH`]
//! of another base's sporadic mismatch, or in a read with more than [`MAX_READ_DIFFERENCES`]
//! differences per aligned base; otherwise Q30. A mismatch is sporadic when under
//! [`SPORADIC_SHARE`] of the reads at its position show the same base, so true variants, even
//! clustered minor ones, do not mark their neighbours. A base's own mismatch never lowers its own
//! quality. The error model then learns the rates of the two classes from the sample.

use crate::reference::{read_fasta, Reference};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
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

/// Mismatch counts per position and base, and depth, of one contig.
struct Tally {
    depth: Vec<u32>,
    alt: Vec<[u32; 4]>,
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

fn usable(rec: &bam::Record) -> bool {
    !rec.is_unmapped() && rec.seq_len() > 0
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
            Tally { depth: vec![0; n], alt: vec![[0; 4]; n] }
        })
        .collect();
    // Pass 1: depth and mismatching bases per position, primary alignments only.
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
        walk(&rec, |q, p| {
            if let (Some(&rb), Some(&qb)) = (reference.get(p), seq.get(q)) {
                tally.depth[p] += 1;
                if qb.to_ascii_uppercase() != rb {
                    if let Some(s) = base_slot(qb.to_ascii_uppercase()) {
                        tally.alt[p][s] += 1;
                    }
                }
            }
        });
    }
    // Pass 2: rewrite.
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

/// Calls `f(query index, reference position)` for every aligned (M, =, X) base.
fn walk(rec: &bam::Record, mut f: impl FnMut(usize, usize)) {
    let (mut q, mut p) = (0usize, rec.pos().max(0) as usize);
    for op in rec.raw_cigar() {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                for i in 0..len {
                    f(q + i, p + i);
                }
                q += len;
                p += len;
            }
            1 | 4 => q += len,
            2 | 3 => p += len,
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
                        differences += 1;
                        let same = base_slot(qb).map_or(0, |s| tally.alt[pi][s]);
                        sporadic[qi] = (same as f64) < SPORADIC_SHARE * tally.depth[pi] as f64;
                    }
                }
                q += len;
                p += len;
                aligned += len;
            }
            1 => {
                for flag in &mut indel[q.saturating_sub(1)..(q + len + 1).min(n)] {
                    *flag = true;
                }
                q += len;
                differences += 1;
            }
            2 => {
                for i in [q.wrapping_sub(1), q] {
                    if i < n {
                        indel[i] = true;
                    }
                }
                p += len;
                differences += 1;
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
