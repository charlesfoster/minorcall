//! Empirical, reference-context BI/BD calibration for coordinate-sorted BAMs.
//!
//! This estimates an *average aligned-read indel error rate*, not LoFreq's
//! Dindel model and not a per-read posterior probability. Sites with a likely
//! real alternate indel are excluded from training; residual rare variants
//! inflate the estimated error rate rather than creating spurious confidence.
//! Existing BI/BD values are preserved. This module does not infer ai/ad
//! alignment-quality tags.

use anyhow::{anyhow, bail, Context, Result};
use rust_htslib::bam::pileup::Indel;
use rust_htslib::bam::record::{Aux, Cigar, Record};
use rust_htslib::{bam, bam::Read, faidx};
use serde::Serialize;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

const BINS: usize = 9; // homopolymer run lengths 1..=8, with 9 meaning >=9
/// With `CalibrationConfig::context`, bins are also split by the base after the
/// anchor (the deleted base) and cross-fitted over reference blocks.
const BASES: usize = 4;
const CELLS: usize = BINS * BASES;
const TILE: usize = 65_536;
const FLANK: usize = 16;

#[derive(Clone, Debug, Serialize)]
pub struct CalibrationConfig {
    pub min_mapq: u8,
    pub max_depth: u32,
    pub min_alt_count: u32,
    pub min_alt_fraction: f64,
    pub prior_error_rate: f64,
    pub prior_observations: f64,
    pub max_phred: u8,
    /// Split bins by base identity and cross-fit over genome blocks, so a
    /// locus never sets its own error rate; sparse cells shrink to their
    /// homopolymer-length bin.
    pub context: bool,
}

impl Default for CalibrationConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            max_depth: 10_000,
            min_alt_count: 3,
            min_alt_fraction: 0.05,
            prior_error_rate: 0.01,
            prior_observations: 200.0,
            max_phred: 60,
            context: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct BinSummary {
    pub observations: u64,
    pub indels: u64,
    pub phred: u8,
}

#[derive(Clone, Debug, Serialize)]
pub struct CalibrationSummary {
    pub method: &'static str,
    pub config: CalibrationConfig,
    pub insertion_bins: [BinSummary; BINS],
    pub deletion_bins: [BinSummary; BINS],
    /// With `context`: (base after the anchor, homopolymer length) cells,
    /// indexed `base * 9 + (length - 1)` with A, C, G, T; otherwise empty.
    pub insertion_cells: Vec<BinSummary>,
    pub deletion_cells: Vec<BinSummary>,
    pub excluded_high_alt_loci: u64,
    pub excluded_depth_loci: u64,
    pub training_loci: u64,
    pub records_written: u64,
    pub bi_added: u64,
    pub bd_added: u64,
    pub output_bam: PathBuf,
    pub output_index: PathBuf,
    /// True when the caller used an internal temporary BAM and removed it
    /// after the run. Paths then identify the removed working files.
    pub temporary_output_removed: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct Counts {
    observations: u64,
    indels: u64,
}

/// Counts per cross-fitting fold and (base, run length) cell.
type FoldedCounts = Vec<[Counts; CELLS]>;
type CalibrationEstimate = (FoldedCounts, FoldedCounts, u64, u64, u64);

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
enum Allele {
    Insertion(Vec<u8>),
    Deletion(u32),
}

fn validate_config(c: &CalibrationConfig) -> Result<()> {
    if c.max_depth < 2
        || c.min_alt_count < 2
        || !(0.0..=1.0).contains(&c.min_alt_fraction)
        || !c.prior_error_rate.is_finite()
        || !(0.0..1.0).contains(&c.prior_error_rate)
        || c.prior_error_rate == 0.0
        || !c.prior_observations.is_finite()
        || c.prior_observations <= 0.0
        || c.max_phred > 93
    {
        bail!("invalid indel calibration configuration");
    }
    Ok(())
}

fn acgt(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// Index of the base after `anchor` (the first base a deletion there removes).
fn context_base(reference: &[u8], offset: usize, anchor: usize) -> Option<usize> {
    let i = anchor.checked_add(1)?.checked_sub(offset)?;
    match reference.get(i)?.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Bin the homopolymer touching the interbase site immediately after `anchor`.
/// A change of base at the site uses the longer adjacent run.
fn context_bin(reference: &[u8], offset: usize, anchor: usize) -> Option<usize> {
    let site = anchor.checked_add(1)?;
    let left = site
        .checked_sub(offset + 1)
        .and_then(|i| reference.get(i))
        .copied();
    let right = site
        .checked_sub(offset)
        .and_then(|i| reference.get(i))
        .copied();
    if !left.is_some_and(acgt) || !right.is_some_and(acgt) {
        return None;
    }
    let run = |base: u8, mut p: isize, direction: isize| {
        let mut n = 0;
        while p >= 0 && (p as usize) < reference.len() && n < BINS {
            if !reference[p as usize].eq_ignore_ascii_case(&base) {
                break;
            }
            n += 1;
            p += direction;
        }
        n
    };
    let l = run(left?, (site - offset - 1) as isize, -1);
    let r = run(right?, (site - offset) as isize, 1);
    Some(if left? == right? {
        (l + r).min(BINS) - 1
    } else {
        l.max(r).min(BINS) - 1
    })
}

fn fetched_tile(
    fa: &faidx::Reader,
    name: &str,
    len: usize,
    start: usize,
    end: usize,
) -> Result<Vec<u8>> {
    let seq = fa
        .fetch_seq(name, start, end - 1)
        .with_context(|| format!("fetching reference {name}:{start}-{end}"))?;
    if seq.len() != end - start || end > len {
        bail!("FASTA and BAM header disagree for {name}:{start}-{end}");
    }
    Ok(seq.to_vec())
}

fn record_eligible(r: &Record, config: &CalibrationConfig) -> bool {
    !r.is_unmapped()
        && !r.is_secondary()
        && !r.is_supplementary()
        && !r.is_duplicate()
        && !r.is_quality_check_failed()
        && r.mapq() >= config.min_mapq
        && r.mapq() != 255
}

fn allele_at(r: &Record, qpos: usize, indel: Indel) -> Option<Allele> {
    match indel {
        Indel::None => None,
        Indel::Del(n) => Some(Allele::Deletion(n)),
        Indel::Ins(n) => {
            let seq = r.seq().as_bytes();
            let start = qpos.checked_add(1)?;
            let end = start.checked_add(n as usize)?;
            // Long insertions remain a single counted class; this bounds per-locus memory.
            let ins = seq.get(start..end)?;
            if n > 32 {
                Some(Allele::Insertion(vec![b'*']))
            } else {
                Some(Allele::Insertion(
                    ins.iter().map(u8::to_ascii_uppercase).collect(),
                ))
            }
        }
    }
}

fn estimate(
    fa: &faidx::Reader,
    bam_path: &Path,
    targets: &[(String, usize)],
    config: &CalibrationConfig,
) -> Result<CalibrationEstimate> {
    let mut reader = bam::IndexedReader::from_path(bam_path)
        .context("indel calibration requires an indexed BAM")?;
    let (mut ins, mut del) = (
        vec![[Counts::default(); CELLS]; crate::error_model::FOLDS],
        vec![[Counts::default(); CELLS]; crate::error_model::FOLDS],
    );
    let (mut high_alt, mut high_depth, mut loci) = (0, 0, 0);
    for (tid, (name, len)) in targets.iter().enumerate() {
        for start in (0..*len).step_by(TILE) {
            let end = (start + TILE).min(*len);
            let ref_start = start.saturating_sub(FLANK);
            let ref_end = (end + FLANK).min(*len);
            let sequence = fetched_tile(fa, name, *len, ref_start, ref_end)?;
            reader
                .fetch((tid as u32, start as i64, end as i64))
                .with_context(|| format!("fetching BAM {name}:{start}-{end}"))?;
            let mut pileups = reader.pileup();
            pileups.set_max_depth(config.max_depth);
            for p in pileups {
                let p = p?;
                let pos = p.pos() as usize;
                if pos < start || pos >= end || pos + 1 >= *len {
                    continue;
                }
                if p.depth() >= config.max_depth {
                    high_depth += 1;
                    continue;
                }
                let (Some(bin), Some(base)) = (
                    context_bin(&sequence, ref_start, pos),
                    context_base(&sequence, ref_start, pos),
                ) else {
                    continue;
                };
                let cell = base * BINS + bin;
                let fold = crate::error_model::fold_of(tid as u32, pos as u64);
                let mut support: HashMap<Allele, u32> = HashMap::new();
                let (mut n, mut i_count, mut d_count) = (0u32, 0u32, 0u32);
                for a in p.alignments() {
                    let r = a.record();
                    if !record_eligible(&r, config) {
                        continue;
                    }
                    let Some(qpos) = a.qpos() else {
                        continue;
                    };
                    if qpos >= r.seq_len() || r.cigar().end_pos() <= (pos + 1) as i64 {
                        continue;
                    }
                    let event = a.indel();
                    if let Indel::Del(length) = event {
                        if r.cigar().end_pos() <= (pos + 1 + length as usize) as i64 {
                            continue;
                        }
                    }
                    n += 1;
                    if let Some(allele) = allele_at(&r, qpos, event) {
                        match allele {
                            Allele::Insertion(_) => i_count += 1,
                            Allele::Deletion(_) => d_count += 1,
                        }
                        *support.entry(allele).or_default() += 1;
                    }
                }
                if n == 0 {
                    continue;
                }
                if support.values().any(|&count| {
                    count >= config.min_alt_count
                        && (count as f64 / n as f64) >= config.min_alt_fraction
                }) {
                    high_alt += 1;
                    continue;
                }
                ins[fold][cell].observations += n as u64;
                ins[fold][cell].indels += i_count as u64;
                del[fold][cell].observations += n as u64;
                del[fold][cell].indels += d_count as u64;
                loci += 1;
            }
        }
    }
    Ok((ins, del, high_alt, high_depth, loci))
}

/// Posterior mean plus two standard deviations is an intentionally cautious
/// upper error estimate. Bin estimates shrink toward the empirical global rate.
fn phred_table(counts: &[Counts; BINS], config: &CalibrationConfig) -> [BinSummary; BINS] {
    let n: u64 = counts.iter().map(|c| c.observations).sum();
    let e: u64 = counts.iter().map(|c| c.indels).sum();
    let global = (e as f64 + config.prior_error_rate * config.prior_observations)
        / (n as f64 + config.prior_observations);
    std::array::from_fn(|bin| {
        let c = counts[bin];
        let strength = config.prior_observations;
        let alpha = c.indels as f64 + global * strength;
        let beta = (c.observations - c.indels) as f64 + (1.0 - global) * strength;
        let mean = alpha / (alpha + beta);
        let sd = ((alpha * beta) / ((alpha + beta).powi(2) * (alpha + beta + 1.0))).sqrt();
        let upper = (mean + 2.0 * sd).clamp(10f64.powf(-(config.max_phred as f64) / 10.0), 1.0);
        let phred = (-10.0 * upper.log10()).floor() as u8;
        BinSummary {
            observations: c.observations,
            indels: c.indels,
            phred,
        }
    })
}

/// Sum over folds, optionally leaving one out.
fn pooled(folded: &FoldedCounts, leave_out: Option<usize>) -> [Counts; CELLS] {
    let mut total = [Counts::default(); CELLS];
    for (f, counts) in folded.iter().enumerate() {
        if Some(f) == leave_out {
            continue;
        }
        for (t, c) in total.iter_mut().zip(counts) {
            t.observations += c.observations;
            t.indels += c.indels;
        }
    }
    total
}

/// Counts of the homopolymer-length bins, ignoring the base.
fn by_run(cells: &[Counts; CELLS]) -> [Counts; BINS] {
    let mut runs = [Counts::default(); BINS];
    for (i, c) in cells.iter().enumerate() {
        runs[i % BINS].observations += c.observations;
        runs[i % BINS].indels += c.indels;
    }
    runs
}

/// Per (base, run length) cell: the same cautious upper bound as
/// [`phred_table`], with sparse cells shrunk to their run-length bin's rate
/// rather than the global one.
fn phred_cells(cells: &[Counts; CELLS], config: &CalibrationConfig) -> [BinSummary; CELLS] {
    let runs = by_run(cells);
    let n: u64 = runs.iter().map(|c| c.observations).sum();
    let e: u64 = runs.iter().map(|c| c.indels).sum();
    let global = (e as f64 + config.prior_error_rate * config.prior_observations)
        / (n as f64 + config.prior_observations);
    let strength = config.prior_observations;
    let parent: Vec<f64> = runs
        .iter()
        .map(|c| (c.indels as f64 + global * strength) / (c.observations as f64 + strength))
        .collect();
    std::array::from_fn(|i| {
        let c = cells[i];
        let alpha = c.indels as f64 + parent[i % BINS] * strength;
        let beta = (c.observations - c.indels) as f64 + (1.0 - parent[i % BINS]) * strength;
        let mean = alpha / (alpha + beta);
        let sd = ((alpha * beta) / ((alpha + beta).powi(2) * (alpha + beta + 1.0))).sqrt();
        let upper = (mean + 2.0 * sd).clamp(10f64.powf(-(config.max_phred as f64) / 10.0), 1.0);
        BinSummary {
            observations: c.observations,
            indels: c.indels,
            phred: (-10.0 * upper.log10()).floor() as u8,
        }
    })
}

/// BI or BD Phred per fold and cell.
struct PhredTables {
    folds: Vec<[u8; CELLS]>,
    fallback: u8,
}

impl PhredTables {
    fn new(
        folded: &FoldedCounts,
        config: &CalibrationConfig,
    ) -> (Self, [BinSummary; BINS], Vec<BinSummary>) {
        let all = pooled(folded, None);
        let runs = phred_table(&by_run(&all), config);
        let cells = phred_cells(&all, config);
        let folds: Vec<[u8; CELLS]> = if config.context {
            (0..folded.len())
                .map(|f| {
                    let table = phred_cells(&pooled(folded, Some(f)), config);
                    std::array::from_fn(|i| table[i].phred)
                })
                .collect()
        } else {
            let row: [u8; CELLS] = std::array::from_fn(|i| runs[i % BINS].phred);
            vec![row; folded.len()]
        };
        let fallback = if config.context {
            folds.iter().flatten().copied().min().unwrap_or(0)
        } else {
            runs.iter().map(|b| b.phred).min().unwrap_or(0)
        };
        (
            Self { folds, fallback },
            runs,
            if config.context {
                cells.to_vec()
            } else {
                Vec::new()
            },
        )
    }
}

struct ReferenceTile<'a> {
    fa: &'a faidx::Reader,
    targets: &'a [(String, usize)],
    tid: i32,
    start: usize,
    end: usize,
    seq: Vec<u8>,
}

impl<'a> ReferenceTile<'a> {
    fn new(fa: &'a faidx::Reader, targets: &'a [(String, usize)]) -> Self {
        Self {
            fa,
            targets,
            tid: -1,
            start: 0,
            end: 0,
            seq: Vec::new(),
        }
    }

    /// (fold, cell) of the interbase site after `anchor`.
    fn bin(&mut self, tid: i32, anchor: usize) -> Result<Option<(usize, usize)>> {
        let (name, len) = self
            .targets
            .get(tid as usize)
            .ok_or_else(|| anyhow!("invalid reference id {tid}"))?;
        if anchor + 1 >= *len {
            return Ok(None);
        }
        if self.tid != tid || anchor < self.start + FLANK || anchor + FLANK >= self.end {
            let tile_start = anchor / TILE * TILE;
            self.start = tile_start.saturating_sub(FLANK);
            self.end = (tile_start + TILE + FLANK).min(*len);
            self.seq = fetched_tile(self.fa, name, *len, self.start, self.end)?;
            self.tid = tid;
        }
        Ok(
            match (
                context_bin(&self.seq, self.start, anchor),
                context_base(&self.seq, self.start, anchor),
            ) {
                (Some(run), Some(base)) => Some((
                    crate::error_model::fold_of(tid as u32, anchor as u64),
                    base * BINS + run,
                )),
                _ => None,
            },
        )
    }
}

fn tag_valid(r: &Record, tag: &[u8]) -> Result<bool> {
    match r.aux(tag) {
        Ok(Aux::String(s)) => {
            if s.len() == r.seq_len() && s.as_bytes().iter().all(|b| (33..=126).contains(b)) {
                Ok(true)
            } else {
                bail!(
                    "malformed {} tag on read {}",
                    String::from_utf8_lossy(tag),
                    String::from_utf8_lossy(r.qname())
                )
            }
        }
        Ok(_) => bail!(
            "non-string {} tag on read {}",
            String::from_utf8_lossy(tag),
            String::from_utf8_lossy(r.qname())
        ),
        Err(rust_htslib::errors::Error::BamAuxTagNotFound) => Ok(false),
        Err(e) => Err(e.into()),
    }
}

fn add_tags(
    r: &mut Record,
    reference: &mut ReferenceTile<'_>,
    iq: &PhredTables,
    dq: &PhredTables,
) -> Result<(bool, bool)> {
    let add_i = !tag_valid(r, b"BI")?;
    let add_d = !tag_valid(r, b"BD")?;
    if !add_i && !add_d {
        return Ok((false, false));
    }
    let (fallback_i, fallback_d) = (iq.fallback, dq.fallback);
    let mut bi = vec![fallback_i + 33; r.seq_len()];
    let mut bd = vec![fallback_d + 33; r.seq_len()];
    if !r.is_unmapped() && r.tid() >= 0 && r.pos() >= 0 {
        let mut ref_pos = r.pos() as usize;
        let mut query_pos = 0usize;
        for op in &r.cigar() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    for _ in 0..n {
                        if query_pos >= r.seq_len() {
                            bail!("CIGAR exceeds sequence length");
                        }
                        if let Some((fold, cell)) = reference.bin(r.tid(), ref_pos)? {
                            bi[query_pos] = iq.folds[fold][cell] + 33;
                            bd[query_pos] = dq.folds[fold][cell] + 33;
                        }
                        query_pos += 1;
                        ref_pos += 1;
                    }
                }
                Cigar::Ins(n) | Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => (),
            }
        }
        if query_pos != r.seq_len() {
            bail!("CIGAR and sequence length differ");
        }
    }
    if add_i {
        r.push_aux(b"BI", Aux::String(std::str::from_utf8(&bi)?))?;
    }
    if add_d {
        r.push_aux(b"BD", Aux::String(std::str::from_utf8(&bd)?))?;
    }
    Ok((add_i, add_d))
}

fn method(config: &CalibrationConfig) -> &'static str {
    if config.context {
        "context_homopolymer_base_crossfit_v2"
    } else {
        "context_homopolymer_empirical_v1"
    }
}

/// Add empirically calibrated BI/BD tags and a BAM index. The input BAM must
/// have an index and an `@HD SO:coordinate` header; the FASTA needs a `.fai`.
/// The caller retains ownership of the returned summary and may write it as JSON.
pub fn calibrate_bam(
    reference: &Path,
    bam_path: &Path,
    output: &Path,
    config: &CalibrationConfig,
) -> Result<CalibrationSummary> {
    validate_config(config)?;
    if bam_path == output {
        bail!("input and output BAM paths must differ");
    }
    let fai = PathBuf::from(format!("{}.fai", reference.display()));
    if !fai.is_file() {
        bail!("indel calibration requires FASTA index {}", fai.display());
    }
    let fa = faidx::Reader::from_path(reference).context("opening indexed FASTA")?;
    let reader = bam::IndexedReader::from_path(bam_path)
        .context("indel calibration requires an indexed BAM")?;
    let header = reader.header().clone();
    let hd = header
        .as_bytes()
        .split(|&b| b == b'\n')
        .find(|line| line.starts_with(b"@HD"));
    if !hd.is_some_and(|line| {
        line.split(|&b| b == b'\t')
            .any(|field| field == b"SO:coordinate")
    }) {
        bail!("indel calibration requires @HD SO:coordinate");
    }
    let targets: Vec<_> = header
        .target_names()
        .iter()
        .enumerate()
        .map(|(tid, bytes)| {
            Ok((
                String::from_utf8(bytes.to_vec())?,
                header.target_len(tid as u32).unwrap_or(0) as usize,
            ))
        })
        .collect::<Result<_>>()?;
    if targets.iter().any(|(_, len)| *len == 0) {
        bail!("BAM has a reference with zero or unknown length");
    }
    let (ins, del, excluded_high_alt_loci, excluded_depth_loci, training_loci) =
        estimate(&fa, bam_path, &targets, config)?;
    if training_loci == 0 {
        bail!("no usable reference observations for indel calibration");
    }
    let (insertion_tables, insertion_bins, insertion_cells) = PhredTables::new(&ins, config);
    let (deletion_tables, deletion_bins, deletion_cells) = PhredTables::new(&del, config);
    let mut out_header = bam::Header::from_template(&header);
    out_header.push_comment(
        format!(
            "minorcall_indel_calibration={}; BI/BD only; not LoFreq Dindel or ai/ad",
            method(config)
        )
        .as_bytes(),
    );
    out_header.push_comment(format!(
        "minorcall_indel_calibration_parameters=min_mapq:{},max_depth:{},min_alt_count:{},min_alt_fraction:{},prior_error_rate:{},prior_observations:{},max_phred:{},context:{}",
        config.min_mapq, config.max_depth, config.min_alt_count, config.min_alt_fraction,
        config.prior_error_rate, config.prior_observations, config.max_phred, config.context
    ).as_bytes());
    let mut writer = bam::Writer::from_path(output, &out_header, bam::Format::Bam)
        .with_context(|| format!("creating {}", output.display()))?;
    let mut reference_tile = ReferenceTile::new(&fa, &targets);
    let (mut records_written, mut bi_added, mut bd_added) = (0, 0, 0);
    // IndexedReader is positioned for random access, so use a fresh sequential
    // reader to guarantee that unmapped and trailing records are retained.
    let mut sequential = bam::Reader::from_path(bam_path)?;
    for record in sequential.records() {
        let mut record = record?;
        let (i, d) = add_tags(
            &mut record,
            &mut reference_tile,
            &insertion_tables,
            &deletion_tables,
        )?;
        writer.write(&record)?;
        records_written += 1;
        bi_added += u64::from(i);
        bd_added += u64::from(d);
    }
    drop(writer);
    let index_type = if targets.iter().any(|(_, len)| *len >= 1 << 29) {
        bam::index::Type::Csi(14)
    } else {
        bam::index::Type::Bai
    };
    bam::index::build(output, None, index_type, 1).context("indexing calibrated BAM")?;
    let output_index = PathBuf::from(format!(
        "{}{}",
        output.display(),
        if targets.iter().any(|(_, len)| *len >= 1 << 29) {
            ".csi"
        } else {
            ".bai"
        }
    ));
    if !output_index.exists() {
        bail!("BAM index was not created: {}", output_index.display());
    }
    Ok(CalibrationSummary {
        method: method(config),
        config: config.clone(),
        insertion_bins,
        deletion_bins,
        insertion_cells,
        deletion_cells,
        excluded_high_alt_loci,
        excluded_depth_loci,
        training_loci,
        records_written,
        bi_added,
        bd_added,
        output_bam: fs::canonicalize(output).unwrap_or_else(|_| output.to_path_buf()),
        output_index: fs::canonicalize(&output_index).unwrap_or(output_index),
        temporary_output_removed: false,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Cigar, CigarString};
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn homopolymer_bins_span_site() {
        assert_eq!(context_bin(b"ACAAAAATG", 0, 3), Some(4));
        assert_eq!(context_bin(b"ACAAAAATG", 0, 1), Some(4));
        assert_eq!(context_bin(b"ACNG", 0, 1), None);
    }

    #[test]
    fn sparse_data_stays_conservative() {
        let config = CalibrationConfig::default();
        let empty = phred_table(&[Counts::default(); BINS], &config);
        assert!(empty.iter().all(|b| b.phred <= 20));
        let mut counts = [Counts::default(); BINS];
        counts[0] = Counts {
            observations: 1_000_000,
            indels: 50,
        };
        let estimated = phred_table(&counts, &config);
        assert!(estimated[0].phred <= config.max_phred);
        assert!(estimated[0].phred > empty[0].phred);
        assert!(estimated[1].phred < estimated[0].phred);
    }

    #[test]
    fn base_identity_splits_cells_and_leaves_one_fold_out() {
        assert_eq!(context_base(b"ACGT", 0, 1), Some(2));
        assert_eq!(context_base(b"ACNT", 0, 1), None);
        let config = CalibrationConfig {
            context: true,
            ..CalibrationConfig::default()
        };
        // Deleting a G (base 2) at run length 1 is 20x as likely as other bases.
        let mut folded = vec![[Counts::default(); CELLS]; crate::error_model::FOLDS];
        for f in &mut folded {
            for base in 0..BASES {
                f[base * BINS] = Counts {
                    observations: 200_000,
                    indels: if base == 2 { 400 } else { 20 },
                };
            }
        }
        let (tables, runs, cells) = PhredTables::new(&folded, &config);
        assert!(cells[2 * BINS].phred + 8 < cells[0].phred, "{cells:?}");
        assert!(runs[0].phred > cells[2 * BINS].phred);
        // Each fold's table is built without its own counts: giving one fold a
        // hotspot leaves that fold's table unaffected by it.
        folded[3][0].indels += 5_000;
        let (hot, _, _) = PhredTables::new(&folded, &config);
        assert_eq!(hot.folds[3][0], tables.folds[3][0]);
        assert!(hot.folds[0][0] < tables.folds[0][0]);
        // Sparse cells fall back to their run-length bin, not to zero data.
        let empty = vec![[Counts::default(); CELLS]; crate::error_model::FOLDS];
        assert!(PhredTables::new(&empty, &config).0.folds[0]
            .iter()
            .all(|&q| q <= 20));
    }

    #[test]
    fn bam_round_trip_preserves_tags_and_writes_index() -> Result<()> {
        let suffix = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "minorcall-calibration-{}-{suffix}",
            std::process::id()
        ));
        fs::create_dir_all(&dir)?;
        let reference = dir.join("ref.fa");
        let bam_path = dir.join("reads.bam");
        let output = dir.join("calibrated.bam");
        let seq = b"ACGT".repeat(20);
        fs::write(&reference, [b">chr1\n".as_slice(), &seq, b"\n"].concat())?;
        fs::write(
            format!("{}.fai", reference.display()),
            "chr1\t80\t6\t80\t81\n",
        )?;
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"HD")
                .push_tag(b"VN", "1.6")
                .push_tag(b"SO", "coordinate"),
        );
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 80),
        );
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam)?;
        for i in 0..4 {
            let mut r = Record::new();
            let qname = format!("read{i}");
            if i == 0 {
                r.set(
                    qname.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(20)])),
                    &seq[0..20],
                    &[30; 20],
                );
            } else {
                let read_seq = [&seq[0..5], b"T", &seq[5..20]].concat();
                r.set(
                    qname.as_bytes(),
                    Some(&CigarString(vec![
                        Cigar::Match(5),
                        Cigar::Ins(1),
                        Cigar::Match(15),
                    ])),
                    &read_seq,
                    &[30; 21],
                );
            }
            r.set_tid(0);
            r.set_pos(0);
            r.set_mapq(60);
            r.push_aux(b"NM", Aux::I32(0))?;
            if i == 0 {
                r.push_aux(b"BI", Aux::String("????????????????????"))?;
            }
            writer.write(&r)?;
        }
        drop(writer);
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1)?;
        let summary = calibrate_bam(
            &reference,
            &bam_path,
            &output,
            &CalibrationConfig::default(),
        )?;
        assert_eq!(summary.records_written, 4);
        assert_eq!(summary.bi_added, 3);
        assert_eq!(summary.bd_added, 4);
        assert!(summary.training_loci > 0);
        assert_eq!(summary.excluded_high_alt_loci, 1);
        assert!(summary.output_index.exists());
        let mut observed = bam::Reader::from_path(&output)?;
        let records: Vec<_> = observed
            .records()
            .collect::<rust_htslib::errors::Result<_>>()?;
        assert_eq!(records.len(), 4);
        for (i, r) in records.iter().enumerate() {
            assert!(matches!(r.aux(b"NM")?, Aux::I32(0)));
            assert!(matches!(r.aux(b"BD")?, Aux::String(s) if s.len() == r.seq_len()));
            assert!(matches!(r.aux(b"BI")?, Aux::String(s) if s.len() == r.seq_len()));
            if i == 0 {
                assert!(matches!(r.aux(b"BI")?, Aux::String("????????????????????")));
            }
        }
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
