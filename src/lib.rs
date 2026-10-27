//! `minorcall`: a single-sample, quality-aware SNV caller.
//!
//! The public entry point [`call_to_vcf`] reads a coordinate-sorted indexed BAM
//! and reference FASTA, then writes VCFv4.5. Its statistical null follows the
//! LoFreq 2.1.5 SNV construction: every usable observation contributes its own
//! base-call, mapping, and alignment error terms to an allele-count
//! Poisson-binomial tail. This is a source-informed reimplementation, not a
//! claim of LoFreq parity. See README for preparation and differences.

pub mod stats;

use anyhow::{anyhow, bail, Context, Result};
use rust_htslib::bam::record::{Aux, Record};
use rust_htslib::{bam, bam::Read};
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::ffi::CString;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

type Reference = HashMap<String, Vec<u8>>;

/// Where the base-alignment uncertainty term comes from.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AlignmentMode {
    /// Compute extended htslib BAQ on each read and separate its added error
    /// from the original base-call error. This differs from LoFreq's `lb` BAQ.
    HtslibBaq,
    /// Use the `lb:Z` phred alignment qualities made by `lofreq alnqual`.
    /// Reads lacking a valid tag are excluded and counted in the summary.
    LofreqLb,
}

/// Fixed policy for one run. All tests and thresholds are written in the VCF.
#[derive(Clone, Debug)]
pub struct CallerConfig {
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub min_depth: usize,
    pub min_alt_count: usize,
    pub alpha: f64,
    pub strand_alpha: f64,
    /// The pileup fails explicitly at this depth; it never silently downsamples.
    pub max_depth: usize,
    pub alignment_mode: AlignmentMode,
    pub exclude_duplicates: bool,
}

impl Default for CallerConfig {
    fn default() -> Self {
        Self {
            min_mapq: 20,
            min_baseq: 10,
            min_depth: 10,
            min_alt_count: 2,
            alpha: 0.05,
            strand_alpha: 0.001,
            max_depth: 1_000_000,
            alignment_mode: AlignmentMode::HtslibBaq,
            exclude_duplicates: true,
        }
    }
}

/// Run-level counters. Candidate and filter evidence is also retained in VCF INFO.
#[derive(Clone, Debug, Default, Serialize)]
pub struct CallSummary {
    pub callable_reference_bases: u64,
    pub visited_sites: u64,
    pub candidate_alleles: u64,
    pub pass_alleles: u64,
    pub skipped_quality_observations: u64,
    pub filtered_alignments: u64,
    pub missing_base_qualities: u64,
    pub missing_mapping_qualities: u64,
    pub low_base_qualities: u64,
    pub low_mapping_qualities: u64,
    pub missing_alignment_qualities: u64,
    pub ambiguous_read_bases: u64,
    pub usable_observations: u64,
    pub discordant_overlaps: u64,
}

#[derive(Clone)]
struct Observation {
    base: u8,
    bq: u8,
    mq: u8,
    alignment_error: f64,
    reverse: bool,
}

impl Observation {
    fn error_probability(&self) -> f64 {
        let base = phred_error(self.bq);
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - base) * (1.0 - mapping) * (1.0 - self.alignment_error)
    }
    fn alignment_phred(&self) -> f64 {
        if self.alignment_error <= 0.0 {
            99.0
        } else if self.alignment_error >= 1.0 {
            0.0
        } else {
            (-10.0 * self.alignment_error.log10()).min(99.0)
        }
    }
}

fn phred_error(q: u8) -> f64 {
    10f64.powf(-(q as f64) / 10.0)
}

#[derive(Clone, Hash, PartialEq, Eq, PartialOrd, Ord)]
struct ReadKey {
    qname: Vec<u8>,
    pos: i64,
    flags: u16,
    tid: i32,
    cigar: String,
}
#[derive(Hash, PartialEq, Eq)]
struct MoleculeKey {
    qname: Vec<u8>,
    read_group: Option<Vec<u8>>,
    unpaired_start: Option<i64>,
}
impl ReadKey {
    fn from_record(r: &Record) -> Self {
        Self {
            qname: r.qname().to_vec(),
            pos: r.pos(),
            flags: r.flags(),
            tid: r.tid(),
            cigar: r.cigar().to_string(),
        }
    }
}

struct CachedAlignment {
    errors: Vec<Option<f64>>,
    end: u64,
}
#[derive(Default)]
struct AlignmentCache {
    by_read: HashMap<ReadKey, CachedAlignment>,
    by_end: BTreeMap<u64, Vec<ReadKey>>,
}
impl AlignmentCache {
    fn expire(&mut self, pos: u64) {
        while self
            .by_end
            .first_key_value()
            .is_some_and(|(&end, _)| end <= pos)
        {
            let (_, keys) = self.by_end.pop_first().expect("first key exists");
            for key in keys {
                self.by_read.remove(&key);
            }
        }
    }
    fn error(
        &mut self,
        r: &Record,
        qpos: usize,
        reference: &CString,
        reference_len: usize,
        mode: AlignmentMode,
    ) -> Result<Option<f64>> {
        let key = ReadKey::from_record(r);
        if !self.by_read.contains_key(&key) {
            let errors = alignment_errors(r, reference, reference_len, mode)?;
            let end = r.cigar().end_pos().max(r.pos()) as u64;
            self.by_end.entry(end).or_default().push(key.clone());
            self.by_read
                .insert(key.clone(), CachedAlignment { errors, end });
        }
        Ok(self.by_read.get(&key).and_then(|x| {
            debug_assert!(x.end >= r.pos() as u64);
            x.errors.get(qpos).copied().flatten()
        }))
    }
}

fn alignment_errors(
    r: &Record,
    reference: &CString,
    reference_len: usize,
    mode: AlignmentMode,
) -> Result<Vec<Option<f64>>> {
    match mode {
        AlignmentMode::LofreqLb => {
            let Aux::String(s) = (match r.aux(b"lb") {
                Ok(x) => x,
                Err(_) => return Ok(vec![None; r.seq_len()]),
            }) else {
                return Ok(vec![None; r.seq_len()]);
            };
            let bytes = s.as_bytes();
            if bytes.len() != r.seq_len() {
                return Ok(vec![None; r.seq_len()]);
            }
            Ok(bytes
                .iter()
                .map(|&b| {
                    if !(33..=126).contains(&b) {
                        None
                    } else {
                        Some(phred_error(b - 33))
                    }
                })
                .collect())
        }
        AlignmentMode::HtslibBaq => {
            let mut copy = r.clone();
            // htslib computes extended BAQ on a private record clone. BQ stores
            // the offset between original BQ and adjusted BAQ (ASCII +64).
            let rc = unsafe {
                rust_htslib::htslib::sam_prob_realn(
                    copy.inner_mut() as *mut _,
                    reference.as_ptr(),
                    reference_len as i64,
                    2,
                )
            };
            if rc != 0 && rc != -3 {
                return Ok(vec![None; r.seq_len()]);
            }
            let Aux::String(s) = (match copy.aux(b"BQ") {
                Ok(x) => x,
                Err(_) => return Ok(vec![None; r.seq_len()]),
            }) else {
                return Ok(vec![None; r.seq_len()]);
            };
            let offsets = s.as_bytes();
            let qualities = copy.qual();
            if offsets.len() != r.seq_len() || qualities.len() != r.seq_len() {
                return Ok(vec![None; r.seq_len()]);
            }
            Ok(offsets
                .iter()
                .zip(qualities)
                .map(|(&offset, &raw_q)| {
                    if raw_q == 255 || offset < 64 {
                        return None;
                    }
                    let adjusted = raw_q.saturating_sub(offset - 64);
                    let pb = phred_error(raw_q);
                    let pj = phred_error(adjusted);
                    let pa = if pb >= 1.0 {
                        0.0
                    } else {
                        ((pj - pb) / (1.0 - pb)).clamp(0.0, 1.0)
                    };
                    Some(pa)
                })
                .collect())
        }
    }
}

#[derive(Default)]
struct Intervals(HashMap<String, Vec<(u64, u64)>>);
impl Intervals {
    fn read(path: &Path, reference: &HashMap<String, Vec<u8>>) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("opening BED {}", path.display()))?;
        let mut result = Self::default();
        for (line_no, line) in BufReader::new(f).lines().enumerate() {
            let line = line?;
            let line = line.trim();
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                continue;
            }
            let fields: Vec<_> = line.split_whitespace().collect();
            if fields.len() < 3 {
                bail!(
                    "{}:{}: BED requires at least three columns",
                    path.display(),
                    line_no + 1
                );
            }
            let len = reference
                .get(fields[0])
                .ok_or_else(|| {
                    anyhow!(
                        "{}:{}: BED contig {} absent from FASTA",
                        path.display(),
                        line_no + 1,
                        fields[0]
                    )
                })?
                .len() as u64;
            let start: u64 = fields[1].parse().with_context(|| {
                format!("{}:{}: invalid BED start", path.display(), line_no + 1)
            })?;
            let end: u64 = fields[2]
                .parse()
                .with_context(|| format!("{}:{}: invalid BED end", path.display(), line_no + 1))?;
            if start >= end || end > len {
                bail!(
                    "{}:{}: BED interval outside contig or empty",
                    path.display(),
                    line_no + 1
                );
            }
            result
                .0
                .entry(fields[0].to_owned())
                .or_default()
                .push((start, end));
        }
        for intervals in result.0.values_mut() {
            intervals.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::new();
            for &(start, end) in intervals.iter() {
                if let Some(last) = merged.last_mut() {
                    if start <= last.1 {
                        last.1 = last.1.max(end);
                        continue;
                    }
                }
                merged.push((start, end));
            }
            *intervals = merged;
        }
        Ok(result)
    }
    fn contains(&self, contig: &str, pos: u64) -> bool {
        let Some(intervals) = self.0.get(contig) else {
            return false;
        };
        let i = intervals.partition_point(|&(start, _)| start <= pos);
        i > 0 && pos < intervals[i - 1].1
    }
}

fn read_fasta(path: &Path) -> Result<(Vec<String>, Reference)> {
    let f = File::open(path).with_context(|| format!("opening FASTA {}", path.display()))?;
    let mut order = Vec::new();
    let mut sequences: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current: Option<String> = None;
    for (line_no, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let id = h.split_whitespace().next().unwrap_or("");
            if id.is_empty()
                || !id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
            {
                bail!(
                    "{}:{}: FASTA contig ID must contain only ASCII letters, digits, underscore, dot, or hyphen",
                    path.display(),
                    line_no + 1
                );
            }
            if sequences.contains_key(id) {
                bail!("duplicate FASTA contig {id}");
            }
            order.push(id.to_owned());
            sequences.insert(id.to_owned(), Vec::new());
            current = Some(id.to_owned());
        } else {
            let id = current.as_ref().ok_or_else(|| {
                anyhow!("{}:{}: sequence before header", path.display(), line_no + 1)
            })?;
            let seq = sequences.get_mut(id).expect("current contig exists");
            for b in line.bytes().filter(|b| !b.is_ascii_whitespace()) {
                if !b.is_ascii_alphabetic() {
                    bail!("{}:{}: invalid FASTA base", path.display(), line_no + 1);
                }
                seq.push(b.to_ascii_uppercase());
            }
        }
    }
    if order.is_empty() {
        bail!("empty FASTA");
    }
    Ok((order, sequences))
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

fn candidate_test(probs: &[f64], count: usize) -> (f64, &'static str) {
    if probs.len().saturating_mul(count) <= 20_000_000 {
        (
            stats::poisson_binomial_tail(probs, count).max(1e-300),
            "EXACT",
        )
    } else {
        (
            stats::chernoff_upper(probs, count).max(1e-300),
            "CHERNOFF_UPPER",
        )
    }
}

fn write_header(
    out: &mut impl Write,
    order: &[String],
    reference: &HashMap<String, Vec<u8>>,
    ntests: u64,
    sample: &str,
    cfg: &CallerConfig,
) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.5")?;
    writeln!(out, "##source=minorcall-0.1.0")?;
    writeln!(
        out,
        "##minorcall_alignment_mode={}",
        match cfg.alignment_mode {
            AlignmentMode::HtslibBaq => "htslib_extended_BAQ",
            AlignmentMode::LofreqLb => "lofreq_lb",
        }
    )?;
    writeln!(out, "##minorcall_bonferroni_tests={ntests}")?;
    writeln!(out, "##minorcall_min_mapq={}", cfg.min_mapq)?;
    writeln!(out, "##minorcall_min_baseq={}", cfg.min_baseq)?;
    writeln!(out, "##minorcall_min_depth={}", cfg.min_depth)?;
    writeln!(out, "##minorcall_min_alt_count={}", cfg.min_alt_count)?;
    writeln!(out, "##minorcall_alpha={}", cfg.alpha)?;
    writeln!(out, "##minorcall_strand_alpha={}", cfg.strand_alpha)?;
    writeln!(
        out,
        "##minorcall_overlap_policy=collapse_agreeing_mates_discard_discordant"
    )?;
    for id in order {
        writeln!(out, "##contig=<ID={id},length={}>", reference[id].len())?;
    }
    let infos = [
        (
            "DP",
            "1",
            "Integer",
            "Usable molecule depth after overlap collapse",
        ),
        (
            "AD",
            "R",
            "Integer",
            "Reference then listed alternate molecule depths; excludes other alleles",
        ),
        (
            "OD",
            "1",
            "Integer",
            "Depth of other observed alleles at this site",
        ),
        (
            "AF",
            "A",
            "Float",
            "Alternate molecule fraction among usable molecules",
        ),
        (
            "PERR",
            "A",
            "Float",
            "Upper-tail probability or conservative bound under the sequencing-error null",
        ),
        (
            "PCORR",
            "A",
            "Float",
            "Bonferroni-corrected PERR capped at one",
        ),
        (
            "PMETHOD",
            "A",
            "String",
            "EXACT Poisson-binomial tail or CHERNOFF_UPPER bound",
        ),
        (
            "SBP",
            "A",
            "Float",
            "Two-sided Fisher strand-bias p-value against reference molecules",
        ),
        (
            "SAF",
            "A",
            "Integer",
            "Forward-strand alternate molecule count",
        ),
        (
            "SAR",
            "A",
            "Integer",
            "Reverse-strand alternate molecule count",
        ),
        (
            "MBQ",
            "A",
            "Float",
            "Mean alternate base-call Phred quality",
        ),
        ("MMQ", "A", "Float", "Mean alternate mapping Phred quality"),
        (
            "MAQ",
            "A",
            "Float",
            "Mean alternate alignment-contribution Phred quality",
        ),
        (
            "AS_FILTER",
            "A",
            "String",
            "Per-alternate filters joined with ampersands; PASS means all tests passed",
        ),
    ];
    for (id, number, typ, description) in infos {
        writeln!(
            out,
            "##INFO=<ID={id},Number={number},Type={typ},Description=\"{description}\">"
        )?;
    }
    for (id, number, typ, description) in [
        ("DP", "1", "Integer", "Usable molecule depth"),
        (
            "AD",
            "R",
            "Integer",
            "Reference then listed alternate molecule depths; excludes other alleles",
        ),
        (
            "OD",
            "1",
            "Integer",
            "Depth of other observed alleles at this site",
        ),
        ("AF", "A", "Float", "Alternate molecule fraction"),
    ] {
        writeln!(
            out,
            "##FORMAT=<ID={id},Number={number},Type={typ},Description=\"{description}\">"
        )?;
    }
    let filters = [
        (
            "LOW_DEPTH",
            "Usable molecule depth is below the configured minimum",
        ),
        (
            "LOW_ALT",
            "Alternate molecule count is below the configured minimum",
        ),
        (
            "ERROR_TEST",
            "Bonferroni-corrected sequencing-error test exceeds alpha",
        ),
        (
            "STRAND_BIAS",
            "Two-sided Fisher strand-bias p-value is below strand alpha",
        ),
        (
            "STAT_UNRESOLVED",
            "Conservative statistical bound cannot decide significance",
        ),
    ];
    for (id, description) in filters {
        writeln!(out, "##FILTER=<ID={id},Description=\"{description}\">")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    )?;
    Ok(())
}

/// Call SNVs and write a plain VCFv4.5. `targets` and `primers` are BED3 files
/// with zero-based half-open coordinates. Primers mask all listed positions.
/// The BAM must be coordinate sorted and indexed. No genotype is inferred.
pub fn call_to_vcf(
    reference_path: &Path,
    bam_path: &Path,
    output_path: &Path,
    targets_path: Option<&Path>,
    primers_path: Option<&Path>,
    sample: &str,
    cfg: &CallerConfig,
) -> Result<CallSummary> {
    if output_path
        .extension()
        .is_some_and(|x| x == "gz" || x == "bcf")
    {
        bail!("this CLI writes plain VCF; use bcftools view to convert to BGZF VCF or BCF");
    }
    if !(cfg.alpha > 0.0 && cfg.alpha <= 1.0 && cfg.strand_alpha > 0.0 && cfg.strand_alpha <= 1.0)
        || cfg.min_depth == 0
        || cfg.min_alt_count == 0
        || cfg.max_depth < 2
        || cfg.max_depth > u32::MAX as usize
    {
        bail!("invalid alpha, strand-alpha, depth, alternate-count, or max-depth setting");
    }
    if sample.is_empty()
        || !sample
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
    {
        bail!("sample name must contain only ASCII letters, digits, underscore, dot, or hyphen");
    }
    let (order, reference) = read_fasta(reference_path)?;
    let targets = targets_path
        .map(|p| Intervals::read(p, &reference))
        .transpose()?;
    let primers = primers_path
        .map(|p| Intervals::read(p, &reference))
        .transpose()?
        .unwrap_or_default();
    let mut summary = CallSummary::default();
    for id in &order {
        for (pos, &base) in reference[id].iter().enumerate() {
            let pos = pos as u64;
            if is_acgt(base)
                && targets.as_ref().is_none_or(|x| x.contains(id, pos))
                && !primers.contains(id, pos)
            {
                summary.callable_reference_bases += 1;
            }
        }
    }
    if summary.callable_reference_bases == 0 {
        bail!("no callable A/C/G/T reference bases after target and primer intervals");
    }
    let ntests = summary
        .callable_reference_bases
        .checked_mul(3)
        .ok_or_else(|| anyhow!("too many tests"))?;
    let mut bam = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
    let header = bam.header().to_owned();
    let header_text = String::from_utf8_lossy(header.as_bytes());
    if !header_text
        .lines()
        .any(|x| x.starts_with("@HD") && x.split('\t').any(|f| f == "SO:coordinate"))
    {
        bail!("BAM header must declare SO:coordinate");
    }
    for tid in 0..header.target_count() {
        let id = std::str::from_utf8(header.tid2name(tid)).context("non-UTF8 BAM contig name")?;
        let Some(seq) = reference.get(id) else {
            bail!("BAM contig {id} absent from FASTA");
        };
        if header.target_len(tid) != Some(seq.len() as u64) {
            bail!("BAM and FASTA lengths differ for {id}");
        }
    }
    let mut out = BufWriter::new(
        File::create(output_path).with_context(|| format!("creating {}", output_path.display()))?,
    );
    write_header(&mut out, &order, &reference, ntests, sample, cfg)?;
    for id in &order {
        let Some(tid) = header.tid(id.as_bytes()) else {
            continue;
        };
        let seq = &reference[id];
        let reference_c = CString::new(seq.as_slice()).context("NUL byte in reference")?;
        bam.fetch((tid, 0, seq.len() as i64))
            .with_context(|| format!("fetching {id}"))?;
        let mut pileups = bam.pileup();
        pileups.set_max_depth(cfg.max_depth as u32);
        let mut cache = AlignmentCache::default();
        for pileup in pileups {
            let pileup = pileup.with_context(|| format!("reading pileup for {id}"))?;
            let pos = pileup.pos() as u64;
            if pos as usize >= seq.len() {
                bail!("BAM pileup outside FASTA contig {id}");
            }
            if pileup.depth() as usize >= cfg.max_depth {
                bail!(
                    "pileup at {id}:{} reached --max-depth {}; refusing possible truncation",
                    pos + 1,
                    cfg.max_depth
                );
            }
            cache.expire(pos);
            let ref_base = seq[pos as usize];
            if !is_acgt(ref_base)
                || targets.as_ref().is_some_and(|x| !x.contains(id, pos))
                || primers.contains(id, pos)
            {
                continue;
            }
            summary.visited_sites += 1;
            let mut molecules: HashMap<MoleculeKey, Observation> = HashMap::new();
            let mut conflicts: HashSet<MoleculeKey> = HashSet::new();
            for aln in pileup.alignments() {
                let Some(qpos) = aln.qpos() else {
                    continue;
                };
                let rec = aln.record();
                if rec.is_unmapped()
                    || rec.is_secondary()
                    || rec.is_supplementary()
                    || rec.is_quality_check_failed()
                    || (cfg.exclude_duplicates && rec.is_duplicate())
                {
                    summary.filtered_alignments += 1;
                    continue;
                }
                if rec.mapq() == 255 {
                    summary.missing_mapping_qualities += 1;
                    summary.skipped_quality_observations += 1;
                    continue;
                }
                if rec.mapq() < cfg.min_mapq {
                    summary.low_mapping_qualities += 1;
                    summary.skipped_quality_observations += 1;
                    continue;
                }
                let read_seq = rec.seq().as_bytes();
                let qualities = rec.qual();
                if qpos >= read_seq.len() || qpos >= qualities.len() {
                    bail!("malformed CIGAR/query length at {id}:{}", pos + 1);
                }
                let base = read_seq[qpos].to_ascii_uppercase();
                let bq = qualities[qpos];
                if !is_acgt(base) {
                    summary.ambiguous_read_bases += 1;
                    continue;
                }
                if bq == 255 {
                    summary.missing_base_qualities += 1;
                    summary.skipped_quality_observations += 1;
                    continue;
                }
                if bq < cfg.min_baseq {
                    summary.low_base_qualities += 1;
                    summary.skipped_quality_observations += 1;
                    continue;
                }
                let Some(alignment_error) =
                    cache.error(&rec, qpos, &reference_c, seq.len(), cfg.alignment_mode)?
                else {
                    summary.missing_alignment_qualities += 1;
                    summary.skipped_quality_observations += 1;
                    continue;
                };
                let molecule = MoleculeKey {
                    qname: rec.qname().to_vec(),
                    read_group: match rec.aux(b"RG") {
                        Ok(Aux::String(group)) => Some(group.as_bytes().to_vec()),
                        _ => None,
                    },
                    unpaired_start: if rec.is_paired() {
                        None
                    } else {
                        Some(rec.pos())
                    },
                };
                if conflicts.contains(&molecule) {
                    continue;
                }
                let observation = Observation {
                    base,
                    bq,
                    mq: rec.mapq(),
                    alignment_error,
                    reverse: rec.is_reverse(),
                };
                if let Some(existing) = molecules.get_mut(&molecule) {
                    if existing.base != observation.base {
                        molecules.remove(&molecule);
                        conflicts.insert(molecule);
                        summary.discordant_overlaps += 1;
                    } else if observation.error_probability() < existing.error_probability() {
                        *existing = observation;
                    }
                } else {
                    molecules.insert(molecule, observation);
                }
            }
            if molecules.is_empty() {
                continue;
            }
            let observations: Vec<_> = molecules.into_values().collect();
            let depth = observations.len();
            summary.usable_observations += depth as u64;
            let probs: Vec<f64> = observations
                .iter()
                .map(Observation::error_probability)
                .collect();
            let ref_observations: Vec<_> =
                observations.iter().filter(|o| o.base == ref_base).collect();
            let ref_fw = ref_observations.iter().filter(|o| !o.reverse).count();
            let ref_rv = ref_observations.len() - ref_fw;
            // Each ALT gets its own biallelic record so a low-support noise
            // allele cannot filter a valid allele at the same position.
            // OD keeps total DP explicit when other alleles are present.
            for alt in [b'A', b'C', b'G', b'T']
                .into_iter()
                .filter(|&a| a != ref_base)
            {
                let support: Vec<_> = observations.iter().filter(|o| o.base == alt).collect();
                if support.is_empty() {
                    continue;
                }
                summary.candidate_alleles += 1;
                let count = support.len();
                let forward = support.iter().filter(|o| !o.reverse).count();
                let reverse = count - forward;
                let (p, method) = candidate_test(&probs, count);
                let corrected = (p * ntests as f64).min(1.0);
                let strand_p = stats::fisher_two_sided(ref_fw, ref_rv, forward, reverse);
                let mut filters = Vec::new();
                if depth < cfg.min_depth {
                    filters.push("LOW_DEPTH");
                }
                if count < cfg.min_alt_count {
                    filters.push("LOW_ALT");
                }
                if method == "CHERNOFF_UPPER" && corrected > cfg.alpha {
                    filters.push("STAT_UNRESOLVED");
                } else if corrected > cfg.alpha {
                    filters.push("ERROR_TEST");
                }
                if strand_p < cfg.strand_alpha {
                    filters.push("STRAND_BIAS");
                }
                if filters.is_empty() {
                    summary.pass_alleles += 1;
                }
                let avg = |f: fn(&Observation) -> f64| {
                    support.iter().map(|o| f(o)).sum::<f64>() / count as f64
                };
                filters.sort_unstable();
                let filter = if filters.is_empty() {
                    "PASS".to_owned()
                } else {
                    filters.join(";")
                };
                let other_depth = depth - ref_observations.len() - count;
                let allele_fraction = format!("{:.8e}", count as f64 / depth as f64);
                let info = format!(
                    "DP={depth};AD={},{};OD={other_depth};AF={allele_fraction};PERR={:.8e};PCORR={:.8e};PMETHOD={method};SBP={:.8e};SAF={forward};SAR={reverse};MBQ={:.2};MMQ={:.2};MAQ={:.2};AS_FILTER={}",
                    ref_observations.len(), count, p, corrected, strand_p,
                    avg(|o| o.bq as f64), avg(|o| o.mq as f64),
                    avg(Observation::alignment_phred),
                    if filter == "PASS" { "PASS".to_owned() } else { filter.replace(';', "&") }
                );
                writeln!(
                    out,
                    "{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\tDP:AD:OD:AF\t{depth}:{},{}:{other_depth}:{allele_fraction}",
                    pos + 1, ref_base as char, alt as char, ref_observations.len(), count
                )?;
            }
        }
    }
    out.flush()?;
    if cfg.alignment_mode == AlignmentMode::LofreqLb
        && summary.usable_observations == 0
        && summary.missing_alignment_qualities > 0
    {
        drop(out);
        let _ = std::fs::remove_file(output_path);
        bail!("no usable lb alignment qualities found; run lofreq alnqual on the BAM or use --alignment-mode htslib");
    }
    Ok(summary)
}
