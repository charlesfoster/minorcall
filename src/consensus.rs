//! Consensus genome construction from VCF/VCF.GZ/BCF calls with optional BAM depth masking.
//!
//! Applies calibrated alleles (`INFO/AFALL`, `INFO/AF`, `FORMAT/AF`, `FORMAT/GT`, or `1.0` for bare
//! VCFs) on top of a reference FASTA, masks low-depth or BED-specified intervals, optionally
//! emits frequency-driven IUPAC ambiguity codes, and optionally writes a UCSC `--chain` liftover
//! file.

use anyhow::{bail, Context, Result};
use rust_htslib::{
    bam::{self, Read as BamRead},
    bcf::{header::HeaderRecord, Read as BcfRead},
};
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const LINE_WIDTH: usize = 80;
const AF_EPS: f64 = 1e-6;
const UNCALLED_DIFF_MIN_DEPTH: u32 = 10;
const UNCALLED_DIFF_MIN_COUNT: u32 = 5;
const UNCALLED_DIFF_MIN_FRAC: f64 = 0.80;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum MaskChar {
    #[default]
    N,
    Dash,
    Lower,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum AmbiguousIndel {
    #[default]
    Skip,
    Mask,
}

pub struct ConsensusConfig {
    pub bam: Option<PathBuf>,
    pub mask: Option<PathBuf>,
    pub primers: Option<PathBuf>,
    pub chain: Option<PathBuf>,
    pub min_af: f64,
    pub indel_min_af: Option<f64>,
    pub no_indels: bool,
    pub include_filtered: bool,
    pub min_depth: usize,
    pub iupac_min_af: Option<f64>,
    pub ambiguous_indel: AmbiguousIndel,
    pub mask_char: MaskChar,
    pub trim_ns: bool,
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub exclude_duplicates: bool,
    pub long_reads: bool,
    pub name: Option<String>,
    pub prefix: Option<String>,
    pub threads: usize,
}

impl Default for ConsensusConfig {
    fn default() -> Self {
        Self {
            bam: None,
            mask: None,
            primers: None,
            chain: None,
            min_af: 0.5,
            indel_min_af: None,
            no_indels: false,
            include_filtered: false,
            min_depth: 10,
            iupac_min_af: None,
            ambiguous_indel: AmbiguousIndel::default(),
            mask_char: MaskChar::default(),
            trim_ns: false,
            min_mapq: 20,
            min_baseq: 20,
            exclude_duplicates: true,
            long_reads: false,
            name: None,
            prefix: None,
            threads: 1,
        }
    }
}

#[derive(Debug, Default)]
pub struct ConsensusSummary {
    pub contigs: usize,
    pub total_ref_bases: usize,
    pub total_out_bases: usize,
    pub covered_bases: usize,
    pub median_depth: u32,
    pub has_bam: bool,
    pub has_mask_bed: bool,
    pub snvs_applied: usize,
    pub indels_applied: usize,
    pub mnvs_applied: usize,
    pub iupac_bases: usize,
    pub masked_bases: usize,
    pub trimmed_bases: usize,
    pub conflicts_resolved: usize,
    pub unsupported_records: usize,
    /// Covered positions where at least 80% of reads differ from the reference and no VCF call
    /// was applied; a run of deleted positions is one.
    pub uncalled: Vec<UncalledDiff>,
    /// Long reads: stretches where most reads show substitutions the aligner wrote as an insertion
    /// plus a deletion, which the consensus takes from the reads ([`crate::pair_windows`]).
    pub read_windows: Vec<ReadWindow>,
    pub depth_threshold_warning: Option<(usize, usize)>,
}

/// A stretch the consensus took from the reads because most of them show it as a length-neutral
/// insertion and deletion pair; only the changed part is kept.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadWindow {
    pub contig: String,
    /// 1-based first and last changed positions.
    pub start: usize,
    pub end: usize,
    pub reference: String,
    pub consensus: String,
    /// Bases changed from the reference.
    pub changed: usize,
    /// Reads covering the whole window, and those that read it base for base.
    pub reads: u32,
    pub clean: u32,
}

/// A site where at least 80% of reads differ from the reference and no VCF call was applied.
#[derive(Debug, Clone, PartialEq)]
pub struct UncalledDiff {
    pub contig: String,
    /// 1-based positions; `end` > `start` for a run of deleted bases.
    pub start: usize,
    pub end: usize,
    /// Reference bases at `start..=end`.
    pub reference: String,
    /// The base the reads show, or `None` for a deletion.
    pub base: Option<u8>,
    /// Reads that show it at `start`, of `depth` (deletions included).
    pub reads: u32,
    pub depth: u32,
    /// For a deletion inside a run of one base, the run: (bases, first, last), 1-based.
    pub homopolymer: Option<(String, usize, usize)>,
}

#[derive(Clone, Debug)]
struct SnvCall {
    pos: usize,
    alt: u8,
    af: f64,
}

#[derive(Clone, Debug)]
struct EditCall {
    start: usize,
    end: usize,
    rep: Vec<u8>,
    af: f64,
    is_indel: bool,
}

#[derive(Default)]
struct ContigVariants {
    snvs: Vec<SnvCall>,
    edits: Vec<EditCall>,
    /// SNVs: the reference share of all molecules over the site, from AD, DP and SD, by position.
    ref_af_by_pos: HashMap<usize, f64>,
}

struct VcfData {
    by_contig: HashMap<String, ContigVariants>,
    vcf_min_depth: Option<usize>,
    unsupported: usize,
}

struct ContigDepth {
    depth: Vec<u32>,
    bases: Vec<[u32; 4]>,
    dels: Vec<u32>,
    /// Long reads: the kept windows ([`crate::pair_windows::windows`]), outside primers.
    pair_windows: Vec<(crate::pair_windows::PairWindow, u32, u32)>,
}

struct ChainRecord {
    t_name: String,
    t_size: usize,
    q_name: String,
    q_size: usize,
    blocks: Vec<(usize, usize, usize)>,
}

struct ContigOutput {
    q_name: String,
    seq: Vec<u8>,
    chain: Option<ChainRecord>,
    covered_bases: usize,
    snvs_applied: usize,
    indels_applied: usize,
    mnvs_applied: usize,
    iupac_bases: usize,
    masked_bases: usize,
    trimmed_bases: usize,
    conflicts_resolved: usize,
    uncalled: Vec<UncalledDiff>,
    read_windows: Vec<ReadWindow>,
}

struct DepthHist {
    counts: BTreeMap<u32, usize>,
    total: usize,
}

impl DepthHist {
    fn new() -> Self {
        Self {
            counts: BTreeMap::new(),
            total: 0,
        }
    }

    fn absorb(&mut self, depths: &[u32]) {
        for &d in depths {
            *self.counts.entry(d).or_insert(0) += 1;
            self.total += 1;
        }
    }

    fn median(&self) -> u32 {
        if self.total == 0 {
            return 0;
        }
        let target = self.total / 2;
        let mut seen = 0usize;
        for (&d, &c) in &self.counts {
            seen += c;
            if seen > target {
                return d;
            }
        }
        0
    }
}

fn validate_config(cfg: &ConsensusConfig, order: &[String], output: &Path) -> Result<()> {
    if !cfg.min_af.is_finite() || cfg.min_af <= 0.0 || cfg.min_af > 1.0 {
        bail!("--min-af must be in (0, 1]");
    }
    if let Some(af) = cfg.indel_min_af {
        if !af.is_finite() || af <= 0.0 || af > 1.0 {
            bail!("--min-af-indel must be in (0, 1]");
        }
    }
    if let Some(af) = cfg.iupac_min_af {
        if !af.is_finite() || af <= 0.0 || af > 0.5 {
            bail!("--iupac-min-af must be in (0, 0.5]");
        }
    }
    if let Some(name) = &cfg.name {
        if name.is_empty() || name.chars().any(char::is_whitespace) {
            bail!("--name must be non-empty and contain no whitespace");
        }
    }
    if let Some(prefix) = &cfg.prefix {
        if prefix.is_empty() || prefix.chars().any(char::is_whitespace) {
            bail!("--prefix must be non-empty and contain no whitespace");
        }
    }
    if cfg.name.is_some() && cfg.prefix.is_some() {
        bail!("--name and --prefix are alternatives; pass at most one");
    }
    if cfg.name.is_some() && order.len() > 1 {
        bail!(
            "--name applies only to a single-contig reference (got {}); use --prefix instead",
            order.len()
        );
    }
    if let Some(chain_path) = &cfg.chain {
        if output == Path::new("-") && chain_path == Path::new("-") {
            bail!("cannot write both FASTA and --chain to standard output ('-')");
        }
    }
    Ok(())
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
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

fn acgt_bit(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 0,
    }
}

pub(crate) fn mask_to_iupac(mask: u8) -> u8 {
    match mask {
        1 => b'A',
        2 => b'C',
        3 => b'M',
        4 => b'G',
        5 => b'R',
        6 => b'S',
        7 => b'V',
        8 => b'T',
        9 => b'W',
        10 => b'Y',
        11 => b'H',
        12 => b'K',
        13 => b'D',
        14 => b'B',
        _ => b'N',
    }
}

fn trim_allele(pos0: usize, ref_allele: &[u8], alt_allele: &[u8]) -> Option<(usize, usize, Vec<u8>)> {
    let mut r = ref_allele;
    let mut a = alt_allele;
    while !r.is_empty() && !a.is_empty() && r[r.len() - 1] == a[a.len() - 1] {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    let mut start = pos0;
    while !r.is_empty() && !a.is_empty() && r[0] == a[0] {
        r = &r[1..];
        a = &a[1..];
        start += 1;
    }
    if r.is_empty() && a.is_empty() {
        return None;
    }
    Some((start, start + r.len(), a.to_vec()))
}

fn decode_vcf_float(v: f32) -> f64 {
    // Parse shortest decimal representation of the 32-bit BCF float so text values like 0.7 or
    // 0.8 do not fall slightly short (e.g. 0.699999988) in 64-bit threshold comparisons.
    v.to_string().parse::<f64>().unwrap_or_else(|_| f64::from(v))
}

fn float_at(record: &mut rust_htslib::bcf::Record, tag: &[u8], alt_idx: usize) -> Option<f64> {
    let vals = record.info(tag).float().ok().flatten()?;
    vals.get(alt_idx)
        .copied()
        .filter(|v| !v.is_nan() && v.is_finite() && *v >= 0.0)
        .map(decode_vcf_float)
}

fn format_af_at(record: &rust_htslib::bcf::Record, alt_idx: usize) -> Option<f64> {
    let buf = record.format(b"AF").float().ok()?;
    let sample = buf.first()?;
    sample
        .get(alt_idx)
        .copied()
        .filter(|v| !v.is_nan() && v.is_finite() && *v >= 0.0)
        .map(decode_vcf_float)
}

fn genotype_af_at(record: &rust_htslib::bcf::Record, alt_idx: usize) -> Option<f64> {
    let gts = record.genotypes().ok()?;
    let gt = gts.get(0);
    if gt.is_empty() {
        return None;
    }
    let target = (alt_idx + 1) as u32;
    let (mut called, mut matches) = (0usize, 0usize);
    for allele in gt.iter() {
        if let Some(idx) = allele.index() {
            called += 1;
            if idx == target {
                matches += 1;
            }
        }
    }
    if called == 0 {
        Some(0.0)
    } else {
        Some(matches as f64 / called as f64)
    }
}

fn int_at(record: &mut rust_htslib::bcf::Record, tag: &[u8], idx: usize) -> Option<i64> {
    let vals = record.info(tag).integer().ok().flatten()?;
    let v = *vals.get(idx)?;
    (v >= 0).then_some(i64::from(v))
}

fn allele_fraction(record: &mut rust_htslib::bcf::Record, alt_idx: usize, is_snv: bool) -> f64 {
    if is_snv {
        if let Some(afall) = float_at(record, b"AFALL", alt_idx) {
            return afall;
        }
    }
    if let Some(af) = float_at(record, b"AF", alt_idx) {
        return af;
    }
    if let Some(af) = format_af_at(record, alt_idx) {
        return af;
    }
    if let Some(af) = genotype_af_at(record, alt_idx) {
        return af;
    }
    1.0
}

fn load_vcf(
    vcf_path: &Path,
    reference: &HashMap<String, Vec<u8>>,
    include_filtered: bool,
) -> Result<VcfData> {
    let mut reader = crate::vcf_io::open_reader(vcf_path)?;
    let mut vcf_min_depth = None;
    for rec in reader.header().header_records() {
        if let HeaderRecord::Generic { key, value } = rec {
            if key == "minorcall_min_depth" {
                vcf_min_depth = value.trim().parse::<usize>().ok();
            }
        }
    }
    let mut by_contig: HashMap<String, ContigVariants> = HashMap::new();
    let mut unsupported = 0usize;
    let mut record = reader.empty_record();
    while let Some(result) = reader.read(&mut record) {
        result.with_context(|| format!("reading {}", vcf_path.display()))?;
        let Some(contig) = crate::vcf_io::contig_of(&record)? else {
            continue;
        };
        let Some(ref_seq) = reference.get(&contig) else {
            bail!("VCF contig {contig} is absent from the reference FASTA");
        };
        if !include_filtered && !crate::vcf_io::is_explicit_pass(&record) {
            continue;
        }
        let pos0 = record.pos();
        if pos0 < 0 {
            unsupported += 1;
            continue;
        }
        let pos0 = pos0 as usize;
        let alleles: Vec<Vec<u8>> = record
            .alleles()
            .into_iter()
            .map(|a| a.to_ascii_uppercase())
            .collect();
        if alleles.len() < 2 {
            continue;
        }
        let ref_allele = &alleles[0];
        if ref_allele.is_empty()
            || pos0 + ref_allele.len() > ref_seq.len()
            || !ref_seq[pos0..pos0 + ref_allele.len()].eq_ignore_ascii_case(ref_allele)
        {
            unsupported += alleles.len() - 1;
            continue;
        }
        let as_filters = (!include_filtered)
            .then(|| crate::vcf_io::as_filters(&mut record))
            .flatten();
        let entry = by_contig.entry(contig).or_default();
        for (alt_idx, alt_allele) in alleles.iter().skip(1).enumerate() {
            if as_filters
                .as_ref()
                .is_some_and(|tags| tags.get(alt_idx).map(Vec::as_slice) != Some(b"PASS"))
            {
                continue;
            }
            if alt_allele.is_empty()
                || alt_allele
                    .iter()
                    .any(|b| matches!(b, b'<' | b'>' | b'*' | b'[' | b']') || !b.is_ascii_alphabetic())
            {
                unsupported += 1;
                continue;
            }
            let Some((start, end, rep)) = trim_allele(pos0, ref_allele, alt_allele) else {
                unsupported += 1;
                continue;
            };
            let is_snv = end == start + 1 && rep.len() == 1;
            if is_snv && !is_acgt(rep[0]) {
                unsupported += 1;
                continue;
            }
            let af = allele_fraction(&mut record, alt_idx, is_snv).clamp(0.0, 1.0);
            if is_snv {
                // The alternate AF can be over DP plus the spanning deletions (AFALL), so one
                // minus it counts those deletions as reference.
                if let (Some(ad0), Some(dp)) =
                    (int_at(&mut record, b"AD", 0), int_at(&mut record, b"DP", 0))
                {
                    let all = dp + int_at(&mut record, b"SD", 0).unwrap_or(0);
                    if all > 0 {
                        entry
                            .ref_af_by_pos
                            .entry(start)
                            .or_insert((ad0 as f64 / all as f64).clamp(0.0, 1.0));
                    }
                }
                entry.snvs.push(SnvCall {
                    pos: start,
                    alt: rep[0],
                    af,
                });
            } else {
                let is_indel = (end - start) != rep.len();
                entry.edits.push(EditCall {
                    start,
                    end,
                    rep,
                    af,
                    is_indel,
                });
            }
        }
    }
    Ok(VcfData {
        by_contig,
        vcf_min_depth,
        unsupported,
    })
}

fn scan_contig_depth(
    bam: &mut bam::IndexedReader,
    tid: u32,
    contig: &str,
    ref_seq: &[u8],
    cfg: &ConsensusConfig,
    primers: &crate::reference::Intervals,
) -> Result<ContigDepth> {
    let ref_len = ref_seq.len();
    use crate::read_identity::{molecule_key_at, KeyMap};
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;

    let mut depth = vec![0u32; ref_len];
    let mut bases = vec![[0u32; 4]; ref_len];
    let mut dels = vec![0u32; ref_len];
    if ref_len == 0 {
        return Ok(ContigDepth { depth, bases, dels, pair_windows: Vec::new() });
    }
    const OBS_DEL: u8 = 5;
    const OBS_DISCORDANT: u8 = 6;
    struct ActiveMol {
        end: i64,
        obs: Vec<(u32, u8)>,
    }

    let primer_intervals = primers.of_contig(contig);
    bam.fetch((tid, 0i64, ref_len as i64))?;
    let mut scratch: Vec<u8> = Vec::new();
    let mut active: KeyMap<ActiveMol> = KeyMap::default();
    let mut expire: BinaryHeap<Reverse<(i64, u128)>> = BinaryHeap::new();
    let mut obs_buf: Vec<(u32, u8)> = Vec::new();
    let mut merge_buf: Vec<(u32, u8)> = Vec::new();
    // Long reads: length-neutral indel pairs by reference span, and reads over each position.
    let mut pair_counts: HashMap<(u32, u32), u32> = HashMap::new();
    let mut span_steps: Vec<i64> = if cfg.long_reads { vec![0; ref_len + 1] } else { Vec::new() };

    let flush_mol = |obs: &[(u32, u8)],
                     depth: &mut [u32],
                     bases: &mut [[u32; 4]],
                     dels: &mut [u32]| {
        for &(pos, state) in obs {
            let p = pos as usize;
            match state {
                1..=4 => {
                    bases[p][usize::from(state - 1)] += 1;
                    depth[p] += 1;
                }
                OBS_DEL => {
                    dels[p] += 1;
                    depth[p] += 1;
                }
                _ => {}
            }
        }
    };

    let mut rec = bam::Record::new();
    let mut pairs = crate::read_identity::AnonymousPairs::default();
    while let Some(result) = bam.read(&mut rec) {
        result?;
        let voff = bam.tell();
        pairs.observe(&rec)?;
        if crate::bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
            continue;
        }
        let rec_pos = rec.pos();
        let span = (cfg.long_reads || !primer_intervals.is_empty())
            .then(|| crate::bam_io::aligned_span(&rec));
        let primer_mask = if !primer_intervals.is_empty() {
            span.map_or((0, u64::MAX), |sp| {
                crate::bam_io::primer_mask_for_record(primer_intervals, &rec, sp, cfg.long_reads)
            })
        } else {
            (0, u64::MAX)
        };
        let junction = cfg.long_reads.then(|| crate::bam_io::junction_bounds(&rec));
        if cfg.long_reads {
            if let Some((s, e)) = span {
                let s = (s.max(primer_mask.0) as usize).min(ref_len);
                let e = (e.min(primer_mask.1) as usize).min(ref_len);
                if s < e {
                    span_steps[s] += 1;
                    span_steps[e] -= 1;
                }
            }
            for (ps, pe) in crate::pair_windows::indel_pairs_filtered(
                &rec,
                primer_mask,
                junction.unwrap_or((0, rec.seq_len())),
            ) {
                *pair_counts.entry((ps, pe)).or_insert(0) += 1;
            }
        }
        while let Some(&Reverse((mol_end, key))) = expire.peek() {
            if mol_end > rec_pos {
                break;
            }
            expire.pop();
            if active.get(&key).is_some_and(|m| m.end == mol_end) {
                if let Some(mol) = active.remove(&key) {
                    flush_mol(&mol.obs, &mut depth, &mut bases, &mut dels);
                }
            }
        }
        let in_primer_at = |pos: i64| -> bool {
            pos >= 0 && crate::bam_io::in_primer_mask(primer_mask, pos as u64)
        };
        let beside_junction = junction.map(|(lo, hi)| move |qpos: usize| qpos < lo || qpos >= hi);
        let seq = rec.seq();
        let qual = rec.qual();
        let paired = rec.is_paired();
        if paired {
            obs_buf.clear();
        }
        let (mut r, mut q) = (rec_pos, 0usize);
        for &op in rec.raw_cigar() {
            let len = (op >> 4) as usize;
            match op & 0xf {
                0 | 7 | 8 => {
                    let seg_s = r;
                    let seg_e = r + len as i64;
                    let start = seg_s.max(0);
                    let end = seg_e.min(ref_len as i64);
                    for pos in start..end {
                        if in_primer_at(pos) {
                            continue;
                        }
                        let qi = q + (pos - seg_s) as usize;
                        let misaligned = beside_junction.as_ref().is_some_and(|f| f(qi));
                        if misaligned
                            || qi >= seq.len()
                            || qi >= qual.len()
                            || !crate::bam_io::usable_bq(qual[qi], cfg.min_baseq)
                        {
                            continue;
                        }
                        if let Some(slot) = base_slot(seq[qi].to_ascii_uppercase()) {
                            let p = pos as usize;
                            if paired {
                                obs_buf.push((p as u32, slot as u8 + 1));
                            } else {
                                bases[p][slot] += 1;
                                depth[p] += 1;
                            }
                        }
                    }
                    r = seg_e;
                    q += len;
                }
                1 | 4 => q += len,
                2 => {
                    let del_s = r;
                    let del_e = r + len as i64;
                    if !beside_junction.as_ref().is_some_and(|f| f(q)) {
                        let start = del_s.max(0);
                        let end = del_e.min(ref_len as i64);
                        for pos in start..end {
                            if in_primer_at(pos) {
                                continue;
                            }
                            let p = pos as usize;
                            if paired {
                                obs_buf.push((p as u32, OBS_DEL));
                            } else {
                                dels[p] += 1;
                                depth[p] += 1;
                            }
                        }
                    }
                    r = del_e;
                }
                3 => r += len as i64,
                _ => {}
            }
        }
        if paired && !obs_buf.is_empty() {
            let key = molecule_key_at(&mut scratch, &rec, Some(voff));
            let mol_end = i64::from(obs_buf[obs_buf.len() - 1].0) + 1;
            match active.get_mut(&key) {
                None => {
                    active.insert(
                        key,
                        ActiveMol {
                            end: mol_end,
                            obs: std::mem::take(&mut obs_buf),
                        },
                    );
                    expire.push(Reverse((mol_end, key)));
                }
                Some(mol) => {
                    merge_buf.clear();
                    let (a, b) = (&mol.obs, &obs_buf);
                    let (mut ia, mut ib) = (0usize, 0usize);
                    while ia < a.len() && ib < b.len() {
                        match a[ia].0.cmp(&b[ib].0) {
                            std::cmp::Ordering::Less => {
                                merge_buf.push(a[ia]);
                                ia += 1;
                            }
                            std::cmp::Ordering::Greater => {
                                merge_buf.push(b[ib]);
                                ib += 1;
                            }
                            std::cmp::Ordering::Equal => {
                                let s = if a[ia].1 == b[ib].1 {
                                    a[ia].1
                                } else {
                                    OBS_DISCORDANT
                                };
                                merge_buf.push((a[ia].0, s));
                                ia += 1;
                                ib += 1;
                            }
                        }
                    }
                    merge_buf.extend_from_slice(&a[ia..]);
                    merge_buf.extend_from_slice(&b[ib..]);
                    std::mem::swap(&mut mol.obs, &mut merge_buf);
                    if mol_end > mol.end {
                        mol.end = mol_end;
                        expire.push(Reverse((mol_end, key)));
                    }
                }
            }
        }
    }
    for mol in active.into_values() {
        flush_mol(&mol.obs, &mut depth, &mut bases, &mut dels);
    }
    let mut pair_windows = Vec::new();
    if cfg.long_reads && !pair_counts.is_empty() {
        let mut cover = Vec::with_capacity(ref_len);
        let mut running = 0i64;
        for step in &span_steps[..ref_len] {
            running += step;
            cover.push(running.max(0) as u32);
        }
        let spans = crate::pair_windows::recurrent_spans(&pair_counts, &cover, ref_seq);
        if !spans.is_empty() {
            let opts = crate::pair_windows::WindowOpts {
                cover: &cover,
                primers: primer_intervals,
                min_mapq: cfg.min_mapq,
                min_baseq: cfg.min_baseq,
                exclude_duplicates: cfg.exclude_duplicates,
                min_af: cfg.min_af,
                iupac_min_af: cfg.iupac_min_af,
                min_depth: cfg.min_depth,
            };
            pair_windows = crate::pair_windows::windows(bam, tid, &spans, ref_seq, &opts)?;
            pair_windows.retain(|(w, _, _)| {
                (w.start..w.end())
                    .all(|p| crate::reference::interval_in(primer_intervals, p as u64).is_none())
            });
        }
    }
    Ok(ContigDepth { depth, bases, dels, pair_windows })
}

fn edits_overlap(a: &EditCall, b: &EditCall) -> bool {
    let (s1, e1) = (a.start, a.end);
    let (s2, e2) = (b.start, b.end);
    if s1 == e1 && s2 == e2 {
        return s1 == s2;
    }
    if s1 == e1 {
        return s2 <= s1 && s1 <= e2;
    }
    if s2 == e2 {
        return s1 <= s2 && s2 <= e1;
    }
    s1 < e2 && s2 < e1
}

fn edit_is_masked(edit: &EditCall, masked: &[bool]) -> bool {
    if masked.is_empty() {
        return false;
    }
    if edit.start < edit.end {
        masked[edit.start..edit.end].iter().any(|&m| m)
    } else {
        let left = edit.start.saturating_sub(1).min(masked.len() - 1);
        masked[left] || (edit.start < masked.len() && masked[edit.start])
    }
}

fn mask_byte(ref_base: u8, mask_char: MaskChar) -> u8 {
    match mask_char {
        MaskChar::N => b'N',
        MaskChar::Dash => b'-',
        MaskChar::Lower => ref_base.to_ascii_lowercase(),
    }
}

fn push_aligned_base(blocks: &mut Vec<(usize, usize, usize)>, r: usize, q: usize) {
    if let Some((br, bq, blen)) = blocks.last_mut() {
        if *br + *blen == r && *bq + *blen == q {
            *blen += 1;
            return;
        }
    }
    blocks.push((r, q, 1));
}

#[allow(clippy::too_many_arguments)]
fn assemble_contig(
    contig: &str,
    ref_seq: &[u8],
    variants: Option<&ContigVariants>,
    bam_depth: Option<&ContigDepth>,
    mask_bed: &crate::reference::Intervals,
    cfg: &ConsensusConfig,
    q_name: String,
) -> ContigOutput {
    let ref_len = ref_seq.len();
    let bed_intervals = mask_bed.of_contig(contig);
    let mut masked = vec![false; ref_len];
    let mut covered_bases = 0usize;
    for (p, m) in masked.iter_mut().enumerate() {
        let low_cov = bam_depth.is_some_and(|d| {
            let dp = d.depth[p] as usize;
            if dp >= cfg.min_depth.max(1) {
                covered_bases += 1;
            }
            cfg.min_depth > 0 && dp < cfg.min_depth
        });
        let in_bed = crate::reference::interval_in(bed_intervals, p as u64).is_some();
        *m = low_cov || in_bed;
    }

    // Long reads: stretches taken from the reads (none of them masked); calls inside are not applied.
    let mut window_base: Vec<Option<u8>> = Vec::new();
    let mut kept_ranges: Vec<(usize, usize)> = Vec::new();
    let mut read_windows: Vec<ReadWindow> = Vec::new();
    for (w, reads, clean) in bam_depth.map_or(&[][..], |d| &d.pair_windows[..]) {
        if w.end() > ref_len || masked[w.start..w.end()].iter().any(|&m| m) {
            continue;
        }
        if window_base.is_empty() {
            window_base = vec![None; ref_len];
        }
        kept_ranges.push((w.start, w.end()));
        let reference = ref_seq[w.start..w.end()].to_ascii_uppercase();
        for (k, &b) in w.seq.iter().enumerate() {
            window_base[w.start + k] = Some(b);
        }
        let diff: Vec<usize> = (0..w.seq.len()).filter(|&k| w.seq[k] != reference[k]).collect();
        let (a, b) = (diff[0], diff[diff.len() - 1]);
        read_windows.push(ReadWindow {
            contig: contig.to_owned(),
            start: w.start + a + 1,
            end: w.start + b + 1,
            reference: String::from_utf8_lossy(&reference[a..=b]).into_owned(),
            consensus: String::from_utf8_lossy(&w.seq[a..=b]).into_owned(),
            changed: diff.len(),
            reads: *reads,
            clean: *clean,
        });
    }
    let in_window = |p: usize| window_base.get(p).is_some_and(Option::is_some);
    let edit_in_window = |e: &EditCall| {
        if e.start < e.end {
            kept_ranges.iter().any(|&(ws, we)| e.start < we && ws < e.end)
        } else {
            kept_ranges.iter().any(|&(ws, we)| ws < e.start && e.start < we)
        }
    };

    let mut snvs_by_pos: HashMap<usize, Vec<(u8, f64)>> = HashMap::new();
    if let Some(vars) = variants {
        for s in &vars.snvs {
            let list = snvs_by_pos.entry(s.pos).or_default();
            if let Some((_, existing_af)) = list.iter_mut().find(|(b, _)| *b == s.alt) {
                *existing_af = existing_af.max(s.af);
            } else {
                list.push((s.alt, s.af));
            }
        }
    }
    for alts in snvs_by_pos.values_mut() {
        alts.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    }

    enum Competing {
        Edit(EditCall),
        Snv {
            pos: usize,
            af: f64,
            passing: usize,
        },
    }
    impl Competing {
        fn af(&self) -> f64 {
            match self {
                Self::Edit(e) => e.af,
                Self::Snv { af, .. } => *af,
            }
        }
        fn start(&self) -> usize {
            match self {
                Self::Edit(e) => e.start,
                Self::Snv { pos, .. } => *pos,
            }
        }
        fn end(&self) -> usize {
            match self {
                Self::Edit(e) => e.end,
                Self::Snv { pos, .. } => *pos + 1,
            }
        }
        fn is_edit(&self) -> bool {
            matches!(self, Self::Edit(_))
        }
        fn rep(&self) -> &[u8] {
            match self {
                Self::Edit(e) => &e.rep,
                Self::Snv { .. } => &[],
            }
        }
    }

    let indel_thresh = cfg.indel_min_af.unwrap_or(cfg.min_af);
    let mut candidates: Vec<Competing> = Vec::new();
    let mut ambig_indels: Vec<EditCall> = Vec::new();
    if let Some(vars) = variants {
        for e in &vars.edits {
            if e.is_indel && cfg.no_indels {
                continue;
            }
            if edit_is_masked(e, &masked) || edit_in_window(e) {
                continue;
            }
            let thresh = if e.is_indel { indel_thresh } else { cfg.min_af };
            if e.af + AF_EPS >= thresh {
                candidates.push(Competing::Edit(e.clone()));
            } else if e.is_indel
                && cfg.ambiguous_indel == AmbiguousIndel::Mask
                && cfg.iupac_min_af.is_some_and(|f| e.af + AF_EPS >= f)
            {
                ambig_indels.push(e.clone());
            }
        }
    }
    for (&pos, alts) in &snvs_by_pos {
        if pos >= ref_len || masked[pos] || in_window(pos) {
            continue;
        }
        let passing = alts
            .iter()
            .filter(|(_, af)| *af + AF_EPS >= cfg.min_af)
            .count();
        if passing > 0 {
            candidates.push(Competing::Snv {
                pos,
                af: alts[0].1,
                passing,
            });
        }
    }
    candidates.sort_by(|a, b| {
        b.af()
            .total_cmp(&a.af())
            .then_with(|| a.start().cmp(&b.start()))
            .then_with(|| b.is_edit().cmp(&a.is_edit()))
            .then_with(|| a.end().cmp(&b.end()))
            .then_with(|| a.rep().cmp(b.rep()))
    });

    let mut selected_edits: Vec<EditCall> = Vec::new();
    let mut selected_snv_pos = vec![false; ref_len];
    let mut conflicts_resolved = 0usize;
    for cand in candidates {
        match cand {
            Competing::Edit(e) => {
                let hit_edit = selected_edits.iter().any(|s| edits_overlap(s, &e));
                let hit_snv = e.start < e.end && selected_snv_pos[e.start..e.end].iter().any(|&v| v);
                if hit_edit || hit_snv {
                    conflicts_resolved += 1;
                    continue;
                }
                selected_edits.push(e);
            }
            Competing::Snv { pos, passing, .. } => {
                let hit_edit = selected_edits
                    .iter()
                    .any(|s| s.start < s.end && s.start <= pos && pos < s.end);
                if hit_edit {
                    conflicts_resolved += passing;
                    continue;
                }
                selected_snv_pos[pos] = true;
                conflicts_resolved += passing.saturating_sub(1);
            }
        }
    }

    let mut ambig_masked = vec![false; ref_len];
    for e in ambig_indels {
        let hit_edit = selected_edits.iter().any(|s| edits_overlap(s, &e));
        let hit_snv = e.start < e.end && selected_snv_pos[e.start..e.end].iter().any(|&v| v);
        if hit_edit || hit_snv {
            continue;
        }
        if e.start < e.end {
            ambig_masked[e.start..e.end].fill(true);
        } else if ref_len > 0 {
            let anchor = e.start.saturating_sub(1).min(ref_len - 1);
            // An insertion too weak to apply does not hide a base that is called.
            if !selected_snv_pos[anchor] && !in_window(anchor) {
                ambig_masked[anchor] = true;
            }
        }
    }
    selected_edits.sort_by_key(|e| (e.start, e.end));

    let mut indels_applied = 0usize;
    let mut mnvs_applied = 0usize;
    for e in &selected_edits {
        if e.is_indel {
            indels_applied += 1;
        } else {
            mnvs_applied += 1;
        }
    }

    let mut seq = Vec::with_capacity(ref_len);
    let mut blocks: Vec<(usize, usize, usize)> = Vec::new();
    let mut snvs_applied = 0usize;
    let mut iupac_bases = 0usize;
    let mut masked_bases = 0usize;
    let mut uncalled: Vec<UncalledDiff> = Vec::new();
    let mut in_uncalled_del_run = false;

    let mut edit_idx = 0usize;
    let mut p = 0usize;
    while p < ref_len || edit_idx < selected_edits.len() {
        while edit_idx < selected_edits.len() && selected_edits[edit_idx].start == p {
            let edit = &selected_edits[edit_idx];
            let q0 = seq.len();
            seq.extend_from_slice(&edit.rep);
            let span = edit.end - edit.start;
            if span == edit.rep.len() {
                for k in 0..span {
                    push_aligned_base(&mut blocks, p + k, q0 + k);
                }
            }
            p = edit.end;
            edit_idx += 1;
            in_uncalled_del_run = false;
            continue;
        }
        if p >= ref_len {
            break;
        }
        let ref_b = ref_seq[p].to_ascii_uppercase();
        if let Some(b) = window_base.get(p).copied().flatten() {
            if !is_acgt(b) {
                iupac_bases += 1;
            }
            seq.push(b);
            push_aligned_base(&mut blocks, p, seq.len() - 1);
            in_uncalled_del_run = false;
            p += 1;
            continue;
        }
        if masked[p] || ambig_masked[p] {
            seq.push(mask_byte(ref_b, cfg.mask_char));
            push_aligned_base(&mut blocks, p, seq.len() - 1);
            masked_bases += 1;
            in_uncalled_del_run = false;
            p += 1;
            continue;
        }

        let mut called_here = false;
        let out_b = if let Some(sorted_alts) = snvs_by_pos.get(&p) {
            let ref_af = variants
                .and_then(|v| v.ref_af_by_pos.get(&p).copied())
                .unwrap_or_else(|| {
                    let sum_alt: f64 = sorted_alts.iter().map(|(_, af)| *af).sum();
                    (1.0 - sum_alt).max(0.0)
                });

            let mut iupac_base = None;
            if let Some(iupac_af) = cfg.iupac_min_af {
                let mut bitmask = 0u8;
                let mut alleles = 0u8;
                let mut any_alt = false;
                for &(b, af) in sorted_alts {
                    if af + AF_EPS >= iupac_af {
                        let bit = acgt_bit(b);
                        if bit != 0 && bitmask & bit == 0 {
                            bitmask |= bit;
                            alleles += 1;
                            any_alt = true;
                        }
                    }
                }
                if any_alt && ref_af + AF_EPS >= iupac_af {
                    let bit = acgt_bit(ref_b);
                    if bit != 0 && bitmask & bit == 0 {
                        bitmask |= bit;
                        alleles += 1;
                    }
                }
                if alleles >= 2 {
                    iupac_base = Some(mask_to_iupac(bitmask));
                }
            }

            if let Some(iupac) = iupac_base {
                iupac_bases += 1;
                called_here = true;
                iupac
            } else if selected_snv_pos[p] {
                snvs_applied += 1;
                called_here = true;
                sorted_alts[0].0
            } else {
                ref_b
            }
        } else {
            ref_b
        };

        if !called_here {
            if let Some(bd) = bam_depth {
                let dp = bd.depth[p];
                let min_dp = (cfg.min_depth as u32).max(UNCALLED_DIFF_MIN_DEPTH);
                if dp >= min_dp {
                    let del_cnt = bd.dels[p];
                    let del_major = del_cnt >= UNCALLED_DIFF_MIN_COUNT
                        && f64::from(del_cnt) / f64::from(dp) >= UNCALLED_DIFF_MIN_FRAC;
                    if del_major {
                        let ref_base = char::from(ref_seq[p].to_ascii_uppercase());
                        match uncalled.last_mut() {
                            Some(last) if in_uncalled_del_run => {
                                last.end = p + 1;
                                last.reference.push(ref_base);
                            }
                            _ => uncalled.push(UncalledDiff {
                                contig: contig.to_owned(),
                                start: p + 1,
                                end: p + 1,
                                reference: ref_base.to_string(),
                                base: None,
                                reads: del_cnt,
                                depth: dp,
                                homopolymer: None,
                            }),
                        }
                        in_uncalled_del_run = true;
                    } else {
                        in_uncalled_del_run = false;
                        let ref_slot = base_slot(ref_b);
                        let (max_other, slot) = (0..4)
                            .filter(|&s| Some(s) != ref_slot)
                            .map(|s| (bd.bases[p][s], s))
                            .max()
                            .unwrap_or((0, 0));
                        if max_other >= UNCALLED_DIFF_MIN_COUNT
                            && f64::from(max_other) / f64::from(dp) >= UNCALLED_DIFF_MIN_FRAC
                        {
                            uncalled.push(UncalledDiff {
                                contig: contig.to_owned(),
                                start: p + 1,
                                end: p + 1,
                                reference: char::from(ref_seq[p].to_ascii_uppercase()).to_string(),
                                base: Some(b"ACGT"[slot]),
                                reads: max_other,
                                depth: dp,
                                homopolymer: None,
                            });
                        }
                    }
                } else {
                    in_uncalled_del_run = false;
                }
            }
        } else {
            in_uncalled_del_run = false;
        }

        seq.push(out_b);
        push_aligned_base(&mut blocks, p, seq.len() - 1);
        p += 1;
    }

    let mut trimmed_bases = 0usize;
    let (trim_start, trim_end) = if cfg.trim_ns {
        let is_trim = |b: u8| matches!(b, b'N' | b'n' | b'-');
        let s = seq.iter().position(|&b| !is_trim(b)).unwrap_or(seq.len());
        let e = seq
            .iter()
            .rposition(|&b| !is_trim(b))
            .map_or(s, |idx| idx + 1);
        trimmed_bases = seq.len() - (e - s);
        (s, e)
    } else {
        (0, seq.len())
    };
    let final_seq = seq[trim_start..trim_end].to_vec();
    // A deletion of bases that are all one base: the run of that base around it in the reference.
    for diff in uncalled.iter_mut().filter(|d| d.base.is_none()) {
        let b = diff.reference.as_bytes()[0];
        if diff.reference.bytes().any(|c| c != b) {
            continue;
        }
        let same = |i: usize| ref_seq[i].to_ascii_uppercase() == b;
        let (mut first, mut last) = (diff.start - 1, diff.end - 1);
        while first > 0 && same(first - 1) {
            first -= 1;
        }
        while last + 1 < ref_len && same(last + 1) {
            last += 1;
        }
        if last - first > diff.end - diff.start {
            let run = char::from(b).to_string().repeat(last - first + 1);
            diff.homopolymer = Some((run, first + 1, last + 1));
        }
    }

    let chain = if cfg.chain.is_some() {
        let mut clipped: Vec<(usize, usize, usize)> = Vec::new();
        for (r0, q0, len) in blocks {
            let qs = q0.max(trim_start);
            let qe = (q0 + len).min(trim_end);
            if qs < qe {
                let shift = qs - q0;
                clipped.push((r0 + shift, qs - trim_start, qe - qs));
            }
        }
        (!clipped.is_empty()).then_some(ChainRecord {
            t_name: contig.to_owned(),
            t_size: ref_len,
            q_name: q_name.clone(),
            q_size: final_seq.len(),
            blocks: clipped,
        })
    } else {
        None
    };

    ContigOutput {
        q_name,
        seq: final_seq,
        chain,
        covered_bases,
        snvs_applied,
        indels_applied,
        mnvs_applied,
        iupac_bases,
        masked_bases,
        trimmed_bases,
        conflicts_resolved,
        uncalled,
        read_windows,
    }
}

fn create_writer(path: &Path, label: &str) -> Result<Box<dyn Write>> {
    if path == Path::new("-") {
        Ok(Box::new(BufWriter::new(std::io::stdout())))
    } else {
        let file = File::create(path).with_context(|| format!("creating {label} {}", path.display()))?;
        Ok(Box::new(BufWriter::new(file)))
    }
}

fn write_fasta(out: &mut dyn Write, name: &str, seq: &[u8]) -> Result<()> {
    writeln!(out, ">{name}")?;
    for chunk in seq.chunks(LINE_WIDTH) {
        out.write_all(chunk)?;
        writeln!(out)?;
    }
    Ok(())
}

fn write_chain_record(out: &mut dyn Write, chain: &ChainRecord, id: usize) -> Result<()> {
    let score: usize = chain.blocks.iter().map(|b| b.2).sum();
    let t_start = chain.blocks[0].0;
    let last = chain.blocks[chain.blocks.len() - 1];
    let t_end = last.0 + last.2;
    let q_start = chain.blocks[0].1;
    let q_end = last.1 + last.2;
    writeln!(
        out,
        "chain {score} {} {} + {t_start} {t_end} {} {} + {q_start} {q_end} {id}",
        chain.t_name, chain.t_size, chain.q_name, chain.q_size
    )?;
    for idx in 0..chain.blocks.len() {
        let (r0, q0, len) = chain.blocks[idx];
        if idx + 1 < chain.blocks.len() {
            let (nr0, nq0, _) = chain.blocks[idx + 1];
            let dt = nr0 - (r0 + len);
            let dq = nq0 - (q0 + len);
            writeln!(out, "{len} {dt} {dq}")?;
        } else {
            writeln!(out, "{len}")?;
        }
    }
    writeln!(out)?;
    Ok(())
}

pub fn run(
    reference_path: &Path,
    vcf_path: &Path,
    output: &Path,
    cfg: &ConsensusConfig,
) -> Result<ConsensusSummary> {
    let (order, reference) = crate::reference::read_fasta(reference_path)?;
    validate_config(cfg, &order, output)?;

    let primers = match &cfg.primers {
        Some(path) => crate::reference::Intervals::read(path, &reference)?,
        None => crate::reference::Intervals::default(),
    };
    let mask_bed = match &cfg.mask {
        Some(path) => crate::reference::Intervals::read(path, &reference)?,
        None => crate::reference::Intervals::default(),
    };

    let vcf = load_vcf(vcf_path, &reference, cfg.include_filtered)?;
    let threads = cfg.threads.max(1);

    let mut summary = ConsensusSummary {
        contigs: order.len(),
        has_bam: cfg.bam.is_some(),
        has_mask_bed: cfg.mask.is_some(),
        unsupported_records: vcf.unsupported,
        depth_threshold_warning: cfg
            .bam
            .as_ref()
            .filter(|_| cfg.min_depth > 0)
            .and(vcf.vcf_min_depth)
            .filter(|&vcf_d| vcf_d > cfg.min_depth)
            .map(|vcf_d| (cfg.min_depth, vcf_d)),
        ..Default::default()
    };
    for contig in &order {
        summary.total_ref_bases += reference[contig].len();
    }

    let q_name_for = |contig: &str| -> String {
        if let Some(name) = &cfg.name {
            name.clone()
        } else if let Some(prefix) = &cfg.prefix {
            format!("{prefix}{contig}")
        } else {
            contig.to_owned()
        }
    };

    let mut depth_hist = DepthHist::new();
    let outputs: Vec<ContigOutput> = if let Some(bam_path) = &cfg.bam {
        if threads > 1 && order.len() > 1 {
            let n_workers = threads.min(order.len());
            let inner_threads = (threads / n_workers).max(1);
            let next_idx = AtomicUsize::new(0);
            let worker_results: Vec<Result<Vec<(usize, ContigDepth, ContigOutput)>>> =
                std::thread::scope(|s| {
                    let handles: Vec<_> = (0..n_workers)
                        .map(|_| {
                            s.spawn(|| -> Result<Vec<(usize, ContigDepth, ContigOutput)>> {
                                let mut worker_bam = bam::IndexedReader::from_path(bam_path)
                                    .with_context(|| format!("opening {}", bam_path.display()))?;
                                if inner_threads > 1 {
                                    worker_bam.set_threads(inner_threads)?;
                                }
                                let header = worker_bam.header().clone();
                                let mut local = Vec::new();
                                loop {
                                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                                    if idx >= order.len() {
                                        break;
                                    }
                                    let contig = &order[idx];
                                    let Some(tid) = header.tid(contig.as_bytes()) else {
                                        bail!("reference contig {contig} is absent from the BAM");
                                    };
                                    let ref_seq = &reference[contig];
                                    let bd = scan_contig_depth(
                                        &mut worker_bam,
                                        tid,
                                        contig,
                                        ref_seq,
                                        cfg,
                                        &primers,
                                    )?;
                                    let out = assemble_contig(
                                        contig,
                                        ref_seq,
                                        vcf.by_contig.get(contig),
                                        Some(&bd),
                                        &mask_bed,
                                        cfg,
                                        q_name_for(contig),
                                    );
                                    local.push((idx, bd, out));
                                }
                                Ok(local)
                            })
                        })
                        .collect();
                    handles
                        .into_iter()
                        .map(|h| h.join().expect("consensus contig worker"))
                        .collect()
                });
            let mut ordered: Vec<Option<(ContigDepth, ContigOutput)>> =
                (0..order.len()).map(|_| None).collect();
            for worker_out in worker_results {
                for (idx, bd, out) in worker_out? {
                    ordered[idx] = Some((bd, out));
                }
            }
            ordered
                .into_iter()
                .flatten()
                .map(|(bd, out)| {
                    depth_hist.absorb(&bd.depth);
                    out
                })
                .collect()
        } else {
            let mut bam = bam::IndexedReader::from_path(bam_path)
                .with_context(|| format!("opening {}", bam_path.display()))?;
            if threads > 1 {
                bam.set_threads(threads)?;
            }
            let header = bam.header().clone();
            let mut collected = Vec::with_capacity(order.len());
            for contig in &order {
                let Some(tid) = header.tid(contig.as_bytes()) else {
                    bail!("reference contig {contig} is absent from the BAM");
                };
                let ref_seq = &reference[contig];
                let bd = scan_contig_depth(&mut bam, tid, contig, ref_seq, cfg, &primers)?;
                depth_hist.absorb(&bd.depth);
                collected.push(assemble_contig(
                    contig,
                    ref_seq,
                    vcf.by_contig.get(contig),
                    Some(&bd),
                    &mask_bed,
                    cfg,
                    q_name_for(contig),
                ));
            }
            collected
        }
    } else {
        order
            .iter()
            .map(|contig| {
                assemble_contig(
                    contig,
                    &reference[contig],
                    vcf.by_contig.get(contig),
                    None,
                    &mask_bed,
                    cfg,
                    q_name_for(contig),
                )
            })
            .collect()
    };

    summary.median_depth = depth_hist.median();

    let mut fasta_out = create_writer(output, "FASTA")?;
    let mut chain_out = match &cfg.chain {
        Some(path) => Some(create_writer(path, "chain")?),
        None => None,
    };
    let mut chain_id = 1usize;
    for c in outputs {
        summary.total_out_bases += c.seq.len();
        summary.covered_bases += c.covered_bases;
        summary.snvs_applied += c.snvs_applied;
        summary.indels_applied += c.indels_applied;
        summary.mnvs_applied += c.mnvs_applied;
        summary.iupac_bases += c.iupac_bases;
        summary.masked_bases += c.masked_bases;
        summary.trimmed_bases += c.trimmed_bases;
        summary.conflicts_resolved += c.conflicts_resolved;
        summary.uncalled.extend(c.uncalled.iter().cloned());
        summary.read_windows.extend(c.read_windows.iter().cloned());
        write_fasta(&mut *fasta_out, &c.q_name, &c.seq)?;
        if let (Some(w), Some(ch)) = (chain_out.as_deref_mut(), c.chain.as_ref()) {
            write_chain_record(w, ch, chain_id)?;
            chain_id += 1;
        }
    }
    fasta_out.flush()?;
    if let Some(mut w) = chain_out {
        w.flush()?;
    }
    Ok(summary)
}

/// `7: 99.7% of 103,199 reads delete A (AAAA at 7-10)`, `1,234: 92.0% of 50,000 reads have T, reference C`.
fn describe_uncalled(d: &UncalledDiff, with_contig: bool) -> String {
    let n = |v: usize| crate::report::thousands(v as u64);
    let at = if d.end > d.start { format!("{}-{}", n(d.start), n(d.end)) } else { n(d.start) };
    let at = if with_contig { format!("{}:{at}", d.contig) } else { at };
    let share = format!("{:.1}% of {} reads", 100.0 * f64::from(d.reads) / f64::from(d.depth.max(1)), n(d.depth as usize));
    match d.base {
        Some(b) => format!("{at}: {share} have {}, reference {}", char::from(b), d.reference),
        None => {
            let run = d.homopolymer.as_ref().map_or(String::new(), |(bases, first, last)| {
                format!(" ({bases} at {}-{})", n(*first), n(*last))
            });
            format!("{at}: {share} delete {}{run}", d.reference)
        }
    }
}

pub fn render_summary(s: &ConsensusSummary, style: &crate::report::Style) -> String {
    let mut out = String::new();
    if !s.has_bam && !s.has_mask_bed {
        out.push_str(&format!(
            "  {} No --bam or --mask: uncovered positions keep reference bases\n",
            style.info()
        ));
    } else if !s.has_bam {
        out.push_str(&format!(
            "  {} No --bam: low-depth positions outside --mask keep reference bases\n",
            style.info()
        ));
    }
    if s.has_bam {
        let pct = if s.total_ref_bases > 0 {
            100.0 * s.covered_bases as f64 / s.total_ref_bases as f64
        } else {
            0.0
        };
        out.push_str(&format!(
            "  Consensus: {} contigs, {} bp (ref {} bp), covered {}/{} ({:.2}%), median depth {}x\n",
            s.contigs, s.total_out_bases, s.total_ref_bases, s.covered_bases, s.total_ref_bases, pct, s.median_depth
        ));
    } else {
        out.push_str(&format!(
            "  Consensus: {} contigs, {} bp (ref {} bp)\n",
            s.contigs, s.total_out_bases, s.total_ref_bases
        ));
    }
    let mut parts = vec![
        format!("{} SNVs", s.snvs_applied),
        format!("{} indels", s.indels_applied),
    ];
    if s.mnvs_applied > 0 {
        parts.push(format!("{} MNVs", s.mnvs_applied));
    }
    if s.iupac_bases > 0 {
        parts.push(format!("{} IUPAC", s.iupac_bases));
    }
    parts.push(format!("{} masked", s.masked_bases));
    if s.trimmed_bases > 0 {
        parts.push(format!("{} trimmed", s.trimmed_bases));
    }
    if s.conflicts_resolved > 0 {
        parts.push(format!("{} conflicts resolved", s.conflicts_resolved));
    }
    if !s.read_windows.is_empty() {
        let changed: usize = s.read_windows.iter().map(|w| w.changed).sum();
        parts.push(format!("{changed} bases read through indel pairs"));
    }
    if s.unsupported_records > 0 {
        parts.push(format!("{} unsupported skipped", s.unsupported_records));
    }
    out.push_str(&format!("  Edits: {}\n", parts.join(", ")));
    if let Some((cons_d, vcf_d)) = s.depth_threshold_warning {
        out.push_str(&format!(
            "  {} consensus --min-depth ({cons_d}) is below VCF ##minorcall_min_depth ({vcf_d}); sites between {cons_d}x and {vcf_d}x stay reference\n",
            style.warn()
        ));
    }
    if !s.read_windows.is_empty() {
        let n = s.read_windows.len();
        out.push_str(&format!(
            "  {} {} where most reads show substitutions the aligner wrote as a deletion plus an insertion; the consensus takes the reads' bases:\n",
            style.info(),
            if n == 1 { "1 stretch".to_owned() } else { format!("{n} stretches") }
        ));
        let num = |v: usize| crate::report::thousands(v as u64);
        for w in &s.read_windows {
            let contig = if s.contigs > 1 { format!("{} ", w.contig) } else { String::new() };
            let at = if w.end > w.start { format!("{}-{}", num(w.start), num(w.end)) } else { num(w.start) };
            out.push_str(&format!(
                "      at {contig}{at}: {} -> {} ({} of {} reads read it base for base)\n",
                w.reference,
                w.consensus,
                num(w.clean as usize),
                num(w.reads as usize)
            ));
        }
    }
    if !s.uncalled.is_empty() {
        let n = s.uncalled.len();
        out.push_str(&format!(
            "  {} {} where at least 80% of reads differ from the reference and no VCF call was applied:\n",
            style.warn(),
            if n == 1 { "1 site".to_owned() } else { format!("{} sites", crate::report::thousands(n as u64)) }
        ));
        const SHOWN: usize = 5;
        for d in s.uncalled.iter().take(SHOWN) {
            out.push_str(&format!("      {}\n", describe_uncalled(d, s.contigs > 1)));
        }
        if n > SHOWN {
            out.push_str(&format!("      and {} more\n", crate::report::thousands((n - SHOWN) as u64)));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::{
        header::{Header, HeaderRecord as BamHeaderRecord},
        record::{Cigar, CigarString, Record},
        Format, Writer,
    };
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(tag: &str) -> PathBuf {
        let id = TEMP_SEQ.fetch_add(1, AtomicOrdering::Relaxed);
        let dir =
            std::env::temp_dir().join(format!("minorcall_cons_{tag}_{}_{id}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn write_bam(
        path: &Path,
        contigs: &[(&str, usize)],
        reads: &[(i32, &str, i64, &[u8], CigarString)],
    ) {
        let mut header = Header::new();
        for &(name, len) in contigs {
            let mut sq = BamHeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name).push_tag(b"LN", len);
            header.push_record(&sq);
        }
        {
            let mut w = Writer::from_path(path, &header, Format::Bam).unwrap();
            for (tid, name, pos0, seq, cigar) in reads {
                let mut rec = Record::new();
                rec.set(name.as_bytes(), Some(cigar), seq, &vec![30u8; seq.len()]);
                rec.set_tid(*tid);
                rec.set_pos(*pos0);
                rec.set_mapq(60);
                w.write(&rec).unwrap();
            }
        }
        bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
    }

    fn read_fasta_records(path: &Path) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = Vec::new();
        for line in std::fs::read_to_string(path).unwrap().lines() {
            if let Some(h) = line.strip_prefix('>') {
                out.push((h.trim().to_owned(), String::new()));
            } else if let Some(last) = out.last_mut() {
                last.1.push_str(line.trim());
            }
        }
        out
    }

    #[test]
    fn applies_snvs_indels_mnvs_anchor_coexistence_and_no_indels() {
        let dir = temp_dir("basic");
        let ref_fa = dir.join("ref.fa");
        // 0..20: ACGTACGTACGTACGTACGT
        std::fs::write(&ref_fa, ">ctg1\nACGTACGTACGTACGTACGT\n").unwrap();
        let vcf = dir.join("calls.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=20>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             ##FILTER=<ID=LOW_QUAL,Description=\"low\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t2\t.\tC\tA\t.\tPASS\tAF=0.8\n\
             ctg1\t4\t.\tT\tTAA\t.\tPASS\tAF=0.6\n\
             ctg1\t10\t.\tC\tG\t.\tPASS\tAF=0.9\n\
             ctg1\t10\t.\tCGT\tC\t.\tPASS\tAF=0.7\n\
             ctg1\t15\t.\tGT\tCA\t.\tPASS\tAF=0.8\n\
             ctg1\t18\t.\tC\tT\t.\tLOW_QUAL\tAF=0.9\n",
        )
        .unwrap();

        let out_fa = dir.join("cons.fa");
        let s = run(&ref_fa, &vcf, &out_fa, &ConsensusConfig::default()).unwrap();
        assert_eq!(
            read_fasta_records(&out_fa),
            vec![("ctg1".into(), "AAGTAAACGTAGACCAACGT".into())]
        );
        assert_eq!(s.snvs_applied, 2);
        assert_eq!(s.indels_applied, 2);
        assert_eq!(s.mnvs_applied, 1);

        // --no-indels skips indels while applying SNVs and length-preserving MNVs.
        let no_indels_fa = dir.join("no_indels.fa");
        let cfg_no_indels = ConsensusConfig {
            no_indels: true,
            ..Default::default()
        };
        let s_no_ind = run(&ref_fa, &vcf, &no_indels_fa, &cfg_no_indels).unwrap();
        assert_eq!(
            read_fasta_records(&no_indels_fa),
            vec![("ctg1".into(), "AAGTACGTAGGTACCAACGT".into())]
        );
        assert_eq!(s_no_ind.indels_applied, 0);
        assert_eq!(s_no_ind.mnvs_applied, 1);

        // --min-af-indel 0.75 drops AF=0.6/0.7 indels; --include-filtered brings in pos 18 C>T.
        let hi_ind_fa = dir.join("hi_ind.fa");
        let cfg_hi = ConsensusConfig {
            indel_min_af: Some(0.75),
            include_filtered: true,
            ..Default::default()
        };
        let s_hi = run(&ref_fa, &vcf, &hi_ind_fa, &cfg_hi).unwrap();
        assert_eq!(s_hi.indels_applied, 0);
        assert_eq!(s_hi.snvs_applied, 3);
        assert_eq!(
            read_fasta_records(&hi_ind_fa),
            vec![("ctg1".into(), "AAGTACGTAGGTACCAATGT".into())]
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn afall_prevents_spanning_deletion_inflation_and_fallbacks_work() {
        let dir = temp_dir("afall_gt");
        let ref_fa = dir.join("ref.fa");
        // 0..10: AAAAAAAAAA
        std::fs::write(&ref_fa, ">ctg1\nAAAAAAAAAA\n").unwrap();
        let vcf = dir.join("calls.vcf");
        // pos 1: AF=0.70 but AFALL=0.35 (spanning deletion) -> below 0.5, stays A
        // pos 2: FORMAT/AF=0.80 -> T
        // pos 3: FORMAT/GT=0/1 -> 0.50 -> G
        // pos 4: FORMAT/GT=1 -> 1.0 -> C
        // pos 5: FORMAT/GT=./. -> 0.0 -> A
        // pos 6: bare VCF (no INFO AF, no FORMAT) -> 1.0 -> T
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=10>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             ##INFO=<ID=AFALL,Number=A,Type=Float,Description=\"AFALL\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             ctg1\t1\t.\tA\tC\t.\tPASS\tAF=0.70;AFALL=0.35\tGT\t1\n\
             ctg1\t2\t.\tA\tT\t.\tPASS\t.\tGT:AF\t0/1:0.80\n\
             ctg1\t3\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n\
             ctg1\t4\t.\tA\tC\t.\tPASS\t.\tGT\t1\n\
             ctg1\t5\t.\tA\tT\t.\tPASS\t.\tGT\t./.\n\
             ctg1\t6\t.\tA\tT\t.\tPASS\t.\t.\t.\n",
        )
        .unwrap();

        let out_fa = dir.join("cons.fa");
        let s = run(&ref_fa, &vcf, &out_fa, &ConsensusConfig::default()).unwrap();
        assert_eq!(
            read_fasta_records(&out_fa),
            vec![("ctg1".into(), "ATGCATAAAA".into())]
        );
        assert_eq!(s.snvs_applied, 4);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn resolves_multiallelic_snvs_and_overlapping_indels_by_highest_af() {
        let dir = temp_dir("conflicts");
        let ref_fa = dir.join("ref.fa");
        // 0..16: ACGTACGTACGTACGT
        std::fs::write(&ref_fa, ">ctg1\nACGTACGTACGTACGT\n").unwrap();
        let vcf = dir.join("calls.vcf");
        // Triallelic SNV at pos 2 (0-based 1, C): A=0.55 and G=0.60 -> G wins, 1 conflict
        // Competing overlapping indels around pos 6..10:
        //   pos 6 CGTA>C (deletes 6..9, AF=0.55)
        //   pos 7 GT>G (deletes 7..8, AF=0.80) -> wins
        //   pos 7 G>GAA (inserts at 7, AF=0.70) -> overlaps winner 7..8, skipped
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=16>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t2\t.\tC\tA,G\t.\tPASS\tAF=0.55,0.60\n\
             ctg1\t6\t.\tCGTA\tC\t.\tPASS\tAF=0.55\n\
             ctg1\t7\t.\tGT\tG\t.\tPASS\tAF=0.80\n\
             ctg1\t7\t.\tG\tGAA\t.\tPASS\tAF=0.70\n",
        )
        .unwrap();

        let out_fa = dir.join("cons.fa");
        let s = run(&ref_fa, &vcf, &out_fa, &ConsensusConfig::default()).unwrap();
        // 0..4 ACGT with pos 1=G -> AGGT
        // 4..8 ACGT with pos 7(T) deleted -> ACG
        // 8..16 ACGTACGT
        assert_eq!(
            read_fasta_records(&out_fa),
            vec![("ctg1".into(), "AGGTACGACGTACGT".into())]
        );
        assert_eq!(s.snvs_applied, 1);
        assert_eq!(s.indels_applied, 1);
        assert_eq!(s.conflicts_resolved, 3);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn opt_in_iupac_codes_and_ambiguous_indel_modes() {
        let dir = temp_dir("iupac");
        let ref_fa = dir.join("ref.fa");
        // 0..12: ACGTACGTACGT
        std::fs::write(&ref_fa, ">ctg1\nACGTACGTACGT\n").unwrap();
        let vcf = dir.join("calls.vcf");
        // pos 1 (A): G at 0.30 + REF A at 0.70 -> R
        // pos 2 (C): T at 0.40 + REF C at 0.60 -> Y
        // pos 3 (G): C at 0.50 + REF G at 0.50 -> S
        // pos 4 (T): A at 0.35 + REF T at 0.65 -> W
        // pos 5 (A): G=0.45, T=0.45, REF=0.10 (<0.20) -> K
        // pos 6 (C): A=0.55, REF=0.45 (<0.20 -> no, 0.45 >= 0.20 -> M!)
        // pos 7 (G): A=0.35, T=0.35, REF=0.30 -> D
        // pos 8 (T): A=0.10 (<0.20) -> stays T
        // pos 9..11 (pos 9 A -> ACG>A del, pos 9..11 AF=0.30 in [0.2, 0.5)) -> Skip vs Mask
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=12>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t1\t.\tA\tG\t.\tPASS\tAF=0.30\n\
             ctg1\t2\t.\tC\tT\t.\tPASS\tAF=0.40\n\
             ctg1\t3\t.\tG\tC\t.\tPASS\tAF=0.50\n\
             ctg1\t4\t.\tT\tA\t.\tPASS\tAF=0.35\n\
             ctg1\t5\t.\tA\tG,T\t.\tPASS\tAF=0.45,0.45\n\
             ctg1\t6\t.\tC\tA\t.\tPASS\tAF=0.55\n\
             ctg1\t7\t.\tG\tA,T\t.\tPASS\tAF=0.35,0.35\n\
             ctg1\t8\t.\tT\tA\t.\tPASS\tAF=0.10\n\
             ctg1\t9\t.\tACG\tA\t.\tPASS\tAF=0.30\n",
        )
        .unwrap();

        // Off by default: only pos 3 (G>C, 0.50) and pos 6 (C>A, 0.55) apply.
        let strict_fa = dir.join("strict.fa");
        run(&ref_fa, &vcf, &strict_fa, &ConsensusConfig::default()).unwrap();
        assert_eq!(
            read_fasta_records(&strict_fa),
            vec![("ctg1".into(), "ACCTAAGTACGT".into())]
        );

        // With --iupac-min-af 0.20 and --ambiguous-indel skip:
        let iupac_fa = dir.join("iupac.fa");
        let cfg_iupac = ConsensusConfig {
            iupac_min_af: Some(0.20),
            ambiguous_indel: AmbiguousIndel::Skip,
            ..Default::default()
        };
        let s_iupac = run(&ref_fa, &vcf, &iupac_fa, &cfg_iupac).unwrap();
        assert_eq!(
            read_fasta_records(&iupac_fa),
            vec![("ctg1".into(), "RYSWKMDTACGT".into())]
        );
        assert_eq!(s_iupac.iupac_bases, 7);
        assert_eq!(s_iupac.masked_bases, 0);

        // With --iupac-min-af 0.20 and --ambiguous-indel mask: deleted span 9..11 becomes NN.
        let mask_ind_fa = dir.join("mask_ind.fa");
        let cfg_mask_ind = ConsensusConfig {
            iupac_min_af: Some(0.20),
            ambiguous_indel: AmbiguousIndel::Mask,
            ..Default::default()
        };
        let s_mask_ind = run(&ref_fa, &vcf, &mask_ind_fa, &cfg_mask_ind).unwrap();
        assert_eq!(
            read_fasta_records(&mask_ind_fa),
            vec![("ctg1".into(), "RYSWKMDTANNT".into())]
        );
        assert_eq!(s_mask_ind.masked_bases, 2);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn bam_depth_masking_true_deletion_depth_primers_mask_bed_and_trim_ns() {
        let dir = temp_dir("bam_mask");
        let ref_fa = dir.join("ref.fa");
        // 60 bp: ACGT repeated 15 times
        let ref_seq: Vec<u8> = b"ACGT".iter().copied().cycle().take(60).collect();
        std::fs::write(
            &ref_fa,
            format!(">ctg1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let primer_bed = dir.join("primers.bed");
        std::fs::write(&primer_bed, "ctg1\t0\t10\n").unwrap();
        let mask_bed = dir.join("mask.bed");
        // BED masks 20..22 (overrides SNV at pos 21)
        std::fs::write(&mask_bed, "ctg1\t20\t22\n").unwrap();

        let bam_path = dir.join("reads.bam");
        let mut reads: Vec<(i32, &str, i64, Vec<u8>, CigarString)> = Vec::new();
        // - 15 amplicon reads starting at 0 ending at 15 (start inside primer 0..10, so 0..10 stays uncovered)
        for i in 0..15 {
            reads.push((
                0,
                "p",
                0,
                ref_seq[0..15].to_vec(),
                CigarString(vec![Cigar::Match(15)]),
            ));
            let _ = i;
        }
        // - 12 template reads covering 10..45, carrying a 3-bp deletion at 30..33
        //   (so 10..45 has depth 12 >= 10, including deleted 30..33; 45..60 has depth 0 < 10)
        for _ in 0..12 {
            let mut s = ref_seq[10..30].to_vec();
            s.extend_from_slice(&ref_seq[33..45]);
            reads.push((
                0,
                "t",
                10,
                s,
                CigarString(vec![Cigar::Match(20), Cigar::Del(3), Cigar::Match(12)]),
            ));
        }
        let read_refs: Vec<(i32, &str, i64, &[u8], CigarString)> = reads
            .iter()
            .enumerate()
            .map(|(idx, (tid, prefix, pos, s, c))| {
                let name = Box::leak(format!("{prefix}_{idx}").into_boxed_str());
                (*tid, &*name, *pos, s.as_slice(), c.clone())
            })
            .collect();
        write_bam(&bam_path, &[("ctg1", 60)], &read_refs);

        let vcf = dir.join("calls.vcf");
        // - POS=15 (0-based 14, G->T, AF=0.9): covered (12x) -> T
        // - POS=21 (0-based 20, A->C, AF=0.9): inside mask.bed 20..22 -> masked
        // - POS=30 (0-based 29..33): 3-bp del 30..33, AF=0.95 -> depth counted via dels -> applied!
        // - POS=50 (0-based 49, C->A, AF=0.9): 0x depth -> masked
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=60>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t15\t.\tG\tT\t.\tPASS\tAF=0.9\n\
             ctg1\t21\t.\tA\tC\t.\tPASS\tAF=0.9\n\
             ctg1\t30\t.\tCGTAC\tCT\t.\tPASS\tAF=0.95\n\
             ctg1\t50\t.\tC\tA\t.\tPASS\tAF=0.9\n",
        )
        .unwrap();
        // Wait: check pos 30 1-based -> pos0=29: ref_seq[29..33] = C(29) G(30) T(31) A(32).
        // So CGTAC is 5 bases 29..34 = C G T A C; deleting 30..33 leaves C C (pos 29, 33)? Actually 29=C, 30=G, 31=T, 32=A, 33=C!
        // Let's make the deletion exact: pos0=29 is C(1-based 30); 30..33 is GTA -> REF=CGTA, ALT=C!
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=60>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t15\t.\tG\tT\t.\tPASS\tAF=0.9\n\
             ctg1\t21\t.\tA\tC\t.\tPASS\tAF=0.9\n\
             ctg1\t30\t.\tCGTA\tC\t.\tPASS\tAF=0.95\n\
             ctg1\t50\t.\tC\tA\t.\tPASS\tAF=0.9\n",
        )
        .unwrap();

        // Full masked output (mask_char=N, trim_ns=false):
        let full_fa = dir.join("full.fa");
        let cfg_full = ConsensusConfig {
            bam: Some(bam_path.clone()),
            mask: Some(mask_bed.clone()),
            primers: Some(primer_bed.clone()),
            min_depth: 10,
            ..Default::default()
        };
        let s_full = run(&ref_fa, &vcf, &full_fa, &cfg_full).unwrap();
        let seq_full = &read_fasta_records(&full_fa)[0].1;
        assert_eq!(seq_full.len(), 57); // 60 - 3 bp deletion
        assert_eq!(&seq_full[..10], "NNNNNNNNNN");
        assert_eq!(seq_full.as_bytes()[14], b'T'); // SNV at 14
        assert_eq!(&seq_full[20..22], "NN"); // BED mask
        assert_eq!(&seq_full[seq_full.len() - 15..], "NNNNNNNNNNNNNNN"); // 45..60 low depth
        assert_eq!(s_full.indels_applied, 1);
        assert_eq!(s_full.snvs_applied, 1);
        assert_eq!(s_full.masked_bases, 10 + 2 + 15);
        assert_eq!(s_full.covered_bases, 35); // 10..45

        // With --trim-ns: 10 leading and 15 trailing Ns stripped -> len 32, internal NN kept.
        let trim_fa = dir.join("trim.fa");
        let cfg_trim = ConsensusConfig {
            trim_ns: true,
            ..cfg_full
        };
        let s_trim = run(&ref_fa, &vcf, &trim_fa, &cfg_trim).unwrap();
        let seq_trim = &read_fasta_records(&trim_fa)[0].1;
        assert_eq!(seq_trim.len(), 32);
        assert_eq!(&seq_trim[10..12], "NN");
        assert_eq!(s_trim.trimmed_bases, 25);

        // MaskChar::Dash and MaskChar::Lower
        let dash_fa = dir.join("dash.fa");
        run(
            &ref_fa,
            &vcf,
            &dash_fa,
            &ConsensusConfig {
                bam: Some(bam_path.clone()),
                mask: Some(mask_bed.clone()),
                primers: Some(primer_bed.clone()),
                mask_char: MaskChar::Dash,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(read_fasta_records(&dash_fa)[0].1.starts_with("----------"));

        let low_fa = dir.join("low.fa");
        run(
            &ref_fa,
            &vcf,
            &low_fa,
            &ConsensusConfig {
                bam: Some(bam_path.clone()),
                mask: Some(mask_bed.clone()),
                primers: Some(primer_bed.clone()),
                mask_char: MaskChar::Lower,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(read_fasta_records(&low_fa)[0].1.starts_with("acgtacgtac"));

        // Long reads with a true fixed 3-bp deletion at 30..33 must NOT mask flanking bases 28,29 / 33,34.
        let lr_fa = dir.join("lr.fa");
        let s_lr = run(
            &ref_fa,
            &vcf,
            &lr_fa,
            &ConsensusConfig {
                bam: Some(bam_path),
                mask: Some(mask_bed),
                primers: Some(primer_bed),
                long_reads: true,
                min_depth: 10,
                ..Default::default()
            },
        )
        .unwrap();
        let seq_lr = &read_fasta_records(&lr_fa)[0].1;
        assert_eq!(seq_lr, seq_full);
        assert!(!seq_lr[28..32].contains('N'));
        assert_eq!(s_lr.covered_bases, 35);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn chain_coordinates_cover_indels_mnvs_and_trim_ns() {
        let dir = temp_dir("chain");
        let ref_fa = dir.join("ref.fa");
        // Two contigs:
        // ctg1 (20 bp): insertion +2 at pos 4 (pos0=3), deletion -2 at pos 10 (pos0=9) -> matches bcftools
        // ctg2 (10 bp): equal-length MNV at pos 3 (pos0=2) + leading/trailing Ns in mask
        std::fs::write(
            &ref_fa,
            ">ctg1\nACGTACGTACGTACGTACGT\n>ctg2\nACGTACGTAC\n",
        )
        .unwrap();
        let vcf = dir.join("calls.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=20>\n##contig=<ID=ctg2,length=10>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t4\t.\tT\tTAA\t.\tPASS\tAF=1.0\n\
             ctg1\t10\t.\tCGT\tC\t.\tPASS\tAF=1.0\n\
             ctg2\t3\t.\tGT\tCA\t.\tPASS\tAF=1.0\n",
        )
        .unwrap();

        let out_fa = dir.join("cons.fa");
        let chain_path = dir.join("out.chain");
        run(
            &ref_fa,
            &vcf,
            &out_fa,
            &ConsensusConfig {
                chain: Some(chain_path.clone()),
                prefix: Some("S1_".into()),
                ..Default::default()
            },
        )
        .unwrap();
        let chain = std::fs::read_to_string(&chain_path).unwrap();
        assert_eq!(
            chain,
            "chain 18 ctg1 20 + 0 20 S1_ctg1 20 + 0 20 1\n4 0 2\n6 2 0\n8\n\n\
             chain 10 ctg2 10 + 0 10 S1_ctg2 10 + 0 10 2\n10\n\n"
        );

        // Test --trim-ns + --mask BED clipping ctg1 boundaries [0,2) and [18,20)
        let mask_bed = dir.join("edge.bed");
        std::fs::write(&mask_bed, "ctg1\t0\t2\nctg1\t18\t20\n").unwrap();
        let trim_fa = dir.join("trim.fa");
        let trim_chain = dir.join("trim.chain");
        run(
            &ref_fa,
            &vcf,
            &trim_fa,
            &ConsensusConfig {
                mask: Some(mask_bed),
                chain: Some(trim_chain.clone()),
                trim_ns: true,
                ..Default::default()
            },
        )
        .unwrap();
        let clipped_chain = std::fs::read_to_string(&trim_chain).unwrap();
        // ctg1 loses leading 2 and trailing 2 -> ref 2..18, q len 16:
        // Block 1 clipped: r=2..4 (len 2, q=0..2); Block 2: r=4..10 (len 6); Block 3 clipped: r=12..18 (len 6)
        assert!(
            clipped_chain.starts_with(
                "chain 14 ctg1 20 + 2 18 ctg1 16 + 0 16 1\n2 0 2\n6 2 0\n6\n\n"
            ),
            "{clipped_chain}"
        );

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn reports_uncalled_major_diffs_and_depth_threshold_warning() {
        let dir = temp_dir("uncalled_diff");
        let ref_fa = dir.join("ref.fa");
        let ref_seq: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(40).collect();
        std::fs::write(
            &ref_fa,
            format!(">ctg1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
        )
        .unwrap();

        let bam_path = dir.join("reads.bam");
        let mut alt_seq = ref_seq[..15].to_vec();
        alt_seq[5] = b'T'; // uncalled SNV (ref was C)
        alt_seq.extend_from_slice(&ref_seq[20..40]); // 5-bp uncalled deletion at 15..20
        let cigar = CigarString(vec![Cigar::Match(15), Cigar::Del(5), Cigar::Match(20)]);
        let read_names: Vec<String> = (0..12).map(|i| format!("r_{i}")).collect();
        let reads: Vec<(i32, &str, i64, &[u8], CigarString)> = read_names
            .iter()
            .map(|n| (0, n.as_str(), 0i64, alt_seq.as_slice(), cigar.clone()))
            .collect();
        write_bam(&bam_path, &[("ctg1", 40)], &reads);

        let vcf = dir.join("calls.vcf");
        // Empty PASS calls with ##minorcall_min_depth=20 while consensus runs with --min-depth 10
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##minorcall_min_depth=20\n##contig=<ID=ctg1,length=40>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        )
        .unwrap();

        let out_fa = dir.join("cons.fa");
        let s = run(
            &ref_fa,
            &vcf,
            &out_fa,
            &ConsensusConfig {
                bam: Some(bam_path),
                min_depth: 10,
                ..Default::default()
            },
        )
        .unwrap();
        // Sequence stays strictly reference (never alters uncalled positions)
        assert_eq!(
            read_fasta_records(&out_fa)[0].1,
            std::str::from_utf8(&ref_seq).unwrap()
        );
        // 1 uncalled SNV + 1 contiguous 5-bp deletion event = 2 diffs
        assert_eq!(s.uncalled.len(), 2);
        assert_eq!(s.depth_threshold_warning, Some((10, 20)));
        let rendered = render_summary(&s, &crate::report::Style::plain());
        assert!(rendered.contains("consensus --min-depth (10) is below VCF ##minorcall_min_depth (20)"));
        assert!(rendered.contains("2 sites where at least 80% of reads differ from the reference"));
        assert!(rendered.contains("      6: 100.0% of 12 reads have T, reference C\n"));
        assert!(rendered.contains("      16-20: 100.0% of 12 reads delete CGTAC\n"));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn validation_errors_and_multithreaded_multi_contig_determinism() {
        let dir = temp_dir("mt_val");
        let ref_fa = dir.join("ref.fa");
        let seq1: Vec<u8> = b"ACGTACGTAC".iter().copied().cycle().take(50).collect();
        let seq2: Vec<u8> = b"TGCATGCATG".iter().copied().cycle().take(40).collect();
        let seq3: Vec<u8> = b"GATTACAGAT".iter().copied().cycle().take(30).collect();
        std::fs::write(
            &ref_fa,
            format!(
                ">c1\n{}\n>c2\n{}\n>c3\n{}\n",
                std::str::from_utf8(&seq1).unwrap(),
                std::str::from_utf8(&seq2).unwrap(),
                std::str::from_utf8(&seq3).unwrap(),
            ),
        )
        .unwrap();

        let vcf = dir.join("calls.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=c1,length=50>\n##contig=<ID=c2,length=40>\n##contig=<ID=c3,length=30>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             c1\t10\t.\tC\tCAA\t.\tPASS\tAF=0.9\n\
             c2\t8\t.\tA\tG\t.\tPASS\tAF=0.8\n\
             c3\t12\t.\tCAG\tC\t.\tPASS\tAF=0.9\n",
        )
        .unwrap();

        let bam_path = dir.join("reads.bam");
        let mut reads = Vec::new();
        for tid in 0..3 {
            let s = match tid {
                0 => &seq1,
                1 => &seq2,
                _ => &seq3,
            };
            for idx in 0..12 {
                reads.push((
                    tid,
                    format!("r_{tid}_{idx}"),
                    0i64,
                    s.as_slice(),
                    CigarString(vec![Cigar::Match(s.len() as u32)]),
                ));
            }
        }
        let read_refs: Vec<(i32, &str, i64, &[u8], CigarString)> = reads
            .iter()
            .map(|(t, n, p, s, c)| (*t, n.as_str(), *p, *s, c.clone()))
            .collect();
        write_bam(&bam_path, &[("c1", 50), ("c2", 40), ("c3", 30)], &read_refs);

        // Validation failures
        let out_err = dir.join("err.fa");
        assert!(run(
            &ref_fa,
            &vcf,
            &out_err,
            &ConsensusConfig {
                name: Some("X".into()),
                prefix: Some("P".into()),
                ..Default::default()
            },
        )
        .is_err());
        assert!(run(
            &ref_fa,
            &vcf,
            &out_err,
            &ConsensusConfig {
                name: Some("X".into()),
                ..Default::default()
            },
        )
        .is_err());
        for bad_af in [0.0, -0.1, 1.1, f64::NAN] {
            assert!(run(
                &ref_fa,
                &vcf,
                &out_err,
                &ConsensusConfig {
                    min_af: bad_af,
                    ..Default::default()
                },
            )
            .is_err());
        }
        for bad_iupac in [0.0, 0.51, f64::NAN] {
            assert!(run(
                &ref_fa,
                &vcf,
                &out_err,
                &ConsensusConfig {
                    iupac_min_af: Some(bad_iupac),
                    ..Default::default()
                },
            )
            .is_err());
        }

        // Byte-identical FASTA and chain for -t 1 vs -t 4 across 3 contigs
        let fa1 = dir.join("t1.fa");
        let ch1 = dir.join("t1.chain");
        let s1 = run(
            &ref_fa,
            &vcf,
            &fa1,
            &ConsensusConfig {
                bam: Some(bam_path.clone()),
                chain: Some(ch1.clone()),
                threads: 1,
                ..Default::default()
            },
        )
        .unwrap();

        let fa4 = dir.join("t4.fa");
        let ch4 = dir.join("t4.chain");
        let s4 = run(
            &ref_fa,
            &vcf,
            &fa4,
            &ConsensusConfig {
                bam: Some(bam_path),
                chain: Some(ch4.clone()),
                threads: 4,
                ..Default::default()
            },
        )
        .unwrap();

        assert_eq!(std::fs::read(&fa1).unwrap(), std::fs::read(&fa4).unwrap());
        assert_eq!(std::fs::read(&ch1).unwrap(), std::fs::read(&ch4).unwrap());
        assert_eq!(s1.contigs, 3);
        assert_eq!(s1.total_out_bases, s4.total_out_bases);
        assert_eq!(s1.median_depth, s4.median_depth);
        assert_eq!(s1.snvs_applied, s4.snvs_applied);
        assert_eq!(s1.indels_applied, s4.indels_applied);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn auditor_edge_cases_f32_boundary_snv_vs_edit_and_masked_ins_boundary() {
        let dir = temp_dir("auditor_edges");
        let ref_fa = dir.join("ref.fa");
        // 0..24: ACGTACGTACGTACGTACGTACGT
        std::fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
        let mask_bed = dir.join("mask.bed");
        // Masks [20, 24) (0-based). Pure insertion normalized at 20..20 sits right on boundary.
        std::fs::write(&mask_bed, "c1\t20\t24\n").unwrap();
        let vcf = dir.join("calls.vcf");
        // 0..24: A C G T A C G T A C G T A C G T A C G T A C G T
        // - POS=1  (pos0=0):  SNV A->C AF=0.70 (exact f32 threshold vs --min-af 0.70)
        // - POS=2  (pos0=1):  SNV C->T AF=0.80 (exact f32 + ref_af=0.20 vs --iupac-min-af 0.20 -> Y)
        // - POS=5  (pos0=4..6): MNV AC->TT AF=0.55 vs POS=5 (pos0=4): SNV A->G AF=0.95 -> SNV wins
        // - POS=8  (pos0=7):  TAC->T del [8..10) AF=0.55 vs POS=9 (pos0=8): SNV A->G AF=0.85 -> SNV wins
        // - POS=13 (pos0=12..14): AC->GT MNV AF=0.90 vs POS=13 (pos0=12): SNV A->T AF=0.60 -> MNV wins
        // - POS=20 (pos0=19): T->TAA (insertion at 20..20, touching masked [20,24)) -> masked/skipped
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=c1,length=24>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             c1\t1\t.\tA\tC\t.\tPASS\tAF=0.70\n\
             c1\t2\t.\tC\tT\t.\tPASS\tAF=0.80\n\
             c1\t5\t.\tAC\tTT\t.\tPASS\tAF=0.55\n\
             c1\t5\t.\tA\tG\t.\tPASS\tAF=0.95\n\
             c1\t8\t.\tTAC\tT\t.\tPASS\tAF=0.55\n\
             c1\t9\t.\tA\tG\t.\tPASS\tAF=0.85\n\
             c1\t13\t.\tAC\tGT\t.\tPASS\tAF=0.90\n\
             c1\t13\t.\tA\tT\t.\tPASS\tAF=0.60\n\
             c1\t20\t.\tT\tTAA\t.\tPASS\tAF=0.99\n",
        )
        .unwrap();

        // 1) --min-af 0.50: all 3 conflicts (SNV 0.95 > MNV 0.55, SNV 0.85 > Del 0.55, MNV 0.90 > SNV 0.60) resolve by highest AF.
        let out_fa = dir.join("out.fa");
        let s = run(
            &ref_fa,
            &vcf,
            &out_fa,
            &ConsensusConfig {
                mask: Some(mask_bed.clone()),
                min_af: 0.50,
                ..Default::default()
            },
        )
        .unwrap();
        let out_seq = &read_fasta_records(&out_fa)[0].1;
        assert_eq!(out_seq.len(), 24);
        assert_eq!(&out_seq[..2], "CT");
        assert_eq!(out_seq.as_bytes()[4], b'G');
        assert_eq!(out_seq.as_bytes()[8], b'G');
        assert_eq!(&out_seq[12..14], "GT");
        assert_eq!(&out_seq[20..24], "NNNN");
        assert_eq!(s.unsupported_records, 0);
        assert_eq!(s.indels_applied, 0);
        assert_eq!(s.mnvs_applied, 1);
        assert_eq!(s.snvs_applied, 4); // pos 0 (C), 1 (T), 4 (G), 8 (G)
        assert_eq!(s.conflicts_resolved, 3);

        // 2) Exact f32 threshold: --min-af 0.70 keeps AF=0.70 at pos 0; --iupac-min-af 0.20 keeps ref=0.20 at pos 1 ('Y').
        let iupac_fa = dir.join("iupac.fa");
        let s_iupac = run(
            &ref_fa,
            &vcf,
            &iupac_fa,
            &ConsensusConfig {
                mask: Some(mask_bed),
                min_af: 0.70,
                iupac_min_af: Some(0.20),
                ..Default::default()
            },
        )
        .unwrap();
        let i_seq = &read_fasta_records(&iupac_fa)[0].1;
        assert_eq!(&i_seq[..2], "MY");
        assert_eq!(i_seq.as_bytes()[4], b'G');
        assert_eq!(i_seq.as_bytes()[8], b'G');
        assert_eq!(&i_seq[12..14], "GT");
        assert_eq!(s_iupac.iupac_bases, 2); // pos 0 (0.70/0.30 -> M), pos 1 (0.80/0.20 -> Y)
        assert_eq!(s_iupac.snvs_applied, 2); // pos 4 (0.95), pos 8 (0.85)

        // 3) Strict --min-af 0.70 without IUPAC applies AF=0.70 cleanly (no f32 loss).
        let strict_fa = dir.join("strict.fa");
        let s_strict = run(
            &ref_fa,
            &vcf,
            &strict_fa,
            &ConsensusConfig {
                min_af: 0.70,
                ..Default::default()
            },
        )
        .unwrap();
        let s_seq = &read_fasta_records(&strict_fa)[0].1;
        assert_eq!(&s_seq[..2], "CT");
        assert_eq!(s_strict.snvs_applied, 4);

        // Whitespace / empty --name and --prefix fail validation.
        for bad in ["", " ", "a b"] {
            assert!(run(
                &ref_fa,
                &vcf,
                &out_fa,
                &ConsensusConfig {
                    name: Some(bad.into()),
                    ..Default::default()
                },
            )
            .is_err());
            assert!(run(
                &ref_fa,
                &vcf,
                &out_fa,
                &ConsensusConfig {
                    prefix: Some(bad.into()),
                    ..Default::default()
                },
            )
            .is_err());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn default_mode_rejects_dot_filter_and_non_pass_as_filter_alleles() {
        let dir = temp_dir("as_filter");
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, ">ctg1\nACGTACGTAC\n").unwrap();
        let vcf = dir.join("calls.vcf");
        // pos 1: FILTER=PASS, ALT=C,G, AS_FILTER=PASS,LOW_DEPTH, AF=0.1,0.9 -> G must be skipped.
        // pos 2: FILTER=PASS, ALT=A,T, AS_FILTER=LOW_DEPTH,PASS, AF=0.9,0.8 -> T applied, A skipped.
        // pos 5: FILTER=., ALT=T, AF=0.9 -> skipped by default, applied with include_filtered.
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=10>\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
             ##INFO=<ID=AS_FILTER,Number=A,Type=String,Description=\"Per-ALT filter\">\n\
             ##FILTER=<ID=LOW_DEPTH,Description=\"low\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg1\t1\t.\tA\tC,G\t.\tPASS\tAF=0.1,0.9;AS_FILTER=PASS,LOW_DEPTH\n\
             ctg1\t2\t.\tC\tA,T\t.\tPASS\tAF=0.9,0.8;AS_FILTER=LOW_DEPTH,PASS\n\
             ctg1\t5\t.\tA\tT\t.\t.\tAF=0.9\n",
        )
        .unwrap();

        let out_default = dir.join("default.fa");
        run(&ref_fa, &vcf, &out_default, &ConsensusConfig::default()).unwrap();
        assert_eq!(
            read_fasta_records(&out_default),
            vec![("ctg1".into(), "ATGTACGTAC".into())]
        );

        let out_incl = dir.join("incl.fa");
        run(
            &ref_fa,
            &vcf,
            &out_incl,
            &ConsensusConfig {
                include_filtered: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            read_fasta_records(&out_incl),
            vec![("ctg1".into(), "GAGTTCGTAC".into())]
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn non_repeat_ref(len: usize) -> Vec<u8> {
        let seed = b"ACGTGCATGCTAGCATCGA"; // 19 bp prime length, free of short period 1..6 runs >= 8
        (0..len).map(|i| seed[i % seed.len()]).collect()
    }

    fn empty_vcf(path: &Path, contigs: &[(&str, usize)], extra_records: &[&str]) {
        let mut txt = String::from(
            "##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n",
        );
        for &(name, len) in contigs {
            txt.push_str(&format!("##contig=<ID={name},length={len}>\n"));
        }
        txt.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for rec in extra_records {
            txt.push_str(rec);
            txt.push('\n');
        }
        std::fs::write(path, txt).unwrap();
    }

    fn sub_window_seq(ref_seq: &[u8], start: usize, len: usize, shift: u8) -> Vec<u8> {
        let mut s = ref_seq.to_vec();
        for b in &mut s[start..start + len] {
            let idx = b"ACGT".iter().position(|&x| x == *b).unwrap();
            *b = b"ACGT"[(idx + shift as usize) % 4];
        }
        s
    }

    #[test]
    fn pair_window_eqx_matches_m_cigar() {
        let dir = temp_dir("pw_eqx");
        let ref_seq = non_repeat_ref(200);
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, format!(">c1\n{}\n", std::str::from_utf8(&ref_seq).unwrap())).unwrap();
        let vcf = dir.join("calls.vcf");
        empty_vcf(&vcf, &[("c1", 200)], &[]);

        let alt_seq = sub_window_seq(&ref_seq, 100, 5, 1);
        let m_cig = CigarString(vec![
            Cigar::Match(100),
            Cigar::Del(1),
            Cigar::Match(4),
            Cigar::Ins(1),
            Cigar::Match(95),
        ]);
        let eqx_cig = CigarString(vec![
            Cigar::Equal(100),
            Cigar::Del(1),
            Cigar::Equal(1),
            Cigar::Diff(2),
            Cigar::Equal(1),
            Cigar::Ins(1),
            Cigar::Equal(95),
        ]);
        let bam_m = dir.join("m.bam");
        let bam_eqx = dir.join("eqx.bam");
        let reads_m: Vec<_> = (0..10)
            .map(|i| (0, Box::leak(format!("r{i}").into_boxed_str()) as &str, 0i64, alt_seq.as_slice(), m_cig.clone()))
            .collect();
        let reads_eqx: Vec<_> = (0..10)
            .map(|i| (0, Box::leak(format!("r{i}").into_boxed_str()) as &str, 0i64, alt_seq.as_slice(), eqx_cig.clone()))
            .collect();
        write_bam(&bam_m, &[("c1", 200)], &reads_m);
        write_bam(&bam_eqx, &[("c1", 200)], &reads_eqx);

        let fa_m = dir.join("m.fa");
        let fa_eqx = dir.join("eqx.fa");
        let sm = run(
            &ref_fa,
            &vcf,
            &fa_m,
            &ConsensusConfig {
                bam: Some(bam_m),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        let se = run(
            &ref_fa,
            &vcf,
            &fa_eqx,
            &ConsensusConfig {
                bam: Some(bam_eqx),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(sm.read_windows.len(), 1);
        assert_eq!(std::fs::read(&fa_m).unwrap(), std::fs::read(&fa_eqx).unwrap());
        assert_eq!(se.read_windows, sm.read_windows);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pair_window_rejects_read_end_cliff_and_clean_selection_bias() {
        let dir = temp_dir("pw_bias");
        let ref_seq = non_repeat_ref(200);
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, format!(">c1\n{}\n", std::str::from_utf8(&ref_seq).unwrap())).unwrap();
        let vcf = dir.join("calls.vcf");
        empty_vcf(&vcf, &[("c1", 200)], &[]);

        let maj_seq = sub_window_seq(&ref_seq, 100, 5, 1);
        let min_seq = sub_window_seq(&ref_seq, 100, 5, 2);

        // 1) Read-end cliff: 95 reads end at 108 (inside [92, 113)), 5 span full 200 bp with minority.
        let bam_cliff = dir.join("cliff.bam");
        let short_cig = CigarString(vec![Cigar::Match(100), Cigar::Del(1), Cigar::Match(4), Cigar::Ins(1), Cigar::Match(3)]);
        let long_cig = CigarString(vec![Cigar::Match(100), Cigar::Del(1), Cigar::Match(4), Cigar::Ins(1), Cigar::Match(95)]);
        let mut cliff_reads = Vec::new();
        for i in 0..95 {
            cliff_reads.push((0, Box::leak(format!("s{i}").into_boxed_str()) as &str, 0i64, &maj_seq[..108], short_cig.clone()));
        }
        for i in 0..5 {
            cliff_reads.push((0, Box::leak(format!("l{i}").into_boxed_str()) as &str, 0i64, min_seq.as_slice(), long_cig.clone()));
        }
        write_bam(&bam_cliff, &[("c1", 200)], &cliff_reads);
        let out_cliff = dir.join("cliff.fa");
        let sc = run(
            &ref_fa,
            &vcf,
            &out_cliff,
            &ConsensusConfig {
                bam: Some(bam_cliff),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(sc.read_windows.is_empty());
        assert_eq!(read_fasta_records(&out_cliff)[0].1.as_bytes()[100..105], ref_seq[100..105]);

        // 2) Clean selection bias: 60% majority (45 with flank del at 109, 15 clean) + 40% clean minority.
        let bam_sel = dir.join("sel.bam");
        let del_cig = CigarString(vec![
            Cigar::Match(100),
            Cigar::Del(1),
            Cigar::Match(4),
            Cigar::Ins(1),
            Cigar::Match(4),
            Cigar::Del(1),
            Cigar::Match(90),
        ]);
        let mut maj_del_seq = maj_seq[..109].to_vec();
        maj_del_seq.extend_from_slice(&maj_seq[110..]);
        let mut sel_reads = Vec::new();
        for i in 0..45 {
            sel_reads.push((0, Box::leak(format!("d{i}").into_boxed_str()) as &str, 0i64, maj_del_seq.as_slice(), del_cig.clone()));
        }
        for i in 0..15 {
            sel_reads.push((0, Box::leak(format!("c{i}").into_boxed_str()) as &str, 0i64, maj_seq.as_slice(), long_cig.clone()));
        }
        for i in 0..40 {
            sel_reads.push((0, Box::leak(format!("m{i}").into_boxed_str()) as &str, 0i64, min_seq.as_slice(), long_cig.clone()));
        }
        write_bam(&bam_sel, &[("c1", 200)], &sel_reads);
        let out_sel = dir.join("sel.fa");
        let ss = run(
            &ref_fa,
            &vcf,
            &out_sel,
            &ConsensusConfig {
                bam: Some(bam_sel),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(ss.read_windows.is_empty());
        assert_eq!(read_fasta_records(&out_sel)[0].1.as_bytes()[100..105], ref_seq[100..105]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pair_window_touching_windows_keep_boundary_insertion() {
        let dir = temp_dir("pw_touch");
        let ref_seq = non_repeat_ref(200);
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, format!(">c1\n{}\n", std::str::from_utf8(&ref_seq).unwrap())).unwrap();
        let vcf = dir.join("calls.vcf");
        // 1-based pos 113 (0-based 112), inserting TT right at 0-based 113 between [92,113) and [113,134).
        let anchor = char::from(ref_seq[112]);
        let ins = if anchor == 'T' { "CC" } else { "TT" };
        let rec = format!("c1\t113\t.\t{anchor}\t{anchor}{ins}\t.\tPASS\tAF=1.0");
        empty_vcf(&vcf, &[("c1", 200)], &[&rec]);

        let s1 = sub_window_seq(&ref_seq, 100, 5, 1);
        let s2 = sub_window_seq(&s1, 121, 5, 1);
        let mut rseq = s2[..113].to_vec();
        rseq.extend_from_slice(ins.as_bytes());
        rseq.extend_from_slice(&s2[113..]);
        let cig = CigarString(vec![
            Cigar::Match(100),
            Cigar::Del(1),
            Cigar::Match(4),
            Cigar::Ins(1),
            Cigar::Match(8),
            Cigar::Ins(2),
            Cigar::Match(8),
            Cigar::Del(1),
            Cigar::Match(4),
            Cigar::Ins(1),
            Cigar::Match(74),
        ]);
        let bam_p = dir.join("touch.bam");
        let reads: Vec<_> = (0..20)
            .map(|i| (0, Box::leak(format!("r{i}").into_boxed_str()) as &str, 0i64, rseq.as_slice(), cig.clone()))
            .collect();
        write_bam(&bam_p, &[("c1", 200)], &reads);

        let out_fa = dir.join("out.fa");
        let chain_p = dir.join("out.chain");
        let s = run(
            &ref_fa,
            &vcf,
            &out_fa,
            &ConsensusConfig {
                bam: Some(bam_p),
                chain: Some(chain_p.clone()),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        let cons = read_fasta_records(&out_fa)[0].1.as_bytes().to_vec();
        assert_eq!(cons.len(), 202);
        assert_eq!(&cons[113..115], ins.as_bytes());
        assert_eq!(s.indels_applied, 1);
        assert_eq!(s.read_windows.len(), 2);
        let chain_txt = std::fs::read_to_string(&chain_p).unwrap();
        assert!(chain_txt.contains("200 + 0 200 c1 202 + 0 202"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pair_window_respects_baseq_primer_overhang_and_split_junction() {
        let dir = temp_dir("pw_filters");
        let ref_seq = non_repeat_ref(200);
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, format!(">c1\n{}\n", std::str::from_utf8(&ref_seq).unwrap())).unwrap();
        let vcf = dir.join("calls.vcf");
        empty_vcf(&vcf, &[("c1", 200)], &[]);
        let alt_seq = sub_window_seq(&ref_seq, 100, 5, 1);

        let mut header = Header::new();
        let mut sq = BamHeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "c1").push_tag(b"LN", 200usize);
        header.push_record(&sq);

        // 1) Low baseq: 10 Q40 ref + 40 Q2 alt reads with --min-baseq 20 -> keeps ref.
        let bam_bq = dir.join("bq.bam");
        {
            let mut w = Writer::from_path(&bam_bq, &header, Format::Bam).unwrap();
            let ref_cig = CigarString(vec![Cigar::Match(200)]);
            let alt_cig = CigarString(vec![Cigar::Match(100), Cigar::Del(1), Cigar::Match(4), Cigar::Ins(1), Cigar::Match(95)]);
            for i in 0..10 {
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&ref_cig), &ref_seq, &[40u8; 200]);
                rec.set_tid(0); rec.set_pos(0); rec.set_mapq(60);
                w.write(&rec).unwrap();
            }
            for i in 0..40 {
                let mut rec = Record::new();
                rec.set(format!("a{i}").as_bytes(), Some(&alt_cig), &alt_seq, &[2u8; 200]);
                rec.set_tid(0); rec.set_pos(0); rec.set_mapq(60);
                w.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_bq, None, bam::index::Type::Bai, 1).unwrap();
        let out_bq = dir.join("bq.fa");
        let sbq = run(
            &ref_fa,
            &vcf,
            &out_bq,
            &ConsensusConfig {
                bam: Some(bam_bq),
                long_reads: true,
                min_depth: 5,
                min_baseq: 20,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(sbq.read_windows.is_empty());

        // 2) Primer overhang (primer 70..90, reads end at 113 with 30S) and split junction (SA + 20S at 113).
        let primers_p = dir.join("primers.bed");
        std::fs::write(&primers_p, "c1\t70\t90\tR1\n").unwrap();
        let bam_ov = dir.join("ov.bam");
        let bam_sa = dir.join("sa.bam");
        for (path, with_sa) in [(&bam_ov, false), (&bam_sa, true)] {
            let mut w = Writer::from_path(path, &header, Format::Bam).unwrap();
            let ref_cig = CigarString(vec![Cigar::Match(200)]);
            let clip_len = if with_sa { 20u32 } else { 30u32 };
            let ov_cig = CigarString(vec![
                Cigar::Match(100),
                Cigar::Del(1),
                Cigar::Match(4),
                Cigar::Ins(1),
                Cigar::Match(8),
                Cigar::SoftClip(clip_len),
            ]);
            let mut ov_seq = alt_seq[..113].to_vec();
            ov_seq.extend(std::iter::repeat_n(b'A', clip_len as usize));
            for i in 0..10 {
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&ref_cig), &ref_seq, &[30u8; 200]);
                rec.set_tid(0); rec.set_pos(0); rec.set_mapq(60);
                w.write(&rec).unwrap();
            }
            for i in 0..40 {
                let mut rec = Record::new();
                rec.set(format!("o{i}").as_bytes(), Some(&ov_cig), &ov_seq, &vec![30u8; ov_seq.len()]);
                rec.set_tid(0); rec.set_pos(0); rec.set_mapq(60);
                if with_sa {
                    rec.push_aux(b"SA", rust_htslib::bam::record::Aux::String("c1,150,+,40M,60,0;")).unwrap();
                }
                w.write(&rec).unwrap();
            }
        }
        bam::index::build(&bam_ov, None, bam::index::Type::Bai, 1).unwrap();
        bam::index::build(&bam_sa, None, bam::index::Type::Bai, 1).unwrap();

        let sov = run(
            &ref_fa,
            &vcf,
            &dir.join("ov.fa"),
            &ConsensusConfig {
                bam: Some(bam_ov),
                primers: Some(primers_p),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(sov.read_windows.is_empty());

        let ssa = run(
            &ref_fa,
            &vcf,
            &dir.join("sa.fa"),
            &ConsensusConfig {
                bam: Some(bam_sa),
                long_reads: true,
                min_depth: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(ssa.read_windows.is_empty());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pair_window_iupac_ties_and_low_min_af() {
        let dir = temp_dir("pw_ties");
        let ref_seq = non_repeat_ref(200);
        let ref_fa = dir.join("ref.fa");
        std::fs::write(&ref_fa, format!(">c1\n{}\n", std::str::from_utf8(&ref_seq).unwrap())).unwrap();
        let vcf = dir.join("calls.vcf");
        empty_vcf(&vcf, &[("c1", 200)], &[]);

        let cig = CigarString(vec![Cigar::Match(100), Cigar::Del(1), Cigar::Match(4), Cigar::Ins(1), Cigar::Match(95)]);
        // Construct two 50:50 haplotypes:
        // - pos 95 (in 8bp flank): 50% ref, 50% alt1
        // - pos 100..104: pos 100=100% alt1; pos 101=50% ref / 50% alt1; pos 102=50% alt1 / 50% alt2; pos 103..104=100% alt1
        let alt_b = |p: usize, k: usize| {
            let idx = b"ACGT".iter().position(|&x| x == ref_seq[p]).unwrap();
            b"ACGT"[(idx + k) % 4]
        };
        let h1 = sub_window_seq(&ref_seq, 100, 5, 1);
        let mut h2 = sub_window_seq(&ref_seq, 100, 5, 1);
        h2[95] = alt_b(95, 1);
        h2[101] = ref_seq[101];
        h2[102] = alt_b(102, 2);

        let bam_tie = dir.join("tie.bam");
        let mut reads = Vec::new();
        for i in 0..10 {
            reads.push((0, Box::leak(format!("a{i}").into_boxed_str()) as &str, 0i64, h1.as_slice(), cig.clone()));
            reads.push((0, Box::leak(format!("b{i}").into_boxed_str()) as &str, 0i64, h2.as_slice(), cig.clone()));
        }
        write_bam(&bam_tie, &[("c1", 200)], &reads);

        // 1) Without IUPAC: 50:50 Ref/Alt keeps Ref; 50:50 Alt1/Alt2 picks alphabetically smaller Alt.
        let out_no_iupac = dir.join("no_iupac.fa");
        run(
            &ref_fa,
            &vcf,
            &out_no_iupac,
            &ConsensusConfig {
                bam: Some(bam_tie.clone()),
                long_reads: true,
                min_depth: 5,
                min_af: 0.5,
                ..Default::default()
            },
        )
        .unwrap();
        let seq_ni = read_fasta_records(&out_no_iupac)[0].1.as_bytes().to_vec();
        assert_eq!(seq_ni[95], ref_seq[95]);
        assert_eq!(seq_ni[101], ref_seq[101]);
        assert_eq!(seq_ni[102], alt_b(102, 1).min(alt_b(102, 2)));

        // 2) With --iupac-min-af 0.25: flank pos 95 and 50:50 pair positions emit IUPAC codes.
        let out_iupac = dir.join("iupac.fa");
        let si = run(
            &ref_fa,
            &vcf,
            &out_iupac,
            &ConsensusConfig {
                bam: Some(bam_tie),
                long_reads: true,
                min_depth: 5,
                min_af: 0.5,
                iupac_min_af: Some(0.25),
                ..Default::default()
            },
        )
        .unwrap();
        let seq_iu = read_fasta_records(&out_iupac)[0].1.as_bytes().to_vec();
        assert!(!is_acgt(seq_iu[95]));
        assert!(!is_acgt(seq_iu[101]));
        assert!(!is_acgt(seq_iu[102]));
        assert_eq!(si.iupac_bases, 3);

        // 3) --min-af 0.30 with 35/35/30 split at pos 102 keeps Ref (effective floor 0.5).
        let bam_low = dir.join("low.bam");
        let mut t1 = sub_window_seq(&ref_seq, 100, 5, 1);
        let mut t2 = sub_window_seq(&ref_seq, 100, 5, 1);
        let mut t3 = sub_window_seq(&ref_seq, 100, 5, 1);
        t1[102] = alt_b(102, 1);
        t2[102] = alt_b(102, 2);
        t3[102] = ref_seq[102];
        let mut lreads = Vec::new();
        for i in 0..35 {
            lreads.push((0, Box::leak(format!("x{i}").into_boxed_str()) as &str, 0i64, t1.as_slice(), cig.clone()));
            lreads.push((0, Box::leak(format!("y{i}").into_boxed_str()) as &str, 0i64, t2.as_slice(), cig.clone()));
        }
        for i in 0..30 {
            lreads.push((0, Box::leak(format!("z{i}").into_boxed_str()) as &str, 0i64, t3.as_slice(), cig.clone()));
        }
        write_bam(&bam_low, &[("c1", 200)], &lreads);
        let out_low = dir.join("low.fa");
        run(
            &ref_fa,
            &vcf,
            &out_low,
            &ConsensusConfig {
                bam: Some(bam_low),
                long_reads: true,
                min_depth: 5,
                min_af: 0.30,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(read_fasta_records(&out_low)[0].1.as_bytes()[102], ref_seq[102]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pair_window_multicontig_threads_deterministic() {
        let dir = temp_dir("pw_threads");
        let r1 = non_repeat_ref(200);
        let r2 = non_repeat_ref(200).into_iter().rev().collect::<Vec<u8>>();
        let ref_fa = dir.join("ref.fa");
        std::fs::write(
            &ref_fa,
            format!(
                ">c1\n{}\n>c2\n{}\n",
                std::str::from_utf8(&r1).unwrap(),
                std::str::from_utf8(&r2).unwrap()
            ),
        )
        .unwrap();
        let vcf = dir.join("calls.vcf");
        empty_vcf(&vcf, &[("c1", 200), ("c2", 200)], &[]);
        let a1 = sub_window_seq(&r1, 100, 5, 1);
        let a2 = sub_window_seq(&r2, 100, 5, 2);
        let cig = CigarString(vec![Cigar::Match(100), Cigar::Del(1), Cigar::Match(4), Cigar::Ins(1), Cigar::Match(95)]);
        let mut reads = Vec::new();
        for i in 0..10 {
            reads.push((0, Box::leak(format!("c1_{i}").into_boxed_str()) as &str, 0i64, a1.as_slice(), cig.clone()));
        }
        for i in 0..10 {
            reads.push((1, Box::leak(format!("c2_{i}").into_boxed_str()) as &str, 0i64, a2.as_slice(), cig.clone()));
        }
        let bam_p = dir.join("multi.bam");
        write_bam(&bam_p, &[("c1", 200), ("c2", 200)], &reads);

        let fa1 = dir.join("t1.fa");
        let ch1 = dir.join("t1.chain");
        let s1 = run(
            &ref_fa,
            &vcf,
            &fa1,
            &ConsensusConfig {
                bam: Some(bam_p.clone()),
                chain: Some(ch1.clone()),
                long_reads: true,
                min_depth: 5,
                threads: 1,
                ..Default::default()
            },
        )
        .unwrap();
        let fa4 = dir.join("t4.fa");
        let ch4 = dir.join("t4.chain");
        let s4 = run(
            &ref_fa,
            &vcf,
            &fa4,
            &ConsensusConfig {
                bam: Some(bam_p),
                chain: Some(ch4.clone()),
                long_reads: true,
                min_depth: 5,
                threads: 4,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(s1.read_windows.len(), 2);
        assert_eq!(s1.read_windows, s4.read_windows);
        assert_eq!(std::fs::read(&fa1).unwrap(), std::fs::read(&fa4).unwrap());
        assert_eq!(std::fs::read(&ch1).unwrap(), std::fs::read(&ch4).unwrap());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
