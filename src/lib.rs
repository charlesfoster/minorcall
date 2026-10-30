//! `minorcall`: a single-sample, quality-aware SNV and short-indel caller.
//!
//! The public entry point [`call_to_vcf`] reads a coordinate-sorted indexed BAM
//! and reference FASTA, then writes VCFv4.5. Its statistical null follows the
//! LoFreq 2.1.5 SNV construction: every usable observation contributes its own
//! base-call, mapping, and alignment error terms to an allele-count
//! Poisson-binomial tail. This is a source-informed reimplementation, not a
//! claim of LoFreq parity. Optional short indels use BI/BD sequencing-error
//! qualities and ai/ad alignment-error qualities. Missing values can be
//! generated internally; the conservative event-type test differs from LoFreq.
//! See README for methods, validation, and remaining limits.

pub mod alignment_prep;
pub mod annotate;
pub mod alignment_quality;
pub mod artifact;
pub mod bam_io;
pub mod calibration;
mod error_model;
pub mod indel;
pub mod haplotype;
pub mod noise_floor;
pub mod replicates;
pub mod profile;
mod read_identity;
pub mod report;
mod snv_model;
pub(crate) mod vcf_io;
pub mod stats;

pub use error_model::{ContextSummary, FactorSummary};
pub use snv_model::{SnvCalibrationSummary, SnvErrorModel};

use anyhow::{anyhow, bail, Context, Result};
use bam_io::BamIo;
use error_model::ErrorModel;
use read_identity::{molecule_key, read_key, KeyMap, SiteMolecules};
use rust_htslib::bam::pileup::{Indel, Pileup};
use rust_htslib::bam::record::{Aux, Cigar, Record};
use rust_htslib::{bam, bam::Read, bcf, bcf::Read as BcfRead};
use serde::Serialize;
use std::collections::{btree_map, hash_map, BTreeMap, HashMap};
use std::ffi::CString;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{SystemTime, UNIX_EPOCH};

pub(crate) type Reference = HashMap<String, Vec<u8>>;

/// Where the base-alignment uncertainty term comes from.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AlignmentMode {
    /// Compute extended htslib BAQ on each read and separate its added error
    /// from the original base-call error. This differs from LoFreq's `lb` BAQ.
    HtslibBaq,
    /// Use `lb:Z` phred alignment qualities. Missing tags are computed by the
    /// native pair-HMM unless automatic preparation is disabled.
    LofreqLb,
}

/// Serialization format for variant output. VCF can also be streamed to stdout.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OutputFormat {
    Vcf,
    VcfGz,
    Bcf,
}

/// Phase of a run, reported so a front end can say what is happening before
/// the first chunk completes.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Stage {
    CalibratingIndelQualities,
    AligningReads,
    CalibratingBaseQualities,
    Calling,
}

/// Ordered output progress. Preparation stages are reported once as they
/// begin; `Calling` is reported after each chunk is written, with the last
/// written chunk's end as `position` and running PASS counts.
#[derive(Clone, Copy, Debug)]
pub struct ProgressEvent<'a> {
    pub stage: Stage,
    pub completed_chunks: usize,
    pub total_chunks: usize,
    /// Contig of the last written chunk; empty before calling starts.
    pub contig: &'a str,
    /// One-based last reference position written on `contig`.
    pub position: u64,
    pub pass_snvs: u64,
    pub pass_indels: u64,
}

impl<'a> ProgressEvent<'a> {
    fn stage(stage: Stage) -> Self {
        Self {
            stage,
            completed_chunks: 0,
            total_chunks: 0,
            contig: "",
            position: 0,
            pass_snvs: 0,
            pass_indels: 0,
        }
    }
}

/// How indels longer than `max_aligned_event`, which have no ai/ad, are handled.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LongIndelPolicy {
    /// Exclude them as unscored molecules.
    Off,
    /// Score them from CIGAR, BI/BD and MAPQ alone and mark every such allele
    /// `NO_ALIGNMENT_QUALITY`, so it is reported but cannot PASS.
    Label,
    /// As `Label`, but the statistical filters alone decide PASS.
    Pass,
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
    /// Number of independent indexed-BAM workers. Output order is deterministic.
    pub threads: usize,
    /// Maximum number of reference positions assigned to one worker task.
    pub chunk_size: usize,
    /// Enables indel evidence and calls only when BI/BD tags are usable.
    pub call_indels: bool,
    /// Largest called insertion or deletion; longer events are counted and skipped.
    pub max_indel_len: usize,
    /// Maximum left shift searched across worker-chunk boundaries.
    pub max_indel_shift: usize,
    /// Longest indel for which ai/ad are generated or trusted. Longer events
    /// follow `long_indels`.
    pub max_aligned_event: usize,
    pub long_indels: LongIndelPolicy,
    /// Candidate records failing filters remain in audit counters but are
    /// omitted from output when false.
    pub emit_filtered: bool,
    pub output_format: OutputFormat,
    /// Estimate BI/BD tags with the internal empirical calibration before
    /// indel calling. When false, supplied tags are required.
    pub auto_indelqual: bool,
    /// With `auto_indelqual`, replace BI/BD tags already on the reads (for
    /// example LoFreq Dindel qualities) rather than keeping them.
    pub recalibrate_indelqual: bool,
    /// Compute missing lb and ai/ad alignment qualities internally using the
    /// native pair-HMM. Existing valid tags are preserved.
    pub auto_alnqual: bool,
    /// Highest Phred value automatic BI/BD calibration may assign. The
    /// empirical estimate is otherwise unbounded above.
    pub indel_calibration_max_phred: u8,
    /// Learn substitution error rates from the sample and use them in place of
    /// nominal base qualities.
    pub snv_calibration: bool,
    /// With `snv_calibration`, also model sequence context, cycle, strand and
    /// site-to-site variation (see the `error_model` module).
    pub context_model: bool,
    /// Rescue indels the error test rejects when their reads also carry the
    /// alleles of nearby confident SNVs (variants on the same haplotype).
    pub linkage_rescue: bool,
    /// Lowest allele fraction wanted: SNV (and, below, indel) alleles under it get
    /// `LOW_AF`. 0 disables the floor.
    pub min_af: f64,
    pub min_af_indel: f64,
    /// Name of the `--profile` that supplied the floors, for the header and audit.
    pub profile: Option<&'static str>,
    /// Strand test, independent-support, read-position and amplicon evidence.
    pub artifact: artifact::ArtifactConfig,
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
            threads: 1,
            chunk_size: 2_000,
            call_indels: false,
            max_indel_len: 50,
            max_indel_shift: 1_000,
            max_aligned_event: alignment_quality::DEFAULT_MAX_EVENT,
            long_indels: LongIndelPolicy::Label,
            emit_filtered: false,
            output_format: OutputFormat::Vcf,
            auto_indelqual: true,
            recalibrate_indelqual: true,
            auto_alnqual: true,
            indel_calibration_max_phred: calibration::CalibrationConfig::default().max_phred,
            snv_calibration: true,
            context_model: true,
            linkage_rescue: true,
            min_af: 0.0,
            min_af_indel: 0.0,
            profile: None,
            artifact: artifact::ArtifactConfig::default(),
        }
    }
}

/// Most abstained events kept in the summary; the rest are only counted.
const MAX_ABSTAINED_EVENTS: usize = 10_000;
/// Molecules needed before an unscored event is worth reporting.
const MIN_ABSTAINED_MOLECULES: u64 = 2;
/// Aligned bases required on each side of a CIGAR-only long event.
const LONG_EVENT_MIN_FLANK: usize = 20;
/// Alleles at or above this fraction are tested without the site-to-site
/// widening of the indel error tail. The widening protects the low-frequency
/// range, where hotspot errors look like variants; at 10% or more a real
/// indel in a long homopolymer otherwise needs about 17 times the class's mean
/// error rate to pass, which cost a third of the true indels at 10% or more in
/// the HCMV strain mixtures (docs/dev_validation.md).
const INDEL_WIDENING_MAX_AF: f64 = 0.10;

/// An indel that appeared in several molecules whose evidence could not be
/// scored, so it was neither called nor refuted.
#[derive(Clone, Debug, Serialize)]
pub struct AbstainedIndelEvent {
    pub contig: String,
    /// One-based pileup anchor (the base before the event), as in RAWPOS.
    pub anchor: u64,
    pub kind: &'static str,
    pub length: usize,
    pub molecules: u64,
    /// Scored eligible molecules plus these, for judging how much was missed.
    pub eligible_molecules: u64,
    pub reason: &'static str,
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
    pub indel_candidate_alleles: u64,
    pub indel_pass_alleles: u64,
    pub indel_usable_observations: u64,
    pub indel_event_quality_observations: u64,
    pub missing_indel_qualities: u64,
    pub missing_indel_alignment_qualities: u64,
    pub skipped_long_indels: u64,
    pub ambiguous_indel_alleles: u64,
    pub incomplete_indel_alleles: u64,
    /// Indels the error test rejected that were tested for linkage to nearby SNVs, and those it rescued.
    pub linkage_tested_indels: u64,
    pub linkage_rescued_indels: u64,
    /// Observations of events beyond `max_aligned_event` scored without ai/ad.
    pub cigar_only_indel_observations: u64,
    /// Alleles supported by such observations.
    pub cigar_only_indel_alleles: u64,
    /// Of those, alleles whose only filter is NO_ALIGNMENT_QUALITY.
    pub cigar_only_review_alleles: u64,
    /// Events that repeatedly appeared only in unscored molecules.
    pub abstained_indel_events: Vec<AbstainedIndelEvent>,
    pub abstained_indel_events_omitted: u64,
    /// Alleles carrying each artefact filter, and those it alone filtered.
    pub artifact_filtered: BTreeMap<String, u64>,
    pub artifact_sole_filter: BTreeMap<String, u64>,
    /// Alleles whose artefact evidence was computed (statistically significant).
    pub artifact_assessed_alleles: u64,
    pub amplicons_loaded: u64,
    pub amplicon_unpaired_primers: u64,
    pub snv_calibration: Option<snv_model::SnvCalibrationSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub snv_context_model: Option<ContextSummary>,
    pub auto_indel_calibration: Option<calibration::CalibrationSummary>,
    pub auto_alignment_preparation: Option<alignment_prep::AlignmentPrepSummary>,
    /// Alleles that pass all other filters, by allele fraction (audited separately).
    #[serde(skip)]
    pub af_bands: noise_floor::AfBands,
}

impl CallSummary {
    fn absorb(&mut self, other: &Self) {
        self.callable_reference_bases += other.callable_reference_bases;
        self.visited_sites += other.visited_sites;
        self.linkage_tested_indels += other.linkage_tested_indels;
        self.linkage_rescued_indels += other.linkage_rescued_indels;
        self.candidate_alleles += other.candidate_alleles;
        self.pass_alleles += other.pass_alleles;
        self.skipped_quality_observations += other.skipped_quality_observations;
        self.filtered_alignments += other.filtered_alignments;
        self.missing_base_qualities += other.missing_base_qualities;
        self.missing_mapping_qualities += other.missing_mapping_qualities;
        self.low_base_qualities += other.low_base_qualities;
        self.low_mapping_qualities += other.low_mapping_qualities;
        self.missing_alignment_qualities += other.missing_alignment_qualities;
        self.ambiguous_read_bases += other.ambiguous_read_bases;
        self.usable_observations += other.usable_observations;
        self.discordant_overlaps += other.discordant_overlaps;
        self.indel_candidate_alleles += other.indel_candidate_alleles;
        self.indel_pass_alleles += other.indel_pass_alleles;
        self.indel_usable_observations += other.indel_usable_observations;
        self.indel_event_quality_observations += other.indel_event_quality_observations;
        self.missing_indel_qualities += other.missing_indel_qualities;
        self.missing_indel_alignment_qualities += other.missing_indel_alignment_qualities;
        self.skipped_long_indels += other.skipped_long_indels;
        self.ambiguous_indel_alleles += other.ambiguous_indel_alleles;
        self.incomplete_indel_alleles += other.incomplete_indel_alleles;
        self.cigar_only_indel_observations += other.cigar_only_indel_observations;
        self.cigar_only_indel_alleles += other.cigar_only_indel_alleles;
        self.cigar_only_review_alleles += other.cigar_only_review_alleles;
        self.abstained_indel_events_omitted += other.abstained_indel_events_omitted;
        self.artifact_assessed_alleles += other.artifact_assessed_alleles;
        self.af_bands.absorb(&other.af_bands);
        for (name, count) in &other.artifact_filtered {
            *self.artifact_filtered.entry(name.clone()).or_default() += count;
        }
        for (name, count) in &other.artifact_sole_filter {
            *self.artifact_sole_filter.entry(name.clone()).or_default() += count;
        }
        for event in &other.abstained_indel_events {
            if self.abstained_indel_events.len() < MAX_ABSTAINED_EVENTS {
                self.abstained_indel_events.push(event.clone());
            } else {
                self.abstained_indel_events_omitted += 1;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Observation {
    base: u8,
    bq: u8,
    mq: u8,
    alignment_error: f64,
    reverse: bool,
    /// Sequencing cycle (distance from the 5' end of the read as sequenced).
    cycle: u16,
    /// Read 2 of a pair.
    second: bool,
    evidence: artifact::ReadEvidence,
}

impl Observation {
    /// Mapping and alignment error, which are not part of the base-call model.
    fn other_error(&self) -> f64 {
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - mapping) * (1.0 - self.alignment_error)
    }

    /// Probability that this read shows an alternate through the given base-call
    /// error `base` or through mapping or alignment error.
    fn error_probability_with(&self, base: f64) -> f64 {
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - base) * (1.0 - mapping) * (1.0 - self.alignment_error)
    }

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
    static TABLE: std::sync::OnceLock<[f64; 256]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| std::array::from_fn(|q| 10f64.powf(-(q as f64) / 10.0)))[q as usize]
}

/// Marks a base with no usable alignment-quality estimate.
const NO_ALIGNMENT_ERROR: u16 = u16::MAX;

/// What the pileup loop needs to remember about one read: the per-base
/// alignment-error estimate, held as two quality bytes per base (16 times
/// smaller than one `f64` plus a tag), and the molecule the read belongs to.
struct CachedAlignment {
    errors: Box<[u16]>,
    molecule: u32,
}

impl CachedAlignment {
    /// Alignment error at read offset `qpos`, `None` if it is missing.
    fn error_at(&self, qpos: usize, mode: AlignmentMode) -> Option<f64> {
        let code = *self.errors.get(qpos)?;
        if code == NO_ALIGNMENT_ERROR {
            return None;
        }
        Some(match mode {
            AlignmentMode::LofreqLb => phred_error(code as u8),
            AlignmentMode::HtslibBaq => {
                let pb = phred_error((code >> 8) as u8);
                let pj = phred_error(code as u8);
                if pb >= 1.0 {
                    0.0
                } else {
                    ((pj - pb) / (1.0 - pb)).clamp(0.0, 1.0)
                }
            }
        })
    }
}

#[derive(Default)]
struct AlignmentCache {
    by_read: KeyMap<CachedAlignment>,
    by_end: BTreeMap<u64, Vec<u128>>,
    molecules: KeyMap<u32>,
    scratch: Vec<u8>,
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
    /// The cached alignment of `r`, estimated on first sight.
    fn get(
        &mut self,
        r: &Record,
        reference: &CString,
        reference_len: usize,
        mode: AlignmentMode,
    ) -> Result<&CachedAlignment> {
        let key = read_key(&mut self.scratch, r);
        match self.by_read.entry(key) {
            hash_map::Entry::Occupied(entry) => Ok(entry.into_mut()),
            hash_map::Entry::Vacant(slot) => {
                let errors = alignment_errors(r, reference, reference_len, mode)?;
                let end = r.cigar().end_pos().max(r.pos()) as u64;
                let next_id = self.molecules.len() as u32;
                let molecule = *self
                    .molecules
                    .entry(molecule_key(&mut self.scratch, r))
                    .or_insert(next_id);
                match self.by_end.entry(end) {
                    btree_map::Entry::Occupied(mut o) => o.get_mut().push(key),
                    btree_map::Entry::Vacant(v) => {
                        v.insert(vec![key]);
                    }
                }
                Ok(slot.insert(CachedAlignment { errors, molecule }))
            }
        }
    }
}

fn alignment_errors(
    r: &Record,
    reference: &CString,
    reference_len: usize,
    mode: AlignmentMode,
) -> Result<Box<[u16]>> {
    let missing = || Ok(vec![NO_ALIGNMENT_ERROR; r.seq_len()].into_boxed_slice());
    match mode {
        AlignmentMode::LofreqLb => {
            let Aux::String(s) = (match r.aux(b"lb") {
                Ok(x) => x,
                Err(_) => return missing(),
            }) else {
                return missing();
            };
            let bytes = s.as_bytes();
            if bytes.len() != r.seq_len() {
                return missing();
            }
            Ok(bytes
                .iter()
                .map(|&b| {
                    if !(33..=126).contains(&b) {
                        NO_ALIGNMENT_ERROR
                    } else {
                        (b - 33) as u16
                    }
                })
                .collect())
        }
        AlignmentMode::HtslibBaq => {
            // Clipped bases beyond the contig ends cannot be aligned and would
            // zero the quality of the whole read, so leave them out.
            let trimmed = alignment_quality::trim_overhang(r, reference_len);
            let (mut copy, lead, trail) = match trimmed {
                Some(x) => x,
                None => (r.clone(), 0, 0),
            };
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
                return missing();
            }
            let Aux::String(s) = (match copy.aux(b"BQ") {
                Ok(x) => x,
                Err(_) => return missing(),
            }) else {
                return missing();
            };
            let offsets = s.as_bytes();
            let qualities = copy.qual();
            if offsets.len() != copy.seq_len() || qualities.len() != copy.seq_len() {
                return missing();
            }
            let mut codes = Vec::with_capacity(r.seq_len());
            let original = r.qual();
            let unaltered = |i: usize| (original[i] as u16) << 8 | original[i] as u16;
            codes.extend((0..lead).map(unaltered));
            codes.extend(offsets.iter().zip(qualities).map(|(&offset, &raw_q)| {
                if raw_q == 255 || offset < 64 {
                    return NO_ALIGNMENT_ERROR;
                }
                let adjusted = raw_q.saturating_sub(offset - 64);
                (raw_q as u16) << 8 | adjusted as u16
            }));
            let tail = lead + offsets.len();
            codes.extend((0..trail).map(|i| unaltered(tail + i)));
            Ok(codes.into_boxed_slice())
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

pub(crate) fn read_fasta(path: &Path) -> Result<(Vec<String>, Reference)> {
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

/// The floored tail, its method, and the natural log of the unfloored tail
/// (the Chernoff bound's log for `CHERNOFF_UPPER`).
fn candidate_test(probs: &[f64], count: usize) -> (f64, &'static str, f64) {
    if probs.len().saturating_mul(count) <= 20_000_000 {
        let exact = stats::poisson_binomial_tail(probs, count);
        (
            exact.max(1e-30),
            "EXACT",
            stats::ln_poisson_binomial_tail(probs, count, exact),
        )
    } else {
        (
            stats::chernoff_upper(probs, count).max(1e-30),
            "CHERNOFF_UPPER",
            stats::chernoff_ln_upper(probs, count),
        )
    }
}

/// `-log10` of a tail from its natural log, never below that of the reported
/// (floored, possibly widened) `p`, and never negative zero.
fn lperr_from_ln(ln_p: f64, reported_p: f64) -> f64 {
    let v = (-ln_p / std::f64::consts::LN_10).max(-reported_p.log10());
    if v > 0.0 {
        v
    } else {
        0.0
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
    writeln!(out, "##source=minorcall-{}", env!("CARGO_PKG_VERSION"))?;
    writeln!(
        out,
        "##minorcall_alignment_mode={}",
        match cfg.alignment_mode {
            AlignmentMode::HtslibBaq => "htslib_extended_BAQ",
            AlignmentMode::LofreqLb => "lofreq_lb",
        }
    )?;
    writeln!(out, "##minorcall_bonferroni_tests={ntests}")?;
    writeln!(
        out,
        "##minorcall_filter_policy={}",
        if cfg.emit_filtered {
            "all_candidates"
        } else {
            "pass_only"
        }
    )?;
    if cfg.call_indels {
        writeln!(out, "##minorcall_indel_bonferroni_tests={}", ntests / 3 * 2)?;
        writeln!(out, "##minorcall_indel_quality=BI_BD_plus_ai_ad")?;
        writeln!(out, "##minorcall_max_indel_len={}", cfg.max_indel_len)?;
        writeln!(out, "##minorcall_max_indel_shift={}", cfg.max_indel_shift)?;
    }
    writeln!(out, "##minorcall_min_mapq={}", cfg.min_mapq)?;
    writeln!(out, "##minorcall_min_baseq={}", cfg.min_baseq)?;
    writeln!(out, "##minorcall_min_depth={}", cfg.min_depth)?;
    writeln!(out, "##minorcall_min_alt_count={}", cfg.min_alt_count)?;
    // Always recorded, including 0 (no floor), so a reader of the VCF can tell.
    writeln!(out, "##minorcall_min_af={}", cfg.min_af)?;
    if cfg.call_indels && (cfg.min_af > 0.0 || cfg.min_af_indel > 0.0) {
        writeln!(out, "##minorcall_min_af_indel={}", cfg.min_af_indel)?;
    }
    if let Some(profile) = cfg.profile {
        writeln!(out, "##minorcall_profile={profile}")?;
    }
    writeln!(out, "##minorcall_alpha={}", cfg.alpha)?;
    writeln!(out, "##minorcall_strand_alpha={}", cfg.strand_alpha)?;
    writeln!(
        out,
        "##minorcall_strand_test={}",
        cfg.artifact.strand_test.name()
    )?;
    if cfg.artifact.strand_test != artifact::StrandTest::Fisher {
        writeln!(out, "##minorcall_sor_max={}", cfg.artifact.sor_max)?;
    }
    let art = &cfg.artifact;
    if art.independence_filter {
        writeln!(
            out,
            "##minorcall_independence_alpha={}",
            art.independence_alpha
        )?;
    }
    if art.position_filter {
        writeln!(out, "##minorcall_position_alpha={}", art.position_alpha)?;
        writeln!(out, "##minorcall_position_ratio={}", art.position_ratio)?;
    }
    if art.amplicon_filter {
        writeln!(out, "##minorcall_amplicon_alpha={}", art.amplicon_alpha)?;
        writeln!(out, "##minorcall_amplicon_ratio={}", art.amplicon_ratio)?;
        writeln!(
            out,
            "##minorcall_amplicon_min_molecules={}",
            art.amplicon_min_molecules
        )?;
        writeln!(out, "##minorcall_amplicon_max_af={}", art.amplicon_max_af)?;
    }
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
            "SNV allele-count or indel event-type upper-tail probability or conservative bound under the error null; conservatively floored at 1e-30 for BCF Float round trips",
        ),
        (
            "PCORR",
            "A",
            "Float",
            "Bonferroni-corrected PERR capped at one",
        ),
        (
            "LPERR",
            "A",
            "Float",
            "Unfloored -log10 of the PERR null tail for ranking, finite far below 1e-30; the log of the conservative bound for CHERNOFF_UPPER; with the context model's site-level variation it is the exact tail times the negative-binomial to Poisson tail ratio, so it can exceed -log10(PERR) where PERR is floored",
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
        ("MIQ", "A", "Float", "Mean alternate BI or BD indel Phred quality"),
        ("MIAQ", "A", "Float", "Mean alternate ai or ad indel-alignment Phred quality; missing when no alternate molecule has one"),
        ("RAWPOS", "1", "Integer", "One-based pileup anchor before indel left normalization"),
        ("LINK", "1", "String", "Linkage rescue: nearby SNV position, indel reads with its alternate allele / indel reads, other reads with it / other reads, corrected p"),
        ("VARIANT_TYPE", "1", "String", "Indel type INS or DEL"),
        (
            "UNSCORED",
            "A",
            "Integer",
            "Indel molecules excluded from DP/AD for missing or discordant evidence that could support or contradict this allele",
        ),
        (
            "AS_FILTER",
            "A",
            "String",
            "Per-alternate filters joined with ampersands; PASS means all tests passed",
        ),
    ];
    for (id, number, typ, description) in infos.iter().chain(artifact::INFO_HEADER) {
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
            "LOW_AF",
            "Alternate molecule fraction is below the configured minimum allele fraction (--min-af)",
        ),
        (
            "ERROR_TEST",
            "Bonferroni-corrected sequencing-error test exceeds alpha",
        ),
        (
            "STRAND_BIAS",
            "Strand imbalance: two-sided Fisher p-value below strand alpha and, unless the strand test is fisher, SOR above sor_max",
        ),
        (
            "STAT_UNRESOLVED",
            "Conservative statistical bound cannot decide significance",
        ),
        ("INDEL_QUALITY_INCOMPLETE", "Molecules excluded for missing indel quality or discordant mate evidence could change whether this allele passes"),
        ("NO_ALIGNMENT_QUALITY", "Supported only by events beyond the ai/ad limit, scored from CIGAR, BI/BD and MAPQ without alignment quality"),
        ("ALIGNMENT_AMBIGUITY", "Equivalent normalized indel appears at multiple raw alignment anchors"),
    ];
    for (id, description) in filters.iter().chain(artifact::FILTER_HEADER) {
        writeln!(out, "##FILTER=<ID={id},Description=\"{description}\">")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    )?;
    Ok(())
}

pub(crate) struct TemporaryVcf(pub(crate) PathBuf);

struct TemporaryWorkspace(PathBuf);

impl TemporaryWorkspace {
    fn create() -> Result<Self> {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .context("system clock before UNIX epoch")?
            .as_nanos();
        for attempt in 0..100u32 {
            let path = std::env::temp_dir().join(format!(
                "minorcall-work-{}-{now}-{attempt}",
                std::process::id()
            ));
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e).context("creating temporary calibration workspace"),
            }
        }
        bail!("could not allocate a unique temporary workspace");
    }

    fn stage_reference(&self, order: &[String], reference: &Reference) -> Result<PathBuf> {
        let path = self.0.join("reference.fa");
        let mut fasta = BufWriter::new(File::create(&path)?);
        let mut index = BufWriter::new(File::create(self.0.join("reference.fa.fai"))?);
        let mut offset = 0u64;
        for id in order {
            let seq = &reference[id];
            if seq.is_empty() {
                bail!("zero-length contig {id} cannot be indexed for calibration");
            }
            let header = format!(">{id}\n");
            fasta.write_all(header.as_bytes())?;
            offset += header.len() as u64;
            writeln!(
                index,
                "{id}\t{}\t{offset}\t{}\t{}",
                seq.len(),
                seq.len(),
                seq.len() + 1
            )?;
            fasta.write_all(seq)?;
            fasta.write_all(b"\n")?;
            offset += seq.len() as u64 + 1;
        }
        fasta.flush()?;
        index.flush()?;
        Ok(path)
    }
}

impl Drop for TemporaryWorkspace {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn missing_indel_tags(
    bam_path: &Path,
    min_mapq: u8,
    exclude_duplicates: bool,
    io: &BamIo,
) -> Result<bool> {
    let mut reader = io
        .reader(bam_path)
        .with_context(|| format!("opening {} to inspect BI/BD", bam_path.display()))?;
    for record in reader.records() {
        let record = record?;
        if record.is_unmapped()
            || record.is_secondary()
            || record.is_supplementary()
            || record.is_quality_check_failed()
            || (exclude_duplicates && record.is_duplicate())
            || record.mapq() == 255
            || record.mapq() < min_mapq
        {
            continue;
        }
        for tag in [b"BI", b"BD"] {
            match record.aux(tag) {
                Ok(Aux::String(s))
                    if s.len() == record.seq_len()
                        && s.as_bytes().iter().all(|b| (33..=126).contains(b)) => {}
                Err(rust_htslib::errors::Error::BamAuxTagNotFound) => return Ok(true),
                _ => bail!(
                    "malformed {} indel quality on read {}",
                    String::from_utf8_lossy(tag),
                    String::from_utf8_lossy(record.qname())
                ),
            }
        }
    }
    Ok(false)
}

impl TemporaryVcf {
    pub(crate) fn create() -> Result<(Self, File)> {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .context("system clock before UNIX epoch")?
            .as_nanos();
        for attempt in 0..100u32 {
            let path = std::env::temp_dir().join(format!(
                "minorcall-{}-{now}-{attempt}.vcf",
                std::process::id()
            ));
            match OpenOptions::new().write(true).create_new(true).open(&path) {
                Ok(file) => return Ok((Self(path), file)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e).context("creating temporary VCF for BCF output"),
            }
        }
        bail!("could not allocate a unique temporary VCF path");
    }
}

impl Drop for TemporaryVcf {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

pub(crate) fn convert_vcf_to_bcf(plain: &Path, output: &Path) -> Result<()> {
    let mut reader = bcf::Reader::from_path(plain).context("reading temporary VCF")?;
    let header = bcf::Header::from_template(reader.header());
    let mut writer = if output == Path::new("-") {
        bcf::Writer::from_stdout(&header, false, bcf::Format::Bcf)
    } else {
        bcf::Writer::from_path(output, &header, false, bcf::Format::Bcf)
    }
    .context("opening BCF output")?;
    for record in reader.records() {
        let record = record.context("parsing generated VCF record for BCF")?;
        writer.write(&record).context("writing BCF record")?;
    }
    Ok(())
}

/// Call SNVs and optional short indels and write VCFv4.5 or BCF. `targets` and `primers` are BED3 files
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
    call_to_vcf_with_progress(
        reference_path,
        bam_path,
        output_path,
        targets_path,
        primers_path,
        sample,
        cfg,
        None,
    )
}

/// Call variants with an optional ordered-chunk progress callback. A path of
/// `-` writes the configured format to stdout; diagnostics belong on stderr.
#[allow(clippy::too_many_arguments)]
pub fn call_to_vcf_with_progress(
    reference_path: &Path,
    bam_path: &Path,
    output_path: &Path,
    targets_path: Option<&Path>,
    primers_path: Option<&Path>,
    sample: &str,
    cfg: &CallerConfig,
    progress: Option<&(dyn Fn(ProgressEvent) + Send + Sync)>,
) -> Result<CallSummary> {
    if !(cfg.alpha > 0.0 && cfg.alpha <= 1.0 && cfg.strand_alpha > 0.0 && cfg.strand_alpha <= 1.0)
        || cfg.min_depth == 0
        || cfg.min_alt_count == 0
        || cfg.max_depth < 2
        || cfg.max_depth > u32::MAX as usize
        || cfg.threads == 0
        || cfg.threads > 256
        || cfg.chunk_size == 0
        || cfg.max_indel_len == 0
        || cfg.max_indel_len > 1_000
        || cfg.max_indel_shift > 1_000_000
    {
        bail!("invalid alpha, strand-alpha, depth, alternate-count, or max-depth setting");
    }
    if cfg.max_aligned_event == 0 || cfg.max_aligned_event > cfg.max_indel_len {
        bail!(
            "max_aligned_event ({}) must be between 1 and max_indel_len ({})",
            cfg.max_aligned_event,
            cfg.max_indel_len
        );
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
    cfg.artifact.validate()?;
    let amplicons = cfg
        .artifact
        .amplicons
        .as_deref()
        .map(|p| artifact::Amplicons::read(p, &reference))
        .transpose()?
        .unwrap_or_default();
    let mut summary = CallSummary {
        amplicons_loaded: amplicons.len() as u64,
        amplicon_unpaired_primers: amplicons.unpaired_primers as u64,
        ..Default::default()
    };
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
    let mut calibration_workspace = None;
    let mut effective_bam_path = bam_path.to_path_buf();
    // Whole-file passes decompress on the worker threads; working copies are
    // deleted after the run, so they are written with fast compression.
    let scan_io = BamIo {
        threads: cfg.threads,
        fast_compression: false,
    };
    let temp_io = BamIo {
        threads: cfg.threads,
        fast_compression: true,
    };
    let need_indel_quality = cfg.call_indels
        && cfg.auto_indelqual
        && (cfg.recalibrate_indelqual
            || missing_indel_tags(bam_path, cfg.min_mapq, cfg.exclude_duplicates, &scan_io)?);
    // BI/BD tags do not affect which alignment tags are missing, so this can be
    // decided on the input even when BI/BD are about to be added.
    let need_alignment_quality = cfg.auto_alnqual
        && (cfg.call_indels || cfg.alignment_mode == AlignmentMode::LofreqLb)
        && alignment_prep::bam_has_missing_tags_with(
            bam_path,
            cfg.alignment_mode == AlignmentMode::LofreqLb,
            cfg.max_aligned_event,
            &scan_io,
        )?;
    let calibration_config = calibration::CalibrationConfig {
        min_mapq: cfg.min_mapq,
        max_depth: cfg.max_depth as u32,
        max_phred: cfg.indel_calibration_max_phred,
        context: cfg.context_model,
        overwrite: cfg.recalibrate_indelqual,
        ..Default::default()
    };
    let prep_config = alignment_prep::AlignmentPrepConfig {
        redo: false,
        include_lb: cfg.alignment_mode == AlignmentMode::LofreqLb,
        max_event: cfg.max_aligned_event,
    };
    if need_indel_quality {
        if let Some(report) = progress {
            report(ProgressEvent::stage(Stage::CalibratingIndelQualities));
        }
        let workspace = TemporaryWorkspace::create()?;
        let staged_reference = workspace.stage_reference(&order, &reference)?;
        if need_alignment_quality {
            // One rewriting pass adds BI/BD and the alignment-quality tags,
            // so only a single working BAM is written.
            let aligned_bam = workspace.0.join("aligned.bam");
            let header = bam::Reader::from_path(bam_path)
                .with_context(|| format!("opening {}", bam_path.display()))?
                .header()
                .clone();
            let mut annotator = alignment_prep::Annotator::new(&reference, header, &prep_config)?;
            let start_aligning = || {
                if let Some(report) = progress {
                    report(ProgressEvent::stage(Stage::AligningReads));
                }
            };
            let mut calibration = calibration::calibrate_bam_with(
                &staged_reference,
                bam_path,
                &aligned_bam,
                &calibration_config,
                &temp_io,
                Some(calibration::FusedPass {
                    on_rewrite: &start_aligning,
                    annotator: &mut annotator,
                }),
            )?;
            calibration.temporary_output_removed = true;
            summary.auto_indel_calibration = Some(calibration);
            let mut preparation = annotator.finish(&aligned_bam);
            preparation.temporary_output_removed = true;
            summary.auto_alignment_preparation = Some(preparation);
            effective_bam_path = aligned_bam;
        } else {
            let calibrated_bam = workspace.0.join("calibrated.bam");
            let mut calibration = calibration::calibrate_bam_with(
                &staged_reference,
                bam_path,
                &calibrated_bam,
                &calibration_config,
                &temp_io,
                None,
            )?;
            calibration.temporary_output_removed = true;
            summary.auto_indel_calibration = Some(calibration);
            effective_bam_path = calibrated_bam;
        }
        calibration_workspace = Some(workspace);
    } else if need_alignment_quality {
        if let Some(report) = progress {
            report(ProgressEvent::stage(Stage::AligningReads));
        }
        let workspace = TemporaryWorkspace::create()?;
        let aligned_bam = workspace.0.join("aligned.bam");
        let mut preparation = alignment_prep::annotate_bam_with(
            reference_path,
            bam_path,
            &aligned_bam,
            &prep_config,
            &temp_io,
        )?;
        preparation.temporary_output_removed = true;
        summary.auto_alignment_preparation = Some(preparation);
        effective_bam_path = aligned_bam;
        calibration_workspace = Some(workspace);
    }
    let bam_path = effective_bam_path.as_path();
    let bam = bam::IndexedReader::from_path(bam_path)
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
    let stdout = output_path == Path::new("-");
    if !stdout
        && ((cfg.output_format == OutputFormat::Vcf
            && output_path
                .extension()
                .is_some_and(|x| x == "gz" || x == "bcf"))
            || (cfg.output_format == OutputFormat::VcfGz
                && output_path.extension().is_some_and(|x| x == "bcf")))
    {
        bail!("output extension conflicts with requested format");
    }
    let mut temporary_bcf = None;
    let mut out: Box<dyn Write> = match cfg.output_format {
        OutputFormat::Vcf => {
            if stdout {
                Box::new(BufWriter::new(std::io::stdout()))
            } else {
                Box::new(BufWriter::new(File::create(output_path).with_context(
                    || format!("creating {}", output_path.display()),
                )?))
            }
        }
        OutputFormat::VcfGz => {
            let writer = if stdout {
                rust_htslib::bgzf::Writer::from_stdout()
            } else {
                rust_htslib::bgzf::Writer::from_path(output_path)
            }
            .context("opening BGZF VCF output")?;
            Box::new(writer)
        }
        OutputFormat::Bcf => {
            let (temp, file) = TemporaryVcf::create()?;
            temporary_bcf = Some(temp);
            Box::new(BufWriter::new(file))
        }
    };
    write_header(&mut out, &order, &reference, ntests, sample, cfg)?;
    let mut chunks = Vec::new();
    for id in &order {
        let Some(tid) = header.tid(id.as_bytes()) else {
            continue;
        };
        let seq = &reference[id];
        for start in (0..seq.len()).step_by(cfg.chunk_size) {
            chunks.push(Chunk {
                id,
                seq,
                tid,
                start: start as u64,
                end: start.saturating_add(cfg.chunk_size).min(seq.len()) as u64,
            });
        }
    }
    let snv_model = if cfg.snv_calibration {
        if let Some(report) = progress {
            report(ProgressEvent::stage(Stage::CalibratingBaseQualities));
        }
        if cfg.context_model {
            let (model, calibration, context) =
                error_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg)?;
            summary.snv_calibration = Some(calibration);
            summary.snv_context_model = Some(context);
            model
        } else {
            let (model, calibration) =
                snv_model::train(bam_path, &chunks, targets.as_ref(), &primers, cfg)?;
            summary.snv_calibration = Some(calibration);
            ErrorModel::Simple(model)
        }
    } else {
        ErrorModel::Simple(SnvErrorModel::nominal())
    };
    let indel_dispersion = summary
        .auto_indel_calibration
        .as_ref()
        .and_then(|c| c.dispersion)
        .unwrap_or_default();
    let workers = cfg.threads.min(chunks.len());
    let window = workers.saturating_mul(2);
    let processing = std::thread::scope(|scope| -> Result<()> {
        let (job_tx, job_rx) = mpsc::channel::<usize>();
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (result_tx, result_rx) =
            mpsc::sync_channel::<(usize, Result<(Vec<u8>, CallSummary)>)>(window.max(1));
        for _ in 0..workers {
            let rx = Arc::clone(&job_rx);
            let tx = result_tx.clone();
            let chunks = &chunks;
            let targets = targets.as_ref();
            let primers = &primers;
            let amplicons = &amplicons;
            let snv_model = &snv_model;
            scope.spawn(move || {
                let mut reader = match bam::IndexedReader::from_path(bam_path) {
                    Ok(reader) => reader,
                    Err(e) => {
                        let _ = tx.send((0, Err(anyhow!("opening worker BAM: {e}"))));
                        return;
                    }
                };
                loop {
                    let job = rx.lock().expect("job receiver mutex").recv();
                    let Ok(index) = job else {
                        break;
                    };
                    let result = process_chunk(
                        &mut reader,
                        chunks[index],
                        targets,
                        primers,
                        amplicons,
                        cfg,
                        ntests,
                        snv_model,
                        indel_dispersion,
                    );
                    let failed = result.is_err();
                    if tx.send((index, result)).is_err() || failed {
                        break;
                    }
                }
            });
        }
        drop(result_tx);
        let result = (|| -> Result<()> {
            let mut enqueued = 0;
            while enqueued < window.min(chunks.len()) {
                job_tx.send(enqueued).context("dispatching BAM chunk")?;
                enqueued += 1;
            }
            let mut pending: BTreeMap<usize, (Vec<u8>, CallSummary)> = BTreeMap::new();
            let mut next = 0;
            while next < chunks.len() {
                let (index, result) = result_rx
                    .recv()
                    .context("BAM worker stopped unexpectedly")?;
                pending.insert(index, result?);
                while let Some((records, chunk_summary)) = pending.remove(&next) {
                    out.write_all(&records)?;
                    summary.absorb(&chunk_summary);
                    next += 1;
                    if let Some(report) = progress {
                        report(ProgressEvent {
                            stage: Stage::Calling,
                            completed_chunks: next,
                            total_chunks: chunks.len(),
                            contig: chunks[next - 1].id,
                            position: chunks[next - 1].end,
                            pass_snvs: summary.pass_alleles,
                            pass_indels: summary.indel_pass_alleles,
                        });
                    }
                    if enqueued < chunks.len() {
                        job_tx.send(enqueued).context("dispatching BAM chunk")?;
                        enqueued += 1;
                    }
                }
            }
            Ok(())
        })();
        drop(job_tx);
        drop(result_rx);
        result
    });
    if let Err(error) = processing {
        drop(out);
        if !stdout && cfg.output_format != OutputFormat::Bcf {
            let _ = std::fs::remove_file(output_path);
        }
        return Err(error);
    }
    let validation = (|| -> Result<()> {
        out.flush()?;
        if cfg.alignment_mode == AlignmentMode::LofreqLb
            && summary.usable_observations == 0
            && summary.missing_alignment_qualities > 0
        {
            bail!("no usable lb alignment qualities found; native generation failed or was disabled; use --alignment-mode htslib");
        }
        if cfg.call_indels
            && summary.indel_usable_observations == 0
            && summary.missing_indel_qualities > 0
        {
            bail!("no usable BI/BD indel qualities found; run indel calibration or omit --call-indels");
        }
        if cfg.call_indels
            && summary.indel_event_quality_observations == 0
            && summary.missing_indel_alignment_qualities > 0
        {
            bail!("no usable ai/ad indel alignment qualities found; native generation supports CIGAR events up to 16 bp and requires valid read/reference sequence; omit --call-indels or inspect annotation audit");
        }
        Ok(())
    })();
    drop(out);
    if let Err(error) = validation {
        if !stdout && cfg.output_format != OutputFormat::Bcf {
            let _ = std::fs::remove_file(output_path);
        }
        return Err(error);
    }
    if let Some(temp) = temporary_bcf {
        if let Err(error) = convert_vcf_to_bcf(&temp.0, output_path) {
            if !stdout {
                let _ = std::fs::remove_file(output_path);
            }
            return Err(error);
        }
    }
    drop(calibration_workspace);
    Ok(summary)
}

#[derive(Clone, Copy)]
struct Chunk<'a> {
    id: &'a str,
    seq: &'a [u8],
    tid: u32,
    start: u64,
    end: u64,
}

/// Exclusive end of the pileup range a chunk must scan for indel anchors.
///
/// An indel is reported at its left-normalized position, so one anchored at or
/// beyond `end` can still belong to a chunk ending at `end`. Normalizing an
/// event of length `L` that starts at interbase `s` left by at least `s - end`
/// bases needs `ref[i] == ref[i + L]` for every `i` in `[end, s)` for a
/// deletion, and for every `i` in `[end, s - L)` for an insertion (insertions
/// up to `L` bases past `end` can shift on their own sequence). So no event of
/// any length up to `max_indel_len` can reach back into the chunk from beyond
/// the largest `p_L + L`, where `p_L` is the first `i >= end` with
/// `ref[i] != ref[i + L]`. The result never exceeds the `max_indel_shift`
/// window, which bounds every allowed shift.
fn indel_fetch_end(seq: &[u8], end: u64, cfg: &CallerConfig) -> u64 {
    let end = end as usize;
    let limit = end.saturating_add(cfg.max_indel_shift + 1).min(seq.len());
    let mut reach = end;
    for length in 1..=cfg.max_indel_len {
        let mut i = end;
        while i < limit && i + length < seq.len() && seq[i].eq_ignore_ascii_case(&seq[i + length]) {
            i += 1;
        }
        reach = reach.max(i + length);
    }
    reach.min(limit) as u64
}

#[allow(clippy::too_many_arguments)]
fn process_chunk(
    bam: &mut bam::IndexedReader,
    chunk: Chunk<'_>,
    targets: Option<&Intervals>,
    primers: &Intervals,
    amplicons: &artifact::Amplicons,
    cfg: &CallerConfig,
    ntests: u64,
    snv_model: &ErrorModel,
    indel_dispersion: calibration::IndelDispersion,
) -> Result<(Vec<u8>, CallSummary)> {
    let Chunk { id, seq, tid, .. } = chunk;
    let reference_c = CString::new(seq).context("NUL byte in reference")?;
    let fetch_end = if cfg.call_indels {
        indel_fetch_end(seq, chunk.end, cfg)
    } else {
        chunk.end
    };
    bam.fetch((tid, chunk.start as i64, fetch_end as i64))
        .with_context(|| format!("fetching {id}:{}-{}", chunk.start, chunk.end))?;
    let mut pileups = bam.pileup();
    pileups.set_max_depth(cfg.max_depth as u32);
    let mut cache = AlignmentCache::default();
    let mut sites = SiteMolecules::default();
    let mut observations: Vec<Observation> = Vec::new();
    let mut probs: Vec<f64> = Vec::new();
    let mut summary = CallSummary::default();
    let mut out = Vec::new();
    let mut records: Vec<(u64, String, String, String)> = Vec::new();
    let mut indel_candidates = Vec::new();
    for pileup in pileups {
        let pileup = pileup.with_context(|| format!("reading pileup for {id}"))?;
        let pos = pileup.pos() as u64;
        if pos < chunk.start || pos >= fetch_end {
            continue;
        }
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
        if cfg.call_indels && is_acgt(ref_base) {
            indel_candidates.extend(process_indel_site(
                &pileup,
                chunk,
                targets,
                primers,
                amplicons,
                cfg,
                ntests,
                indel_dispersion,
                &mut summary,
            )?);
        }
        if pos >= chunk.end {
            continue;
        }
        if !is_acgt(ref_base)
            || targets.is_some_and(|x| !x.contains(id, pos))
            || primers.contains(id, pos)
        {
            continue;
        }
        summary.visited_sites += 1;
        sites.begin();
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
            let read_seq = rec.seq();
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
            let alignment = cache.get(&rec, &reference_c, seq.len(), cfg.alignment_mode)?;
            let Some(alignment_error) = alignment.error_at(qpos, cfg.alignment_mode) else {
                summary.missing_alignment_qualities += 1;
                summary.skipped_quality_observations += 1;
                continue;
            };
            let molecule = alignment.molecule;
            sites.add(
                molecule,
                Observation {
                    base,
                    bq,
                    mq: rec.mapq(),
                    alignment_error,
                    reverse: rec.is_reverse(),
                    cycle: (if rec.is_reverse() {
                        read_seq.len() - 1 - qpos
                    } else {
                        qpos
                    })
                    .min(u16::MAX as usize) as u16,
                    second: rec.is_last_in_template(),
                    evidence: artifact::ReadEvidence::from_record(&rec, qpos),
                },
                &mut summary.discordant_overlaps,
            );
        }
        sites.collect(&mut observations);
        if observations.is_empty() {
            continue;
        }
        let depth = observations.len();
        summary.usable_observations += depth as u64;
        let site = snv_model.site(seq, tid, pos);
        let ref_count = observations.iter().filter(|o| o.base == ref_base).count();
        let ref_fw = observations
            .iter()
            .filter(|o| o.base == ref_base && !o.reverse)
            .count();
        let ref_rv = ref_count - ref_fw;
        // Each ALT gets its own biallelic record so a low-support noise
        // allele cannot filter a valid allele at the same position.
        // OD keeps total DP explicit when other alleles are present.
        for alt in [b'A', b'C', b'G', b'T']
            .into_iter()
            .filter(|&a| a != ref_base)
        {
            let (mut count, mut forward) = (0usize, 0usize);
            let (mut sum_bq, mut sum_mq, mut sum_aq) = (0f64, 0f64, 0f64);
            for o in observations.iter().filter(|o| o.base == alt) {
                count += 1;
                forward += !o.reverse as usize;
                sum_bq += o.bq as f64;
                sum_mq += o.mq as f64;
                sum_aq += o.alignment_phred();
            }
            if count == 0 {
                continue;
            }
            summary.candidate_alleles += 1;
            let reverse = count - forward;
            let alt_index = snv_model::base_index(alt);
            let site_scaled = snv_model.probabilities(&site, &observations, alt_index, &mut probs);
            let (p, method, ln_p) = candidate_test(&probs, count);
            let total: f64 = probs.iter().sum();
            let (p, ln_p) = snv_model.widen_scored(p, ln_p, count, total, site_scaled);
            let lperr = lperr_from_ln(ln_p, p);
            let corrected = (p * ntests as f64).min(1.0);
            let strand_p = stats::fisher_two_sided(ref_fw, ref_rv, forward, reverse);
            let sor = artifact::strand_odds_ratio(ref_fw, ref_rv, forward, reverse);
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
            if cfg.artifact.strand_flag(strand_p, sor, cfg.strand_alpha) {
                filters.push("STRAND_BIAS");
            }
            let mut artifact_info = format!("SOR={sor:.3}");
            if is_significant(&filters) {
                let alt_evidence: Vec<_> = observations
                    .iter()
                    .filter(|o| o.base == alt)
                    .map(|o| &o.evidence)
                    .collect();
                let pool: Vec<_> = observations
                    .iter()
                    .filter(|o| o.base != alt)
                    .map(|o| &o.evidence)
                    .collect();
                let assessment = artifact::assess(
                    &cfg.artifact,
                    amplicons,
                    id,
                    pos,
                    &[alt],
                    &alt_evidence,
                    &pool,
                );
                filters.extend(assessment.filters(&cfg.artifact));
                artifact_info.push(';');
                artifact_info.push_str(&assessment.info(!amplicons.is_empty()));
                summary.artifact_assessed_alleles += 1;
            }
            summary
                .af_bands
                .observe(false, &mut filters, count, depth, cfg.min_af);
            tally_artifact_filters(&mut summary, &filters);
            if filters.is_empty() {
                summary.pass_alleles += 1;
            }
            filters.sort_unstable();
            let filter = if filters.is_empty() {
                "PASS".to_owned()
            } else {
                filters.join(";")
            };
            let other_depth = depth - ref_count - count;
            let allele_fraction = format!("{:.8}", count as f64 / depth as f64);
            let info = format!(
                    "DP={depth};AD={},{};OD={other_depth};AF={allele_fraction};PERR={:.8e};PCORR={:.8e};LPERR={lperr:.4};PMETHOD={method};SBP={:.8e};SAF={forward};SAR={reverse};MBQ={:.2};MMQ={:.2};MAQ={:.2};{artifact_info};AS_FILTER={}",
                    ref_count, count, p, corrected, strand_p,
                    sum_bq / count as f64, sum_mq / count as f64,
                    sum_aq / count as f64,
                    if filter == "PASS" { "PASS".to_owned() } else { filter.replace(';', "&") }
                );
            if cfg.emit_filtered || filter == "PASS" {
                records.push((
                pos + 1,
                (ref_base as char).to_string(),
                (alt as char).to_string(),
                format!("{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\tDP:AD:OD:AF\t{depth}:{},{}:{other_depth}:{allele_fraction}",
                    pos + 1, ref_base as char, alt as char, ref_count, count),
                ));
            }
        }
    }
    let mut by_allele: BTreeMap<(u64, String, String), IndelCandidate> = BTreeMap::new();
    for candidate in indel_candidates {
        let key = (
            candidate.pos,
            candidate.reference.clone(),
            candidate.alternate.clone(),
        );
        match by_allele.entry(key) {
            std::collections::btree_map::Entry::Vacant(v) => {
                v.insert(candidate);
            }
            std::collections::btree_map::Entry::Occupied(mut o) => {
                let old = o.get_mut();
                if old.raw_pos != candidate.raw_pos {
                    if candidate.count > old.count {
                        let mut replacement = candidate;
                        replacement.filters.push("ALIGNMENT_AMBIGUITY");
                        *old = replacement;
                    } else {
                        old.filters.push("ALIGNMENT_AMBIGUITY");
                    }
                }
            }
        }
    }
    for (_, mut candidate) in by_allele {
        summary.indel_candidate_alleles += 1;
        summary.af_bands.observe(
            true,
            &mut candidate.filters,
            candidate.count,
            candidate.depth,
            cfg.min_af_indel,
        );
        candidate.filters.sort_unstable();
        candidate.filters.dedup();
        if cfg.linkage_rescue && linkage_eligible(&candidate) {
            summary.linkage_tested_indels += 1;
            if let Some(link) = linkage_evidence(
                bam,
                chunk.tid,
                seq,
                &candidate,
                cfg,
                (ntests / 3) * 2,
            )? {
                candidate.filters.clear();
                candidate.link = Some(link);
                summary.linkage_rescued_indels += 1;
            }
        }
        if candidate.filters.contains(&"ALIGNMENT_AMBIGUITY") {
            summary.ambiguous_indel_alleles += 1;
        }
        if candidate.cigar_only {
            summary.cigar_only_indel_alleles += 1;
            if !candidate.filters.is_empty()
                && candidate
                    .filters
                    .iter()
                    .all(|f| *f == "NO_ALIGNMENT_QUALITY")
            {
                summary.cigar_only_review_alleles += 1;
            }
        }
        tally_artifact_filters(&mut summary, &candidate.filters);
        if candidate.filters.contains(&"INDEL_QUALITY_INCOMPLETE") {
            summary.incomplete_indel_alleles += 1;
        }
        if candidate.filters.is_empty() {
            summary.indel_pass_alleles += 1;
        }
        if cfg.emit_filtered || candidate.filters.is_empty() {
            records.push(candidate.render(id));
        }
    }
    records.sort_by(|a, b| (&a.0, &a.1, &a.2).cmp(&(&b.0, &b.1, &b.2)));
    for (_, _, _, line) in records {
        writeln!(out, "{line}")?;
    }
    Ok((out, summary))
}

/// Reads within this many bases of an indel are searched for linked SNVs.
const LINKAGE_WINDOW: i64 = 250;
/// Reads with the indel, and reads without it, each needed at one SNV.
const LINKAGE_MIN_READS: usize = 5;
/// Alternate reads needed before an indel is tried for linkage.
const LINKAGE_MIN_COUNT: usize = 10;
/// Allele fraction of the indel, and of its partner, below which linkage proves
/// little: errors cluster on damaged reads, so two noise alleles of a fraction
/// of a percent can share reads at any depth.
const LINKAGE_MIN_AF: f64 = 0.01;

/// An indel only the error test (or the incomplete-quality flag) stopped, below
/// the allele fraction at which the widening no longer applies.
fn linkage_eligible(c: &IndelCandidate) -> bool {
    !c.filters.is_empty()
        && c.filters
            .iter()
            .all(|f| matches!(*f, "ERROR_TEST" | "INDEL_QUALITY_INCOMPLETE"))
        && c.count >= LINKAGE_MIN_COUNT
        && c.count as f64 >= LINKAGE_MIN_AF * c.depth as f64
        && (c.count as f64) < INDEL_WIDENING_MAX_AF * c.depth as f64
}

/// Haplotype linkage: a real indel travels with the alleles of nearby variants
/// on the same haplotype, an error does not. Positions within the window where
/// a non-reference base has a similar allele fraction and enough reads are the
/// partners; for each, molecules with and without the indel are compared for
/// carrying that base (one-sided Fisher exact test). The best partner counts,
/// corrected for the partners examined and for the number of indel tests in the
/// genome. Partners come from the reads themselves, so the result does not
/// depend on how the genome is cut into chunks. Returns the LINK annotation
/// when the indel is rescued; absent or weak linkage never removes a call.
fn linkage_evidence(
    bam: &mut bam::IndexedReader,
    tid: u32,
    seq: &[u8],
    c: &IndelCandidate,
    cfg: &CallerConfig,
    indel_tests: u64,
) -> Result<Option<String>> {
    let anchor = c.raw_pos as i64 - 1;
    let size = c.reference.len().abs_diff(c.alternate.len()) as i64;
    let insertion = c.kind == "INS";
    let af = c.count as f64 / c.depth as f64;
    let lo = (anchor - LINKAGE_WINDOW).max(0);
    let hi = (anchor + LINKAGE_WINDOW + size + 2).min(seq.len() as i64);
    let width = (hi - lo) as usize;
    bam.fetch((tid, lo, hi))?;
    // Base codes per molecule and window position: 0 none, 1-4 ACGT, 5 mates disagree.
    struct Molecule {
        carrier: Option<bool>,
        conflict: bool,
        bases: Vec<u8>,
    }
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => 1u8,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 0,
    };
    let mut molecules: HashMap<Vec<u8>, Molecule> = HashMap::new();
    for rec in bam.records() {
        let rec = rec?;
        if rec.is_unmapped()
            || rec.is_secondary()
            || rec.is_supplementary()
            || rec.is_quality_check_failed()
            || (cfg.exclude_duplicates && rec.is_duplicate())
            || rec.mapq() == 255
            || rec.mapq() < cfg.min_mapq
        {
            continue;
        }
        let read_seq = rec.seq();
        let qualities = rec.qual();
        let (mut ref_pos, mut query_pos) = (rec.pos(), 0usize);
        let (mut covers, mut has_event) = (false, false);
        let mut bases = vec![0u8; width];
        for op in rec.cigar().iter() {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    let n = n as i64;
                    if ref_pos <= anchor && anchor < ref_pos + n {
                        covers = true;
                    }
                    for p in ref_pos.max(lo)..(ref_pos + n).min(hi) {
                        let q = query_pos + (p - ref_pos) as usize;
                        if q < read_seq.len() && q < qualities.len() && qualities[q] >= cfg.min_baseq {
                            bases[(p - lo) as usize] = code(read_seq[q]);
                        }
                    }
                    ref_pos += n;
                    query_pos += n as usize;
                }
                Cigar::Del(n) => {
                    if !insertion && n as i64 == size && (ref_pos - 1 - anchor).abs() <= 5 {
                        has_event = true;
                    }
                    ref_pos += n as i64;
                }
                Cigar::RefSkip(n) => ref_pos += n as i64,
                Cigar::Ins(n) => {
                    if insertion && n as i64 == size && (ref_pos - 1 - anchor).abs() <= 5 {
                        has_event = true;
                    }
                    query_pos += n as usize;
                }
                Cigar::SoftClip(n) => query_pos += n as usize,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        if !covers && !has_event {
            continue;
        }
        let m = molecules
            .entry(rec.qname().to_vec())
            .or_insert_with(|| Molecule {
                carrier: None,
                conflict: false,
                bases: vec![0u8; width],
            });
        match m.carrier {
            None => m.carrier = Some(has_event),
            Some(previous) => m.conflict |= previous != has_event,
        }
        for (slot, &b) in m.bases.iter_mut().zip(&bases) {
            if b == 0 {
                continue;
            }
            *slot = match *slot {
                0 => b,
                x if x == b => x,
                _ => 5,
            };
        }
    }
    molecules.retain(|_, m| !m.conflict && m.carrier.is_some());
    // One pass over the molecules tallies every window position, so finding the
    // partners costs the same however many positions the window has.
    let mut tallies = vec![[0usize; 4]; width];
    for m in molecules.values() {
        for (tally, &b) in tallies.iter_mut().zip(&m.bases) {
            if (1..=4).contains(&b) {
                tally[usize::from(b - 1)] += 1;
            }
        }
    }
    let mut examined = 0u64;
    let mut best: Option<(f64, i64, [usize; 4])> = None;
    for (offset, tally) in tallies.iter().enumerate() {
        let p = lo + offset as i64;
        let d = p - anchor;
        if d >= -2 && d <= size + 2 {
            continue;
        }
        let ref_code = code(seq[p as usize]);
        let covered: usize = tally.iter().sum();
        if ref_code == 0 || covered == 0 {
            continue;
        }
        for alt in 1..=4u8 {
            let with_alt = tally[usize::from(alt - 1)];
            if alt == ref_code || with_alt < LINKAGE_MIN_COUNT {
                continue;
            }
            let f = with_alt as f64 / covered as f64;
            if f < (0.5 * af).max(LINKAGE_MIN_AF) || f > (2.0 * af).min(0.9) {
                continue;
            }
            let mut t = [0usize; 4];
            for m in molecules.values() {
                let base = m.bases[offset];
                if base == 0 || base == 5 {
                    continue;
                }
                let has = m.carrier == Some(true);
                t[usize::from(!has) * 2 + usize::from(base != alt)] += 1;
            }
            if t[0] + t[1] < LINKAGE_MIN_READS || t[2] + t[3] < LINKAGE_MIN_READS {
                continue;
            }
            examined += 1;
            let with = t[0] as f64 / (t[0] + t[1]) as f64;
            let without = t[2] as f64 / (t[2] + t[3]) as f64;
            if with <= without {
                continue;
            }
            let p_value = stats::fisher_upper(t[0], t[1], t[2], t[3]);
            if best.map_or(true, |b| p_value < b.0) {
                best = Some((p_value, p, t));
            }
        }
    }
    let Some((p, snv, t)) = best else {
        return Ok(None);
    };
    let corrected = p * examined as f64 * indel_tests as f64;
    if corrected > cfg.alpha {
        return Ok(None);
    }
    Ok(Some(format!(
        "{}:{}/{}:{}/{}:{corrected:.2e}",
        snv + 1,
        t[0],
        t[0] + t[1],
        t[2],
        t[2] + t[3]
    )))
}

/// True when a candidate's statistical tests all passed, so it is worth the
/// extra artefact assessment.
fn is_significant(filters: &[&str]) -> bool {
    !filters.iter().any(|f| {
        matches!(
            *f,
            "LOW_DEPTH" | "LOW_ALT" | "ERROR_TEST" | "STAT_UNRESOLVED"
        )
    })
}

/// Count artefact-filter hits, and those where it is the allele's only filter.
fn tally_artifact_filters(summary: &mut CallSummary, filters: &[&'static str]) {
    for &f in filters {
        if matches!(
            f,
            "STRAND_BIAS" | "LOW_INDEPENDENT_SUPPORT" | "READ_POSITION_BIAS" | "AMPLICON_BIAS"
        ) {
            *summary.artifact_filtered.entry(f.to_owned()).or_default() += 1;
            if filters.len() == 1 {
                *summary
                    .artifact_sole_filter
                    .entry(f.to_owned())
                    .or_default() += 1;
            }
        }
    }
}

#[derive(Clone)]
struct IndelMolecule {
    event: Option<indel::Event>,
    insertion_error: f64,
    deletion_error: f64,
    event_observation: Option<indel::Observation>,
    reverse: bool,
    /// Number of consecutively aligned reference bases after this anchor.
    right_ref_span: usize,
    evidence: artifact::ReadEvidence,
}

fn right_reference_span(record: &Record, anchor: u64) -> usize {
    let mut ref_pos = record.pos().max(0) as u64;
    let mut found = false;
    let mut span = 0usize;
    for op in record.cigar().iter() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                let end = ref_pos + n as u64;
                if !found && anchor >= ref_pos && anchor < end {
                    found = true;
                    span += (end - anchor - 1) as usize;
                } else if found {
                    span += n as usize;
                }
                ref_pos = end;
            }
            Cigar::Ins(_) | Cigar::Pad(_) => (),
            Cigar::Del(n) | Cigar::RefSkip(n) => {
                if found {
                    break;
                }
                ref_pos += n as u64;
            }
            Cigar::SoftClip(_) | Cigar::HardClip(_) => {
                if found {
                    break;
                }
            }
        }
    }
    span
}

/// What an alignment shows at an indel anchor when its evidence cannot be scored.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Shown {
    Reference,
    Event(indel::Event),
    /// Longer than --max-indel-len, so never equal to a candidate allele.
    Other {
        deletion: bool,
        len: usize,
    },
    /// Not expressible as an ACGT allele; could be any allele.
    Unknown,
}

impl Shown {
    fn of(event: &Option<indel::Event>) -> Self {
        event.clone().map_or(Shown::Reference, Shown::Event)
    }

    /// Classify an alignment from its CIGAR event alone, ignoring quality tags.
    fn from_alignment(
        record: &Record,
        reference: &[u8],
        pos: usize,
        qpos: usize,
        signed: i32,
        max_indel_len: usize,
    ) -> Self {
        if signed == 0 {
            Shown::Reference
        } else if signed.unsigned_abs() as usize > max_indel_len {
            Shown::Other {
                deletion: signed < 0,
                len: signed.unsigned_abs() as usize,
            }
        } else {
            indel::event_at(record, reference, pos, qpos, signed)
                .map_or(Shown::Unknown, Shown::Event)
        }
    }
}

/// Why an alignment's indel evidence could not be scored.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Reason {
    /// Mates disagree about the allele.
    #[default]
    Discordant,
    NoIndelQuality,
    NoAlignmentQuality,
    TooLong,
}

impl Reason {
    fn label(self) -> &'static str {
        match self {
            Reason::Discordant => "discordant_mates",
            Reason::NoIndelQuality => "missing_bi_bd",
            Reason::NoAlignmentQuality => "missing_ai_ad",
            Reason::TooLong => "exceeds_max_indel_len",
        }
    }
}

/// A molecule left out of DP/AD/AF because its indel evidence is missing,
/// unscorable, or discordant between mates. Retained so each candidate can ask
/// whether this molecule could have supported or contradicted it.
#[derive(Default)]
struct Unscored {
    shown: Vec<Shown>,
    /// Longest right-flank alignment among the molecule's alignments.
    right_ref_span: usize,
    reverse: bool,
    /// Why the first alignment was unscored.
    reason: Reason,
}

impl Unscored {
    fn add(&mut self, shown: Shown, right_ref_span: usize, reverse: bool, reason: Reason) {
        if self.shown.is_empty() {
            self.reason = reason;
        }
        if !self.shown.contains(&shown) {
            self.shown.push(shown);
        }
        self.right_ref_span = self.right_ref_span.max(right_ref_span);
        self.reverse |= reverse;
    }

    fn may_support(&self, event: &indel::Event) -> bool {
        self.shown.iter().any(|s| match s {
            Shown::Event(e) => e == event,
            Shown::Unknown => true,
            _ => false,
        })
    }

    /// Counts toward the candidate's eligible depth as a non-supporting molecule.
    fn may_contradict(&self, event: &indel::Event, required_span: usize) -> bool {
        self.right_ref_span >= required_span
            && self.shown.iter().any(|s| match s {
                Shown::Event(e) => e != event,
                _ => true,
            })
    }
}

/// Contiguous aligned reference bases on each side of the I/D event that
/// follows reference column `anchor`, the base before the event.
fn event_flanks(record: &Record, anchor: u64) -> Option<(usize, usize)> {
    let cigar: Vec<Cigar> = record.cigar().iter().copied().collect();
    let mut ref_pos = record.pos().max(0) as u64;
    for (i, op) in cigar.iter().enumerate() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                let end = ref_pos + n as u64;
                if anchor >= ref_pos && anchor < end {
                    let mut next = i + 1;
                    while matches!(cigar.get(next), Some(Cigar::Ins(_) | Cigar::Del(_))) {
                        next += 1;
                    }
                    if anchor + 1 != end || next == i + 1 {
                        return None;
                    }
                    let right = match cigar.get(next) {
                        Some(Cigar::Match(m) | Cigar::Equal(m) | Cigar::Diff(m)) => *m as usize,
                        _ => 0,
                    };
                    return Some(((anchor - ref_pos + 1) as usize, right));
                }
                ref_pos = end;
            }
            Cigar::Del(n) | Cigar::RefSkip(n) => ref_pos += n as u64,
            _ => (),
        }
    }
    None
}

struct IndelCandidate {
    pos: u64,
    reference: String,
    alternate: String,
    raw_pos: u64,
    kind: &'static str,
    depth: usize,
    ref_depth: usize,
    count: usize,
    other_depth: usize,
    forward: usize,
    reverse: usize,
    p: f64,
    corrected: f64,
    lperr: f64,
    method: &'static str,
    strand_p: f64,
    mean_indel_q: f64,
    /// None when no supporting molecule has an alignment quality.
    mean_alignment_q: Option<f64>,
    cigar_only: bool,
    mean_mapping_q: f64,
    /// Unscored molecules that could have supported or contradicted this allele.
    unscored: usize,
    filters: Vec<&'static str>,
    artifact_info: String,
    /// Set when the linkage rescue passed this allele.
    link: Option<String>,
}

impl IndelCandidate {
    fn render(&self, id: &str) -> (u64, String, String, String) {
        let filter = if self.filters.is_empty() {
            "PASS".to_owned()
        } else {
            self.filters.join(";")
        };
        let af = format!("{:.8}", self.count as f64 / self.depth as f64);
        let miaq = self
            .mean_alignment_q
            .map_or_else(|| ".".to_owned(), |q| format!("{q:.2}"));
        let info = format!(
            "DP={};AD={},{};OD={};AF={af};PERR={:.8e};PCORR={:.8e};LPERR={:.4};PMETHOD={};SBP={:.8e};SAF={};SAR={};MMQ={:.2};MIQ={:.2};MIAQ={};RAWPOS={};VARIANT_TYPE={};UNSCORED={};{};AS_FILTER={}",
            self.depth, self.ref_depth, self.count, self.other_depth,
            self.p, self.corrected, self.lperr, self.method, self.strand_p,
            self.forward, self.reverse, self.mean_mapping_q,
            self.mean_indel_q, miaq, self.raw_pos, self.kind, self.unscored,
            self.artifact_info,
            if filter == "PASS" { "PASS".to_owned() } else { filter.replace(';', "&") }
        );
        let info = match &self.link {
            Some(link) => format!("{info};LINK={link}"),
            None => info,
        };
        let line = format!(
            "{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\tDP:AD:OD:AF\t{}:{},{}:{}:{af}",
            self.pos,
            self.reference,
            self.alternate,
            self.depth,
            self.ref_depth,
            self.count,
            self.other_depth,
        );
        (
            self.pos,
            self.reference.clone(),
            self.alternate.clone(),
            line,
        )
    }
}

/// Report events that several molecules showed but that could not be scored,
/// so a missed allele is visible in the audit rather than silently absent.
fn record_abstained_events(
    unscored: &KeyMap<Unscored>,
    molecules: &KeyMap<IndelMolecule>,
    contig: &str,
    pos: u64,
    summary: &mut CallSummary,
) {
    let mut tally: Vec<(Shown, Reason, u64)> = Vec::new();
    for molecule in unscored.values() {
        let [only @ (Shown::Event(_) | Shown::Other { .. })] = molecule.shown.as_slice() else {
            continue;
        };
        match tally.iter_mut().find(|(shown, _, _)| shown == only) {
            Some(entry) => entry.2 += 1,
            None => tally.push((only.clone(), molecule.reason, 1)),
        }
    }
    for (shown, reason, count) in tally {
        if count < MIN_ABSTAINED_MOLECULES {
            continue;
        }
        let (kind, length) = match &shown {
            Shown::Event(e) if e.deleted.is_empty() => ("INS", e.inserted.len()),
            Shown::Event(e) => ("DEL", e.deleted.len()),
            Shown::Other {
                deletion: true,
                len,
            } => ("DEL", *len),
            Shown::Other { len, .. } => ("INS", *len),
            _ => continue,
        };
        let required = if kind == "DEL" { length } else { 1 };
        let eligible = molecules
            .values()
            .filter(|m| m.event.is_some() || m.right_ref_span >= required)
            .count() as u64;
        if summary.abstained_indel_events.len() >= MAX_ABSTAINED_EVENTS {
            summary.abstained_indel_events_omitted += 1;
            continue;
        }
        summary.abstained_indel_events.push(AbstainedIndelEvent {
            contig: contig.to_owned(),
            anchor: pos + 1,
            kind,
            length,
            molecules: count,
            eligible_molecules: eligible + count,
            reason: reason.label(),
        });
    }
}

#[allow(clippy::too_many_arguments)]
fn process_indel_site(
    pileup: &Pileup,
    chunk: Chunk<'_>,
    targets: Option<&Intervals>,
    primers: &Intervals,
    amplicons: &artifact::Amplicons,
    cfg: &CallerConfig,
    snv_tests: u64,
    dispersion: calibration::IndelDispersion,
    summary: &mut CallSummary,
) -> Result<Vec<IndelCandidate>> {
    let pos = pileup.pos() as u64;
    // Nearly every anchor has no indel. Nothing can be called, abstained or
    // audited there, so skip the per-read work entirely.
    if !pileup.alignments().any(|a| a.indel() != Indel::None) {
        return Ok(Vec::new());
    }
    let mut molecules: KeyMap<IndelMolecule> = KeyMap::default();
    let mut unscored: KeyMap<Unscored> = KeyMap::default();
    let mut scratch = Vec::new();
    // Alignments with unscorable evidence, reconciled with scored mates below.
    let mut deferred: Vec<(u128, Shown, usize, bool, Reason)> = Vec::new();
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
            || rec.mapq() == 255
            || rec.mapq() < cfg.min_mapq
        {
            continue;
        }
        let sequence = rec.seq();
        if qpos >= sequence.len() || !is_acgt(sequence[qpos].to_ascii_uppercase()) {
            continue;
        }
        let signed = match aln.indel() {
            Indel::None => 0,
            Indel::Ins(n) => n as i32,
            Indel::Del(n) => -(n as i32),
        };
        let molecule = molecule_key(&mut scratch, &rec);
        let defer = |deferred: &mut Vec<_>, reason: Reason| {
            deferred.push((
                molecule,
                Shown::from_alignment(
                    &rec,
                    chunk.seq,
                    pos as usize,
                    qpos,
                    signed,
                    cfg.max_indel_len,
                ),
                right_reference_span(&rec, pos),
                rec.is_reverse(),
                reason,
            ));
        };
        let (Some((_, insertion_error)), Some((_, deletion_error))) = (
            indel::baseline_error(&rec, qpos, indel::Kind::Insertion),
            indel::baseline_error(&rec, qpos, indel::Kind::Deletion),
        ) else {
            if pos < chunk.end {
                summary.missing_indel_qualities += 1;
            }
            defer(&mut deferred, Reason::NoIndelQuality);
            continue;
        };
        if signed.unsigned_abs() as usize > cfg.max_indel_len {
            if pos < chunk.end {
                summary.skipped_long_indels += 1;
            }
            defer(&mut deferred, Reason::TooLong);
            continue;
        }
        let event_observation = if signed == 0 {
            None
        } else {
            let scored = indel::observe_alignment(
                &rec,
                chunk.seq,
                pos as usize,
                qpos,
                signed,
                cfg.max_aligned_event,
            );
            // Beyond the ai/ad limit, long and well-flanked events may still be
            // scored from CIGAR, BI/BD and MAPQ; they are labelled downstream.
            let cigar_only = scored.is_none()
                && cfg.long_indels != LongIndelPolicy::Off
                && signed.unsigned_abs() as usize > cfg.max_aligned_event
                && event_flanks(&rec, pos).is_some_and(|(left, right)| {
                    left >= LONG_EVENT_MIN_FLANK && right >= LONG_EVENT_MIN_FLANK
                });
            match scored.or_else(|| {
                cigar_only
                    .then(|| {
                        indel::observe_without_alignment_quality(
                            &rec,
                            chunk.seq,
                            pos as usize,
                            qpos,
                            signed,
                        )
                    })
                    .flatten()
            }) {
                Some(o) => Some(o),
                None => {
                    if pos < chunk.end {
                        summary.missing_indel_alignment_qualities += 1;
                    }
                    defer(&mut deferred, Reason::NoAlignmentQuality);
                    continue;
                }
            }
        };
        if pos < chunk.end {
            match &event_observation {
                Some(o) if o.alignment_scored => summary.indel_event_quality_observations += 1,
                Some(_) => summary.cigar_only_indel_observations += 1,
                None => (),
            }
        }
        let event = event_observation.as_ref().and_then(|o| o.event.clone());
        let right_ref_span = right_reference_span(&rec, pos);
        if let Some(conflicted) = unscored.get_mut(&molecule) {
            conflicted.add(
                Shown::of(&event),
                right_ref_span,
                rec.is_reverse(),
                Reason::Discordant,
            );
            continue;
        }
        let candidate = IndelMolecule {
            event,
            insertion_error: if signed > 0 {
                event_observation.as_ref().unwrap().error_probability
            } else {
                insertion_error
            },
            deletion_error: if signed < 0 {
                event_observation.as_ref().unwrap().error_probability
            } else {
                deletion_error
            },
            event_observation,
            reverse: rec.is_reverse(),
            right_ref_span,
            evidence: artifact::ReadEvidence::from_record(&rec, qpos),
        };
        if let Some(old) = molecules.get_mut(&molecule) {
            if old.event != candidate.event {
                let mut discordant = Unscored::default();
                discordant.add(
                    Shown::of(&old.event),
                    old.right_ref_span,
                    old.reverse,
                    Reason::Discordant,
                );
                discordant.add(
                    Shown::of(&candidate.event),
                    candidate.right_ref_span,
                    candidate.reverse,
                    Reason::Discordant,
                );
                molecules.remove(&molecule);
                unscored.insert(molecule, discordant);
            } else {
                // The representative mate, and so the molecule's strand, is
                // chosen by error alone for reference and event molecules
                // alike. Choosing reference mates by right-flank span instead
                // favours the forward mate and skews the strand test. A
                // reference molecule is eligible if either mate sees the flank.
                let span = if old.event.is_none() {
                    old.right_ref_span.max(candidate.right_ref_span)
                } else {
                    old.right_ref_span
                };
                if candidate.insertion_error + candidate.deletion_error
                    < old.insertion_error + old.deletion_error
                {
                    *old = candidate;
                }
                old.right_ref_span = span;
            }
        } else {
            molecules.insert(molecule, candidate);
        }
    }
    for (key, shown, right_ref_span, reverse, reason) in deferred {
        if let Some(entry) = unscored.get_mut(&key) {
            entry.add(shown, right_ref_span, reverse, reason);
        } else if let Some(scored) = molecules.get(&key) {
            // An unscorable mate that agrees with a scored mate adds no doubt.
            if Shown::of(&scored.event) == shown {
                continue;
            }
            let scored = molecules.remove(&key).unwrap();
            let mut discordant = Unscored::default();
            discordant.add(
                Shown::of(&scored.event),
                scored.right_ref_span,
                scored.reverse,
                Reason::Discordant,
            );
            discordant.add(shown, right_ref_span, reverse, Reason::Discordant);
            unscored.insert(key, discordant);
        } else {
            unscored
                .entry(key)
                .or_default()
                .add(shown, right_ref_span, reverse, reason);
        }
    }
    if pos < chunk.end {
        record_abstained_events(&unscored, &molecules, chunk.id, pos, summary);
    }
    if molecules.is_empty() {
        return Ok(Vec::new());
    }
    if pos < chunk.end {
        summary.indel_usable_observations += molecules.len() as u64;
    }
    let observations: Vec<_> = molecules.into_values().collect();
    let mut events: BTreeMap<indel::Event, Vec<&IndelMolecule>> = BTreeMap::new();
    for observation in &observations {
        if let Some(event) = &observation.event {
            events.entry(event.clone()).or_default().push(observation);
        }
    }
    let mut output = Vec::new();
    for (event, support) in events {
        let Some(vcf) = indel::normalize(&event, chunk.seq) else {
            continue;
        };
        let shift = event.start.saturating_sub(vcf.normalized_start);
        if shift > cfg.max_indel_shift {
            bail!("indel at {}:{} left-shifts {} bases, beyond --max-indel-shift {}; increase the limit", chunk.id, pos + 1, shift, cfg.max_indel_shift);
        }
        let output_pos0 = vcf.pos as u64 - 1;
        if output_pos0 < chunk.start || output_pos0 >= chunk.end {
            continue;
        }
        let ref_end = output_pos0 as usize + vcf.reference.len();
        if ref_end > chunk.seq.len()
            || !(output_pos0 as usize..ref_end).all(|p| {
                is_acgt(chunk.seq[p])
                    && targets.is_none_or(|t| t.contains(chunk.id, p as u64))
                    && !primers.contains(chunk.id, p as u64)
            })
        {
            continue;
        }
        // A reference molecule must align through the event's right flank.
        // Reads ending at the anchor (or inside a deletion) cannot refute it.
        let required_span = event.deleted.len().max(1);
        let eligible: Vec<_> = observations
            .iter()
            .filter(|o| o.event.as_ref() == Some(&event) || o.right_ref_span >= required_span)
            .collect();
        let depth = eligible.len();
        let ref_depth = eligible.iter().filter(|o| o.event.is_none()).count();
        let count = support.len();
        let forward = support.iter().filter(|o| !o.reverse).count();
        let reverse = count - forward;
        let (other_fw, other_rv) = eligible
            .iter()
            .filter(|o| o.event.as_ref() != Some(&event))
            .fold((0, 0), |(fw, rv), o| {
                if o.reverse {
                    (fw, rv + 1)
                } else {
                    (fw + 1, rv)
                }
            });
        let strand_p = stats::fisher_two_sided(other_fw, other_rv, forward, reverse);
        let sor = artifact::strand_odds_ratio(other_fw, other_rv, forward, reverse);
        let insertion = event.deleted.is_empty();
        let probs: Vec<f64> = eligible
            .iter()
            .map(|o| {
                if insertion {
                    o.insertion_error
                } else {
                    o.deletion_error
                }
            })
            .collect();
        // The event-type null bounds selection of any insertion/deletion allele
        // at this anchor: an allele count cannot exceed the count of any event.
        let cigar_only = support
            .iter()
            .any(|o| !o.event_observation.as_ref().unwrap().alignment_scored);
        let label = cigar_only && cfg.long_indels == LongIndelPolicy::Label;
        let phi = calibration::context_bin(chunk.seq, 0, pos as usize)
            .map_or(0.0, |bin| dispersion.phi(insertion, bin));
        let judge = |depth: usize, count: usize, probs: &[f64]| {
            let phi = if count as f64 >= INDEL_WIDENING_MAX_AF * depth as f64 {
                0.0
            } else {
                phi
            };
            let (p, method, ln_p) = candidate_test(probs, count);
            // Site-to-site variation of the error rate widens the tail, and
            // the reported score with it.
            let total = probs.iter().sum::<f64>();
            let (p, ln_p) = error_model::widen_scored_tail(p, ln_p, count, total, total, phi);
            let lperr = lperr_from_ln(ln_p, p);
            let corrected = (p * ((snv_tests / 3) * 2) as f64).min(1.0);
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
            if cfg.artifact.strand_flag(strand_p, sor, cfg.strand_alpha) {
                filters.push("STRAND_BIAS");
            }
            if label {
                filters.push("NO_ALIGNMENT_QUALITY");
            }
            (p, method, corrected, lperr, filters)
        };
        let (p, method, corrected, lperr, mut filters) = judge(depth, count, &probs);
        // DP/AD/AF describe scored molecules only. Unscored molecules matter to
        // this allele only if completing their evidence in the least or most
        // favourable way would change whether it passes: contradicting
        // molecules are assumed to be certain errors (probability 1), and
        // supporting molecules error-free.
        let (mut may_support, mut may_contradict, mut relevant) = (0, 0, 0);
        for molecule in unscored.values() {
            let supports = molecule.may_support(&event);
            let contradicts = molecule.may_contradict(&event, required_span);
            may_support += supports as usize;
            may_contradict += contradicts as usize;
            relevant += (supports || contradicts) as usize;
        }
        if relevant > 0 {
            let passes = filters.is_empty();
            let mut worst_probs = probs.clone();
            worst_probs.resize(probs.len() + may_contradict, 1.0);
            let worst = judge(depth + may_contradict, count, &worst_probs).4;
            let best = judge(depth + relevant, count + may_support, &probs).4;
            if worst.is_empty() != passes || best.is_empty() != passes {
                filters.push("INDEL_QUALITY_INCOMPLETE");
            }
        }
        let mut artifact_info = format!("SOR={sor:.3}");
        if is_significant(&filters) {
            let alt_evidence: Vec<_> = support.iter().map(|o| &o.evidence).collect();
            let pool: Vec<_> = eligible
                .iter()
                .filter(|o| o.event.as_ref() != Some(&event))
                .map(|o| &o.evidence)
                .collect();
            let assessment = artifact::assess(
                &cfg.artifact,
                amplicons,
                chunk.id,
                output_pos0,
                &vcf.alternate,
                &alt_evidence,
                &pool,
            );
            filters.extend(assessment.filters(&cfg.artifact));
            artifact_info.push(';');
            artifact_info.push_str(&assessment.info(!amplicons.is_empty()));
            summary.artifact_assessed_alleles += 1;
        }
        let avg = |f: fn(&indel::Observation) -> f64| {
            support
                .iter()
                .map(|o| f(o.event_observation.as_ref().unwrap()))
                .sum::<f64>()
                / count as f64
        };
        let reference = String::from_utf8(vcf.reference).context("non-ASCII indel REF")?;
        let alternate = String::from_utf8(vcf.alternate).context("non-ASCII indel ALT")?;
        output.push(IndelCandidate {
            pos: output_pos0 + 1,
            reference,
            alternate,
            raw_pos: pos + 1,
            kind: if insertion { "INS" } else { "DEL" },
            depth,
            ref_depth,
            count,
            other_depth: depth - ref_depth - count,
            forward,
            reverse,
            p,
            corrected,
            lperr,
            method,
            strand_p,
            mean_indel_q: avg(|o| o.indel_quality as f64),
            mean_alignment_q: {
                let scored: Vec<_> = support
                    .iter()
                    .filter_map(|o| o.event_observation.as_ref())
                    .filter(|o| o.alignment_scored)
                    .collect();
                (!scored.is_empty()).then(|| {
                    scored
                        .iter()
                        .map(|o| o.alignment_quality as f64)
                        .sum::<f64>()
                        / scored.len() as f64
                })
            },
            cigar_only,
            mean_mapping_q: avg(|o| o.mapping_quality as f64),
            unscored: relevant,
            filters,
            artifact_info,
            link: None,
        });
    }
    Ok(output)
}

#[cfg(test)]
mod caller_tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;

    #[test]
    fn htslib_baq_ignores_clipped_bases_beyond_the_contig_start() {
        use rust_htslib::bam::record::Cigar;
        // 12 bases of UTR absent from the reference precede the CDS.
        let reference =
            b"ATGAATCCAAACCAAAAGATAATAACCATTGGTTCGGTCTGCATGACAATTGGAATGGCTAACTTAATATTAC";
        let mut sequence = b"GAGCAAAAGCAG".to_vec();
        sequence.extend_from_slice(&reference[..50]);
        let mut r = Record::new();
        r.set(
            b"r",
            Some(&CigarString(vec![Cigar::SoftClip(12), Cigar::Match(50)])),
            &sequence,
            &vec![38; sequence.len()],
        );
        r.set_tid(0);
        r.set_pos(0);
        let c_reference = CString::new(&reference[..]).unwrap();
        let errors =
            alignment_errors(&r, &c_reference, reference.len(), AlignmentMode::HtslibBaq).unwrap();
        let cache = CachedAlignment {
            errors,
            molecule: 0,
        };
        for qpos in 0..sequence.len() {
            let e = cache.error_at(qpos, AlignmentMode::HtslibBaq).unwrap();
            assert!(e < 0.01, "alignment error {e} at read offset {qpos}");
        }
    }

    #[test]
    fn unscored_molecules_support_or_contradict_only_what_they_could_show() {
        let deletion = |start, len: usize| indel::Event {
            start,
            deleted: vec![b'A'; len],
            inserted: vec![],
        };
        let target = deletion(10, 6);
        let mut unscored = Unscored::default();
        unscored.add(Shown::Event(target.clone()), 40, false, Reason::Discordant);
        assert!(unscored.may_support(&target));
        assert!(!unscored.may_contradict(&target, 6));

        // A different allele or an overlength event cannot support the target
        // but contradicts it when it aligns through the right flank.
        for other in [
            Shown::Event(deletion(10, 7)),
            Shown::Other {
                deletion: true,
                len: 60,
            },
            Shown::Reference,
        ] {
            let mut unscored = Unscored::default();
            unscored.add(other, 6, false, Reason::Discordant);
            assert!(!unscored.may_support(&target));
            assert!(unscored.may_contradict(&target, 6));
            assert!(!unscored.may_contradict(&target, 7));
        }

        // Discordant mates (event vs reference) could go either way; an
        // unclassifiable event could be anything.
        let mut discordant = Unscored::default();
        discordant.add(Shown::Event(target.clone()), 0, false, Reason::Discordant);
        discordant.add(Shown::Reference, 20, true, Reason::Discordant);
        assert!(discordant.may_support(&target) && discordant.may_contradict(&target, 6));
        let mut unknown = Unscored::default();
        unknown.add(Shown::Unknown, 20, false, Reason::Discordant);
        assert!(unknown.may_support(&target) && unknown.may_contradict(&target, 6));
    }

    #[test]
    fn right_flank_requires_contiguous_reference_alignment() {
        let mut record = Record::new();
        let cases = [
            (vec![Cigar::Match(3)], b"AAA".as_slice(), 0),
            (vec![Cigar::Match(5)], b"AAAAA".as_slice(), 2),
            (
                vec![Cigar::Match(3), Cigar::RefSkip(2), Cigar::Match(4)],
                b"AAAAAAA".as_slice(),
                0,
            ),
            (
                vec![Cigar::Match(3), Cigar::Del(2), Cigar::Match(4)],
                b"AAAAAAA".as_slice(),
                0,
            ),
            (
                vec![Cigar::Match(3), Cigar::Ins(2), Cigar::Match(4)],
                b"AAAAAAAAA".as_slice(),
                4,
            ),
        ];
        for (cigar, sequence, expected) in cases {
            record.set(
                b"read",
                Some(&CigarString(cigar)),
                sequence,
                &vec![40; sequence.len()],
            );
            record.set_pos(0);
            assert_eq!(right_reference_span(&record, 2), expected);
        }
    }

    /// No indel anchored beyond the fetch window can normalize back into the
    /// chunk, for every event of every allowed length in repetitive sequence.
    #[test]
    fn indel_fetch_window_covers_every_event_that_can_shift_into_the_chunk() {
        let cfg = CallerConfig {
            max_indel_len: 4,
            ..Default::default()
        };
        let mut shifted_in = 0;
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for round in 0..12 {
            let alphabet: &[u8] = if round % 2 == 0 { b"AC" } else { b"ACGT" };
            let seq: Vec<u8> = (0..120)
                .map(|i| {
                    // Runs of a repeat unit make long left shifts possible.
                    if (i / 17) % 2 == 0 {
                        alphabet[(i % (1 + round % 3)) % alphabet.len()]
                    } else {
                        alphabet[(next() % alphabet.len() as u64) as usize]
                    }
                })
                .collect();
            for end in [10usize, 30, 47, 80] {
                let window = indel_fetch_end(&seq, end as u64, &cfg) as usize;
                assert!(window >= end && window <= seq.len());
                for start in end + 1..seq.len() - 7 {
                    for length in 1..=cfg.max_indel_len {
                        let mut events = vec![indel::Event {
                            start,
                            deleted: seq[start..start + length].to_vec(),
                            inserted: vec![],
                        }];
                        for code in 0..(alphabet.len().pow(length as u32)) {
                            let inserted = (0..length)
                                .map(|k| {
                                    alphabet[code / alphabet.len().pow(k as u32) % alphabet.len()]
                                })
                                .collect();
                            events.push(indel::Event {
                                start,
                                deleted: vec![],
                                inserted,
                            });
                        }
                        for event in events {
                            let Some(vcf) = indel::normalize(&event, &seq) else {
                                continue;
                            };
                            let output_pos0 = vcf.pos - 1;
                            if output_pos0 < end {
                                shifted_in += 1;
                                // Anchored at column start - 1, which must be scanned.
                                assert!(
                                    start - 1 < window,
                                    "round {round} end {end} start {start} {event:?} window {window}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(shifted_in > 100, "only {shifted_in} events shifted in");
    }
}
