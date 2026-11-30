//! The sample's own indel error rates and the indel alleles worth testing.
//!
//! One pass over the BAM counts every indel the alignments show, left-aligned,
//! the read depth at every position, and the substitutions common enough to
//! be real (so that a read carrying one beside an indel is not taken to fit
//! badly). From those counts come (a) the candidate alleles, and (b) how often a molecule shows an indel of a given
//! kind by error: a rate per class of event (one base of a homopolymer run by
//! the run's base and length; several bases of a run by its length; a one-base
//! insertion of a new base; other longer events by length and by whether they
//! copy or remove a tandem repeat), fitted on the
//! sites that do not look variant and cross-fitted over reference blocks so
//! that no site sets its own rate, plus how much that rate varies from site to
//! site within a class.

use crate::bam_io;
use crate::chunk::Chunk;
use crate::config::{CallerConfig, ReadKind};
use crate::depth_cap::DepthCap;
use crate::error_model::{block_size, estimate_dispersion_censored, fold_of, Censoring, FOLDS};
use crate::indel::{cigar_events_at, haplotype, left_aligned, Event};
use crate::reference::{base_index, is_acgt, Intervals};
use crate::run_length::{self, Run, RunEvidence, RunLengthModel};
use anyhow::{Context, Result};
use rust_htslib::{bam, bam::Read};
use serde::Serialize;
use std::collections::HashMap;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Homopolymer run lengths 1..=8, with 9 meaning 9 or more.
const RUN_BINS: usize = 9;
const SLIP_CELLS: usize = 4 * RUN_BINS;
/// A one-base insertion of a base other than the one that follows.
const NOVEL: usize = SLIP_CELLS;
/// Two, or three and more, bases of a homopolymer run: run length class
/// (up to 3, 4-5, 6-7, 8+) times those two sizes.
const RUN_MULTI: usize = NOVEL + 1;
/// Other events of two or more bases: length class (2, 3-5, 6+) times tandem or not.
const MULTI: usize = RUN_MULTI + 8;
pub(crate) const CELLS: usize = MULTI + 6;
/// Classes whose site-to-site variation is fitted separately: one base of runs
/// of 1, 2, 3 and 4 or more bases, new-base insertions, several bases of a
/// run of 4 or more bases, and other longer events.
pub(crate) const DISPERSION_CLASSES: usize = 7;
/// Error tests one reference position can give rise to: a class of event is
/// tested against the rate of any event of that class at the site, and a site
/// has ten classes of insertion and nine of deletion.
pub const FAMILIES_PER_SITE: u64 = 19;

const PRIOR_RATE: f64 = 0.01;
const PRIOR_OBSERVATIONS: f64 = 200.0;
/// A class's rate is pulled towards its parent class with the weight of this
/// many sites at the class's own depth. Error rates vary from site to site, so
/// what a class's rate rests on is how many sites it has, not how many reads:
/// a class seen at three sites says little, however deep they are.
const PRIOR_SITES: f64 = 20.0;
/// No class is taken to be rarer than this, however clean the sample.
const MIN_RATE: f64 = 1e-6;
/// A site with an allele in at least this many reads and this share of them is
/// taken to be variant and left out of the error rates.
const VARIANT_MIN_READS: u32 = 3;
const VARIANT_MIN_FRACTION: f64 = 0.05;
/// A substitution in at least this many reads and this share of them at its
/// position is common: a read showing it is charged for how rare it is there,
/// not for a sequencing error.
const COMMON_MIN_READS: u32 = 3;
const COMMON_MIN_FRACTION: f64 = 0.01;
/// An indel in at least this many reads and this share of them may have left
/// reads misaligned around it: reads within [`BESIDE_REACH`] bases of where it
/// can sit get the base-alignment model.
const BESIDE_MIN_READS: u32 = 3;
const BESIDE_MIN_FRACTION: f64 = 0.02;
const BESIDE_REACH: usize = 5;
/// Site counts up to this are kept exactly when grouping sites for the
/// dispersion fit; larger ones are rounded on a 5% geometric grid.
const SITE_COUNT_EXACT: u32 = 40;
/// Fewer fitted sites than this in a class borrow another class's variation.
const MIN_DISPERSION_SITES: u64 = 100;
/// Upper limit of the fitted gamma variance for events within homopolymer
/// runs of 4 or more bases (`HRUN >= 4`, one or more bases). Real indel errors
/// are strongly clustered (unbounded fits reach 16), but on long homopolymers
/// with high error rates an unbounded fit costs true 1-5% indels
/// (docs/validation.md). The rarer classes (`HRUN <= 3`, new-base insertions,
/// and longer events outside `HRUN >= 4` runs) keep the fitted value: their
/// errors are rare on average and concentrated at few sites, which is what a
/// large variance says, and a real allele of those classes stands far above its
/// class's rate at any fraction worth calling.
const RUN_DISPERSION_MAX: f64 = 1.0;
/// Assumed share of sites carrying a real indel the exclusion rule missed.
const CONTAMINATION: f64 = 3e-3;

/// A handful of real low-frequency indels would otherwise drive the fit:
/// counts above several times the expectation count as "at least this many".
/// Using 8x mu avoids censoring the normal Gamma-Poisson variance tail at high depth.
fn censor(mu: f64) -> u32 {
    (3.0 + (8.0 * mu).ceil()).min(1e9) as u32
}

/// A site count as grouped for the dispersion fit.
fn grouped_count(k: u32) -> u32 {
    if k <= SITE_COUNT_EXACT {
        k
    } else {
        1.05f64
            .powf((f64::from(k).ln() / 1.05f64.ln()).round())
            .round() as u32
    }
}

fn same(a: u8, b: u8) -> bool {
    a.eq_ignore_ascii_case(&b)
}

/// Length of the run of `base` starting at `start`, capped at the last bin.
fn run_length(reference: &[u8], start: usize, base: u8) -> usize {
    reference[start.min(reference.len())..]
        .iter()
        .take(RUN_BINS)
        .take_while(|&&b| same(b, base))
        .count()
}

fn length_bin(len: usize) -> usize {
    match len {
        2 => 0,
        3..=5 => 1,
        _ => 2,
    }
}

fn run_multi_cell(run: usize, len: usize) -> usize {
    let bin = match run {
        0..=3 => 0,
        4 | 5 => 1,
        6 | 7 => 2,
        _ => 3,
    };
    RUN_MULTI + bin * 2 + usize::from(len >= 3)
}

/// Kind (0 insertion, 1 deletion) and class of a left-aligned event.
pub(crate) fn classify(event: &Event, reference: &[u8]) -> (usize, usize) {
    let bases = event.bases();
    let (kind, s, len) = (usize::from(!event.is_insertion()), event.start, bases.len());
    if len == 1 {
        let run = run_length(reference, s, bases[0]);
        if run == 0 {
            return (kind, NOVEL);
        }
        return (
            kind,
            base_index(bases[0].to_ascii_uppercase()) * RUN_BINS + run - 1,
        );
    }
    if bases.iter().all(|&b| same(b, bases[0])) {
        let run = run_length(reference, s, bases[0]);
        if run > 0 {
            return (kind, run_multi_cell(run, len));
        }
    }
    let copy = if kind == 0 { s } else { s + len };
    let tandem = reference
        .get(copy..copy + len)
        .is_some_and(|next| next.eq_ignore_ascii_case(bases));
    (kind, MULTI + length_bin(len) * 2 + usize::from(tandem))
}

pub(crate) fn dispersion_class(cell: usize) -> usize {
    match cell {
        c if c < SLIP_CELLS => match c % RUN_BINS {
            0 => 0,
            1 => 1,
            2 => 2,
            _ => 3,
        },
        NOVEL => 4,
        c if (RUN_MULTI + 2..MULTI).contains(&c) => 5,
        _ => 6,
    }
}

/// Whether a tandem deletion with a length in `bin` can be left-aligned at `p`.
fn tandem_deletion_site(reference: &[u8], p: usize, bin: usize, max_len: usize) -> bool {
    let lengths = match bin {
        0 => 2..=2,
        1 => 3..=5,
        _ => 6..=max_len.max(6),
    };
    lengths.into_iter().any(|len| {
        p + 2 * len <= reference.len()
            && (p == 0 || !same(reference[p - 1], reference[p + len - 1]))
            && reference[p..p + len]
                .iter()
                .any(|&b| !same(b, reference[p]))
            && reference[p..p + len].eq_ignore_ascii_case(&reference[p + len..p + 2 * len])
    })
}

/// The classes of event that can be left-aligned at `p`, as (kind, class).
fn site_cells(reference: &[u8], p: usize, max_len: usize, mut emit: impl FnMut(usize, usize)) {
    let base = reference[p];
    if p == 0 || !same(reference[p - 1], base) {
        let run = run_length(reference, p, base);
        let cell = base_index(base.to_ascii_uppercase()) * RUN_BINS + run - 1;
        emit(0, cell);
        emit(1, cell);
        for len in [2, 3] {
            emit(0, run_multi_cell(run, len));
            if run >= len {
                emit(1, run_multi_cell(run, len));
            }
        }
    }
    emit(0, NOVEL);
    for bin in 0..3 {
        emit(0, MULTI + bin * 2);
        emit(1, MULTI + bin * 2);
        // A copied dinucleotide of one base belongs to the run classes.
        let copies = bin > 0
            || reference.get(p + 1).is_some_and(|&next| {
                !same(base, next) && (p == 0 || !same(reference[p - 1], next))
            });
        if copies {
            emit(0, MULTI + bin * 2 + 1);
        }
        if tandem_deletion_site(reference, p, bin, max_len) {
            emit(1, MULTI + bin * 2 + 1);
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Counts {
    observations: u64,
    events: u64,
    sites: u64,
}

impl Counts {
    fn add(&mut self, other: Counts) {
        self.observations += other.observations;
        self.events += other.events;
        self.sites += other.sites;
    }

    /// Parameters of the beta posterior of the rate, given the parent class's rate.
    fn posterior(self, parent: f64) -> (f64, f64) {
        let per_site = self.observations as f64 / self.sites.max(1) as f64;
        let weight = PRIOR_OBSERVATIONS.max(PRIOR_SITES * per_site);
        let events = self.events.min(self.observations);
        (
            events as f64 + parent * weight,
            (self.observations - events) as f64 + (1.0 - parent) * weight,
        )
    }

    fn mean(self, parent: f64) -> f64 {
        let (alpha, beta) = self.posterior(parent);
        alpha / (alpha + beta)
    }
}

type Table<T> = [[T; CELLS]; 2];

/// An indel allele to test.
#[derive(Clone)]
pub(crate) struct Candidate {
    /// Left-aligned.
    pub(crate) event: Event,
    pub(crate) span_end: usize,
    /// Reads whose alignment shows it.
    pub(crate) raw: u32,
    /// Reads whose alignment spans it with [`SPAN_FLANK`] bases either side, and those of them
    /// that show it.
    pub(crate) spanning: u32,
    pub(crate) raw_spanning: u32,
    /// Long reads: the same event as a dominant indel nearby, written a few bases away
    /// (see [`flag_shifted`]).
    pub(crate) shifted: bool,
    /// Long reads, one- or two-base homopolymer indels: what the run-length model says.
    pub(crate) run: Option<RunEvidence>,
    kind: usize,
    cell: usize,
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct ClassSummary {
    pub sites: u64,
    pub observations: u64,
    pub events: u64,
    /// Phred of the cautious upper error rate the test uses.
    pub phred: f64,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct KindSummary {
    /// One base of a homopolymer run, indexed `base * 9 + (run length - 1)` with A, C, G, T.
    pub run: Vec<ClassSummary>,
    /// A one-base insertion of a base other than the one that follows.
    pub novel: ClassSummary,
    /// Two, or three and more, bases of a run, indexed `run class * 2 + (3 or more)`
    /// with run classes up to 3, 4-5, 6-7, 8+.
    pub run_longer: Vec<ClassSummary>,
    /// Other longer events, indexed `length class * 2 + tandem` with length classes 2, 3-5, 6+.
    pub longer: Vec<ClassSummary>,
    /// Gamma variance of the site-to-site error rate for one base of runs of 1, 2, 3 and
    /// 4 or more bases, new-base insertions, several bases of a run of 4 or more bases, and
    /// other longer events; and the sites behind each fit.
    pub dispersion: [f64; DISPERSION_CLASSES],
    pub dispersion_sites: [u64; DISPERSION_CLASSES],
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct IndelModelSummary {
    /// Indels seen in read alignments, the distinct alleles among them, and those tested.
    pub aligned_events: u64,
    pub distinct_alleles: u64,
    pub candidate_alleles: u64,
    pub skipped_long_events: u64,
    pub training_sites: u64,
    pub excluded_variant_sites: u64,
    pub insertion: KindSummary,
    pub deletion: KindSummary,
    /// Exact-allele classifier null; absent for short reads or no usable background.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub classified: Option<crate::indel_null::Summary>,
}

pub(crate) struct IndelModel {
    /// Candidates of each BAM contig, sorted by start.
    candidates: Vec<Vec<Candidate>>,
    /// Per contig, largest `span_end - event.start` among short (`<= COMPENSATING_MAX_LEN`)
    /// candidates, for bounded lookup in [`Self::compensating_indel`].
    max_short_span: Vec<usize>,
    /// Cautious upper rate per fold, fitted on the other folds.
    upper: Vec<Table<f64>>,
    phi: [[f64; DISPERSION_CLASSES]; 2],
    classified: Option<crate::indel_null::Model>,
    /// CIGAR variant-site exclusion retained for the matched classifier fit.
    variant_sites: Vec<Vec<usize>>,
    /// Common substitutions of each contig, sorted: position, base index, and
    /// the Phred of the base's share of the reads there.
    common: Vec<Vec<(u32, u8, u8)>>,
    /// Sorted, merged stretches of each contig beside an indel of some frequency.
    beside: Vec<Vec<(u32, u32)>>,
    pub(crate) summary: IndelModelSummary,
    /// Callable reference bases with at least `--min-depth` reads: the sites that are tested.
    pub(crate) tested_bases: u64,
    /// Candidate alleles of one or two bases over all contigs: on long reads, the indels the
    /// haplotype linkage test may be asked about.
    pub(crate) small_candidates: u64,
    /// Stretches inside covered sequence where the depth collapses.
    pub(crate) dropouts: Vec<crate::coverage::Dropout>,
    block_bp: u64,
}

impl IndelModel {
    /// What a mismatch costs at most, for each read base (A, C, G, T), at each
    /// of `positions` (`u32::MAX` where a base has no reference position).
    pub(crate) fn mismatch_caps(&self, tid: u32, positions: &[u32], default: u8) -> Vec<[u8; 4]> {
        let common = self.common.get(tid as usize).map_or(&[][..], Vec::as_slice);
        positions
            .iter()
            .map(|&p| {
                let mut caps = [default; 4];
                let from = common.partition_point(|c| c.0 < p);
                for &(_, base, phred) in common[from..].iter().take_while(|c| c.0 == p) {
                    caps[base as usize] = phred.min(default);
                }
                caps
            })
            .collect()
    }

    /// Common substitutions of a contig at positions `[lo, hi)`, sorted by position.
    pub(crate) fn common_between(&self, tid: u32, lo: u32, hi: u32) -> &[(u32, u8, u8)] {
        let common = self.common.get(tid as usize).map_or(&[][..], Vec::as_slice);
        let from = common.partition_point(|c| c.0 < lo);
        let to = common.partition_point(|c| c.0 < hi);
        &common[from..to]
    }

    /// Whether reference `[lo, hi)` touches a stretch beside an indel of some frequency.
    pub(crate) fn beside_indel(&self, tid: u32, lo: u64, hi: u64) -> bool {
        let stretches = self.beside.get(tid as usize).map_or(&[][..], Vec::as_slice);
        let i = stretches.partition_point(|s| u64::from(s.1) <= lo);
        stretches.get(i).is_some_and(|s| u64::from(s.0) < hi)
    }

    pub(crate) fn candidates(&self, tid: u32) -> &[Candidate] {
        self.candidates.get(tid as usize).map_or(&[], Vec::as_slice)
    }

    /// Long reads: whether `(pos, alt)` at `snv_af_all` (alt / all covering molecules) sits at the
    /// exact shifted boundary of a common short (`<= 3` bp) indel where a compensating opposite-sign
    /// homopolymer slip cancels the net length change so the aligner writes a gapless substitution.
    pub(crate) fn compensating_indel(
        &self,
        tid: u32,
        seq: &[u8],
        pos: usize,
        alt: u8,
        snv_af_all: f64,
    ) -> bool {
        const MAX_LEN: usize = 3;
        const MIN_INDEL_AF: f64 = 0.12;
        const MAX_SNV_RATIO: f64 = 0.45;
        let list = self.candidates(tid);
        if list.is_empty() {
            return false;
        }
        let max_span = self.max_short_span.get(tid as usize).copied().unwrap_or(0);
        let hi = list.partition_point(|c| c.event.start <= pos + MAX_LEN);
        let lo_bound = pos.saturating_sub(max_span + MAX_LEN);
        for c in list[..hi].iter().rev() {
            if c.event.start < lo_bound {
                break;
            }
            let bases = c.event.bases();
            let len = bases.len();
            if len == 0 || len > MAX_LEN {
                continue;
            }
            let raw_af = f64::from(c.raw_spanning) / f64::from(c.spanning.max(1));
            let iaf = match c.run {
                Some(r) if r.carries() => raw_af.max(r.af),
                Some(_) => continue,
                None => raw_af,
            };
            if iaf < MIN_INDEL_AF || snv_af_all > MAX_SNV_RATIO * iaf {
                continue;
            }
            let ev_start = c.event.start;
            let sp_end = c.span_end;
            let matches = if c.event.is_insertion() {
                (pos < ev_start
                    && pos + len >= ev_start
                    && alt.eq_ignore_ascii_case(&bases[pos + len - ev_start]))
                    || (pos >= sp_end
                        && pos < sp_end + len
                        && alt.eq_ignore_ascii_case(&bases[(pos - ev_start) % len]))
            } else {
                ev_start <= pos + 1
                    && pos <= sp_end
                    && ((pos + len < seq.len() && alt.eq_ignore_ascii_case(&seq[pos + len]))
                        || (pos >= len && alt.eq_ignore_ascii_case(&seq[pos - len])))
            };
            if matches {
                return true;
            }
        }
        false
    }

    /// Probability that a molecule without the allele shows an event of its class at its site.
    pub(crate) fn rate(&self, tid: u32, candidate: &Candidate) -> f64 {
        let fold = fold_of(tid, candidate.event.start as u64, self.block_bp);
        if candidate.event.bases().len() <= 2 {
            if let Some(rate) = self
                .classified
                .as_ref()
                .and_then(|m| m.rate(fold, candidate.kind, candidate.cell))
            {
                return rate;
            }
        }
        self.upper[fold][candidate.kind][candidate.cell]
    }

    pub(crate) fn null_observation(
        &self,
        tid: u32,
        c: &Candidate,
    ) -> crate::indel_null::Observation {
        crate::indel_null::Observation {
            tid,
            pos: c.event.start,
            fold: fold_of(tid, c.event.start as u64, self.block_bp),
            kind: c.kind,
            cell: c.cell,
            count: 0,
            offset: 0.0,
            exposure: 0.0,
            excluded: self.variant_sites[tid as usize]
                .binary_search(&c.event.start)
                .is_ok(),
        }
    }

    pub(crate) fn null_candidate(event: Event, reference: &[u8]) -> Candidate {
        let (kind, cell) = classify(&event, reference);
        Candidate {
            span_end: event.span_end(reference),
            event,
            raw: 0,
            spanning: 0,
            raw_spanning: 0,
            shifted: false,
            run: None,
            kind,
            cell,
        }
    }

    pub(crate) fn set_classified(&mut self, model: crate::indel_null::Model) {
        self.summary.classified = Some(model.summary.clone());
        self.classified = Some(model);
    }

    pub(crate) fn classified_sites(&self, tid: u32, candidate: &Candidate) -> Option<usize> {
        if candidate.event.bases().len() > 2 {
            return None;
        }
        let fold = fold_of(tid, candidate.event.start as u64, self.block_bp);
        self.classified
            .as_ref()
            .and_then(|m| m.sites(fold, candidate.kind, candidate.cell))
    }

    pub(crate) fn matched_null_supported(&self, tid: u32, event: &Event, reference: &[u8]) -> bool {
        let lo = event.start.saturating_sub(2) as u32;
        let hi = event
            .span_end(reference)
            .max(event.start + 1)
            .saturating_add(2) as u32;
        if !self.common_between(tid, lo, hi).is_empty() {
            return false;
        }
        let (kind, cell) = classify(event, reference);
        let fold = fold_of(tid, event.start as u64, self.block_bp);
        self.classified
            .as_ref()
            .is_some_and(|m| m.supported(fold, kind, cell))
    }

    /// Gamma variance of that rate from site to site.
    pub(crate) fn phi(&self, tid: u32, candidate: &Candidate) -> f64 {
        if candidate.event.bases().len() <= 2 {
            let fold = fold_of(tid, candidate.event.start as u64, self.block_bp);
            if let Some(phi) = self
                .classified
                .as_ref()
                .and_then(|m| m.phi(fold, candidate.kind, candidate.cell))
            {
                return phi;
            }
        }
        self.phi[candidate.kind][dispersion_class(candidate.cell)]
    }
}

struct Scan {
    depth: Vec<u32>,
    /// Depth of reads spanning each position with a CIGAR deletion (`D`), unmasked.
    del_depth: Vec<u32>,
    /// Junction-unmasked depth (including primer ends) for event-spanning shares.
    span_depth: Vec<u32>,
    /// Alignments ending at each position (exclusive reference end).
    ends: Vec<u32>,
    /// Reads showing each base other than the reference's, per position.
    other: Vec<[u32; 4]>,
    /// Reads showing each event, and those of them spanning it with [`SPAN_FLANK`] bases.
    events: HashMap<Event, (u32, u32)>,
    too_long: u64,
    /// Long reads: the homopolymer runs starting in the chunk and the lengths reads show there.
    runs: Vec<Run>,
}

/// Aligned bases a read needs on both sides of an event's stretch to count as spanning it.
pub(crate) const SPAN_FLANK: usize = 8;

/// Reads covering all of `[a, b)`: those covering `a` less those of them that end before `b`
/// (a read lying wholly inside the stretch is subtracted too, which only errs low).
fn spanning(depth: &[u32], ends: &[u32], a: usize, b: usize) -> u32 {
    let Some(&at) = depth.get(a) else {
        return 0;
    };
    let ended: u32 = ends
        .get(a + 1..b.min(ends.len()))
        .map_or(0, |e| e.iter().sum());
    at.saturating_sub(ended)
}

/// Read depth over the chunk and the indels whose aligned position lies in it.
fn scan_chunk(
    reader: &mut bam::IndexedReader,
    chunk: &Chunk,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
) -> Result<Scan> {
    let (start, end) = (chunk.start as usize, chunk.end as usize);
    let mut steps = vec![0i32; end - start + 1];
    let mut del_steps = vec![0i32; end - start + 1];
    let mut span_steps = vec![0i32; end - start + 1];
    let mut scan = Scan {
        depth: Vec::new(),
        del_depth: Vec::new(),
        span_depth: Vec::new(),
        ends: vec![0; end - start],
        other: vec![[0; 4]; end - start],
        events: HashMap::new(),
        too_long: 0,
        runs: Vec::new(),
    };
    let long_reads = cfg.reads == ReadKind::Long;
    let contig_primers = primers.of_contig(chunk.id);
    if long_reads {
        scan.runs = run_length::chunk_runs(chunk.seq, start, end);
    }
    let mut query_at = Vec::new();
    let mut cap_scratch = Vec::new();
    reader
        .fetch((chunk.tid, chunk.start as i64, chunk.end as i64))
        .with_context(|| format!("fetching {}:{}-{}", chunk.id, chunk.start, chunk.end))?;
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result?;
        if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates)
            || !depth_cap.keep_record(&record, &mut cap_scratch)
        {
            continue;
        }
        let span = if contig_primers.is_empty() {
            (0, 0)
        } else {
            bam_io::aligned_span(&record)
        };
        let junction = if long_reads {
            bam_io::junction_bounds(&record)
        } else {
            (0, record.seq_len())
        };
        if long_reads {
            let mask = run_length::ReadMask {
                primers: contig_primers,
                span,
                junction,
            };
            run_length::observe(
                &mut scan.runs,
                &record,
                chunk.seq,
                &mask,
                SPAN_FLANK,
                &mut query_at,
            );
        }
        let (mut ref_pos, mut query_pos) = (record.pos().max(0) as usize, 0usize);
        let mut has_indel = false;
        let (mut j_ref_start, mut j_ref_end) = (usize::MAX, 0usize);
        let (bases, qualities) = (record.seq(), record.qual());
        for &op in record.raw_cigar() {
            let len = (op >> 4) as usize;
            match op & 0xf {
                0 | 2 | 7 | 8 => {
                    let (lo, hi) = (ref_pos.max(start), (ref_pos + len).min(end));
                    if lo < hi {
                        steps[lo - start] += 1;
                        steps[hi - start] -= 1;
                    }
                    if op & 0xf == 2 {
                        has_indel = true;
                        if lo < hi {
                            del_steps[lo - start] += 1;
                            del_steps[hi - start] -= 1;
                        }
                        for p in lo..hi {
                            if bam_io::in_primer_end(contig_primers, span, p as u64) {
                                steps[p - start] -= 1;
                                steps[p - start + 1] += 1;
                                del_steps[p - start] -= 1;
                                del_steps[p - start + 1] += 1;
                            }
                        }
                    } else {
                        let q_lo = query_pos.max(junction.0);
                        let q_hi = (query_pos + len).min(junction.1);
                        if q_lo < q_hi {
                            j_ref_start = j_ref_start.min(ref_pos + (q_lo - query_pos));
                            j_ref_end = j_ref_end.max(ref_pos + (q_hi - query_pos));
                        }
                        for p in lo..hi {
                            let q = query_pos + (p - ref_pos);
                            let masked = bam_io::in_primer_end(contig_primers, span, p as u64)
                                || q < junction.0
                                || q >= junction.1;
                            if masked {
                                steps[p - start] -= 1;
                                steps[p - start + 1] += 1;
                                continue;
                            }
                            let base = bases.encoded_base(q);
                            // A, C, G, T are 1, 2, 4, 8 in BAM's encoding.
                            if base.count_ones() == 1
                                && bam_io::usable_bq(qualities[q], cfg.min_baseq)
                                && b"=ACMGRSVTWYHKDBN"[base as usize]
                                    != chunk.seq[p].to_ascii_uppercase()
                            {
                                scan.other[p - start][base.trailing_zeros() as usize] += 1;
                            }
                        }
                        query_pos += len;
                    }
                    ref_pos += len;
                }
                3 => ref_pos += len,
                1 => {
                    has_indel = true;
                    query_pos += len;
                }
                4 => query_pos += len,
                _ => (),
            }
        }
        if j_ref_start < j_ref_end {
            let slo = j_ref_start.max(start);
            let shi = j_ref_end.min(end);
            if slo < shi {
                span_steps[slo - start] += 1;
                span_steps[shi - start] -= 1;
            }
            if (start..end).contains(&j_ref_end) {
                scan.ends[j_ref_end - start] += 1;
            }
        }
        if has_indel {
            let events = &mut scan.events;
            cigar_events_at(
                &record,
                chunk.seq,
                cfg.max_indel_len,
                &mut scan.too_long,
                |e, q| {
                    if q < junction.0 || q >= junction.1 {
                        return;
                    }
                    if e.start >= start
                        && e.start < end
                        && !bam_io::in_primer_end(contig_primers, span, e.start as u64)
                    {
                        if let Some(aligned) = left_aligned(&e, chunk.seq) {
                            let spans = j_ref_start < j_ref_end
                                && j_ref_start + SPAN_FLANK <= aligned.start
                                && aligned.span_end(chunk.seq) + SPAN_FLANK <= j_ref_end;
                            let entry = events.entry(aligned).or_insert((0, 0));
                            entry.0 += 1;
                            entry.1 += u32::from(spans);
                        }
                    }
                },
            );
        }
    }
    let mut depth = 0i32;
    scan.depth = steps[..end - start]
        .iter()
        .map(|step| {
            depth += step;
            depth as u32
        })
        .collect();
    let mut d_depth = 0i32;
    scan.del_depth = del_steps[..end - start]
        .iter()
        .map(|step| {
            d_depth += step;
            d_depth as u32
        })
        .collect();
    let mut s_depth = 0i32;
    scan.span_depth = span_steps[..end - start]
        .iter()
        .map(|step| {
            s_depth += step;
            s_depth as u32
        })
        .collect();
    Ok(scan)
}

fn scan_all(
    bam_path: &Path,
    chunks: &[Chunk],
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
) -> Result<Vec<Scan>> {
    let next = AtomicUsize::new(0);
    let work = || -> Result<Vec<(usize, Scan)>> {
        let mut reader = bam::IndexedReader::from_path(bam_path)
            .with_context(|| format!("opening indexed BAM {}", bam_path.display()))?;
        let _ = reader.set_threads(crate::bam_io::extra_threads(cfg.threads));
        let mut mine = Vec::new();
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            let Some(chunk) = chunks.get(i) else {
                return Ok(mine);
            };
            mine.push((i, scan_chunk(&mut reader, chunk, primers, cfg, depth_cap)?));
        }
    };
    let workers = cfg.threads.clamp(1, chunks.len().max(1));
    let mut scans: Vec<(usize, Scan)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers).map(|_| scope.spawn(work)).collect();
        let mut all = Vec::new();
        for handle in handles {
            all.extend(handle.join().expect("indel scan worker panicked")?);
        }
        Ok::<_, anyhow::Error>(all)
    })?;
    scans.sort_by_key(|(i, _)| *i);
    Ok(scans.into_iter().map(|(_, scan)| scan).collect())
}

fn pooled(folds: &[Table<Counts>], leave_out: Option<usize>) -> Table<Counts> {
    let mut total = [[Counts::default(); CELLS]; 2];
    for (f, table) in folds.iter().enumerate() {
        if Some(f) == leave_out {
            continue;
        }
        for kind in 0..2 {
            for cell in 0..CELLS {
                total[kind][cell].add(table[kind][cell]);
            }
        }
    }
    total
}

/// Posterior mean rate per class and a cautious upper value (mean plus two
/// standard deviations). One base of a run shrinks to the rate of its run
/// length over all four bases; two bases of a run to one base of runs of that
/// length class, and three or more to two; the other classes to their pooled rate.
fn rates(counts: &Table<Counts>) -> (Table<f64>, Table<f64>) {
    let (mut mean, mut upper) = ([[0.0; CELLS]; 2], [[0.0; CELLS]; 2]);
    let sum = |cells: &mut dyn Iterator<Item = Counts>| {
        cells.fold(Counts::default(), |mut a, c| {
            a.add(c);
            a
        })
    };
    for kind in 0..2 {
        let table = &counts[kind];
        let slip = sum(&mut table[..SLIP_CELLS].iter().copied()).mean(PRIOR_RATE);
        let rest = sum(&mut table[MULTI..].iter().copied().chain([table[NOVEL]])).mean(PRIOR_RATE);
        let run_rate = |runs: std::ops::Range<usize>| {
            let cells =
                &mut runs.flat_map(|run| (0..4).map(move |base| table[base * RUN_BINS + run]));
            sum(cells).mean(slip)
        };
        for cell in 0..CELLS {
            let parent = if cell < SLIP_CELLS {
                let run = cell % RUN_BINS;
                run_rate(run..run + 1)
            } else if (RUN_MULTI..MULTI).contains(&cell) {
                let bin = (cell - RUN_MULTI) / 2;
                let one_base = run_rate([0..3, 3..5, 5..7, 7..RUN_BINS][bin].clone());
                if (cell - RUN_MULTI).is_multiple_of(2) {
                    one_base
                } else {
                    table[cell - 1].mean(one_base)
                }
            } else {
                rest
            };
            let (alpha, beta) = table[cell].posterior(parent);
            let m = alpha / (alpha + beta);
            let sd = ((alpha * beta) / ((alpha + beta).powi(2) * (alpha + beta + 1.0))).sqrt();
            mean[kind][cell] = m;
            upper[kind][cell] = (m + 2.0 * sd).clamp(MIN_RATE, 1.0);
        }
    }
    (mean, upper)
}

fn kind_summary(counts: &[Counts; CELLS], upper: &[f64; CELLS]) -> KindSummary {
    let class = |cell: usize| ClassSummary {
        sites: counts[cell].sites,
        observations: counts[cell].observations,
        events: counts[cell].events,
        phred: (-10.0 * upper[cell].log10() * 100.0).round() / 100.0,
    };
    KindSummary {
        run: (0..SLIP_CELLS).map(class).collect(),
        novel: class(NOVEL),
        run_longer: (RUN_MULTI..MULTI).map(class).collect(),
        longer: (MULTI..CELLS).map(class).collect(),
        ..Default::default()
    }
}

/// Long reads place one deletion or insertion a few bases apart, so a dominant indel gets a halo of
/// the same event written nearby at a small fraction of the reads. A candidate is that halo when a
/// candidate of the same kind and length, carried by at least [`SHIFT_DOMINANT_AF`] of the reads
/// spanning its site, lies within [`SHIFT_REACH`] bases, the two alleles spell haplotypes that
/// differ at no more than [`SHIFT_MAX_DIFFERENCES`] bases, and the candidate's share of the reads
/// spanning its own site is at most 1/[`SHIFT_RATIO`] of the dominant's. Shares are those of the
/// read alignments over the whole contig, so the outcome does not depend on how it is chunked.
const SHIFT_REACH: usize = 10;
const SHIFT_DOMINANT_AF: f64 = 0.5;
const SHIFT_RATIO: f64 = 5.0;
const SHIFT_MAX_DIFFERENCES: usize = 2;
/// Reference bases either side of two indels compared as haplotypes.
const SHIFT_EDGE: usize = 3;

fn flag_shifted(list: &mut [Candidate], seq: &[u8], depth: &[u32]) {
    let share = |c: &Candidate| {
        f64::from(c.raw) / f64::from(depth.get(c.event.start).copied().unwrap_or(0).max(1))
    };
    let dominant: Vec<(usize, f64)> = (0..list.len())
        .map(|i| (i, share(&list[i])))
        .filter(|&(_, af)| af >= SHIFT_DOMINANT_AF)
        .collect();
    for (d, dominant_af) in dominant {
        let lo = list[d].event.start.saturating_sub(SHIFT_REACH);
        let hi = list[d].event.end() + SHIFT_REACH;
        let from = list.partition_point(|c| c.event.start < lo);
        for i in from..list.len() {
            if list[i].event.start > hi {
                break;
            }
            let (c, dom) = (&list[i], &list[d]);
            if i == d || share(c) * SHIFT_RATIO > dominant_af {
                continue;
            }
            let same_event = c.event.is_insertion() == dom.event.is_insertion()
                && c.event.bases().len() == dom.event.bases().len()
                && haplotype_differences(seq, &c.event, &dom.event) <= SHIFT_MAX_DIFFERENCES;
            if same_event || nearer_dominant(seq, c, dom) {
                list[i].shifted = true;
            }
        }
    }
}

/// Whether a candidate's haplotype is fewer edits from a dominant indel's than from the reference:
/// another length or position of that indel (a deletion one base longer, the same insertion with a
/// base more), not an allele of its own.
fn nearer_dominant(seq: &[u8], c: &Candidate, dom: &Candidate) -> bool {
    let lo = c
        .event
        .start
        .min(dom.event.start)
        .saturating_sub(SHIFT_EDGE);
    let hi = (c.span_end.max(dom.span_end) + SHIFT_EDGE).min(seq.len());
    let (with_c, _) = haplotype(seq, lo, hi, &[&c.event]);
    let (with_dom, _) = haplotype(seq, lo, hi, &[&dom.event]);
    let reference = seq[lo..hi].to_ascii_uppercase();
    edit_distance(&with_c, &with_dom) < edit_distance(&with_c, &reference)
}

pub(crate) fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            let next = (diagonal + usize::from(x != y))
                .min(row[j] + 1)
                .min(row[j + 1] + 1);
            diagonal = row[j + 1];
            row[j + 1] = next;
        }
    }
    row[b.len()]
}

/// Bases at which the haplotypes of two indels of the same kind and length differ.
fn haplotype_differences(seq: &[u8], a: &Event, b: &Event) -> usize {
    let (x, y) = if a.start <= b.start { (a, b) } else { (b, a) };
    let between = &seq[x.start..y.start];
    let length = x.bases().len();
    let differ = |p: &[u8], q: &[u8]| {
        p.iter()
            .zip(q)
            .filter(|(m, n)| !m.eq_ignore_ascii_case(n))
            .count()
    };
    if x.is_insertion() {
        // From x.start: x's inserted bases then the reference, against the reference then y's.
        let first: Vec<u8> = x.inserted.iter().chain(between).copied().collect();
        let second: Vec<u8> = between.iter().chain(&y.inserted).copied().collect();
        differ(&first, &second)
    } else {
        differ(&seq[x.start + length..y.start + length], between)
    }
}

/// Scan the BAM and fit the model. `chunks` must cover each contig in order.
/// Long reads carry an indel error nearly everywhere, so a candidate must also be carried by a
/// share of the reads at its site. Indels of 3 bases or more are rare as errors, and a lower share
/// finds more of them; one or two bases are mostly noise and gain nothing from it.
const LONG_MIN_FRACTION_SMALL: f64 = 0.02;
const LONG_MIN_FRACTION_LARGE: f64 = 0.01;

pub(crate) fn train(
    bam_path: &Path,
    chunks: &[Chunk],
    targets: Option<&Intervals>,
    primers: &Intervals,
    cfg: &CallerConfig,
    depth_cap: &DepthCap,
) -> Result<IndelModel> {
    let scans = scan_all(bam_path, chunks, primers, cfg, depth_cap)?;
    let contigs = chunks.iter().map(|c| c.tid as usize + 1).max().unwrap_or(0);
    let mut depth: Vec<Vec<u32>> = vec![Vec::new(); contigs];
    let mut span_depth: Vec<Vec<u32>> = vec![Vec::new(); contigs];
    let mut ends: Vec<Vec<u32>> = vec![Vec::new(); contigs];
    let mut common: Vec<Vec<(u32, u8, u8)>> = vec![Vec::new(); contigs];
    let mut events: Vec<HashMap<Event, (u32, u32)>> = vec![HashMap::new(); contigs];
    let mut sequences: Vec<&[u8]> = vec![&[]; contigs];
    let mut runs: Vec<Vec<Run>> = (0..contigs).map(|_| Vec::new()).collect();
    let mut summary = IndelModelSummary::default();
    let mut tested_bases = 0u64;
    let mut small_candidates = 0u64;
    let mut variant_sites = vec![Vec::new(); contigs];
    for (chunk, scan) in chunks.iter().zip(scans) {
        let tid = chunk.tid as usize;
        sequences[tid] = chunk.seq;
        // Bases deep enough to be called are the ones that are tested.
        tested_bases += scan
            .depth
            .iter()
            .enumerate()
            .filter(|&(i, &n)| {
                let pos = chunk.start as usize + i;
                n as usize >= cfg.min_depth
                    && chunk.seq.get(pos).is_some_and(|&b| is_acgt(b))
                    && targets.is_none_or(|x| x.contains(chunk.id, pos as u64))
            })
            .count() as u64;
        for (i, ((other, &n), &del_n)) in scan
            .other
            .iter()
            .zip(&scan.depth)
            .zip(&scan.del_depth)
            .enumerate()
        {
            // Bases inside a majority spanning deletion are mostly misaligned remnants; do not
            // let them lower the mismatch cap that distinguishes the true deletion from shifted ones.
            if del_n * 2 >= n {
                continue;
            }
            for (base, &count) in other.iter().enumerate() {
                let share = f64::from(count) / f64::from(n.max(1));
                if count >= COMMON_MIN_READS && share >= COMMON_MIN_FRACTION {
                    let phred = (-10.0 * share.log10()).ceil() as u8;
                    common[tid].push((chunk.start as u32 + i as u32, base as u8, phred));
                }
            }
        }
        depth[tid].extend(scan.depth);
        span_depth[tid].extend(scan.span_depth);
        runs[tid].extend(scan.runs);
        ends[tid].extend(scan.ends);
        summary.skipped_long_events += scan.too_long;
        for (event, (n, spans)) in scan.events {
            summary.aligned_events += u64::from(n);
            let entry = events[tid].entry(event).or_insert((0, 0));
            entry.0 += n;
            entry.1 += spans;
        }
    }

    let mut names: Vec<&str> = vec![""; contigs];
    for chunk in chunks {
        names[chunk.tid as usize] = chunk.id;
    }
    let dropouts = crate::coverage::dropouts(&depth, &names, cfg.min_depth);

    // Counts per fold and class over the sites that do not look variant, and
    // the sites grouped by (fold, kind, class, count, ln depth in tenths).
    let mut folds = vec![[[Counts::default(); CELLS]; 2]; FOLDS];
    let mut groups: HashMap<(u8, u8, u8, u32, i16), u64> = HashMap::new();
    let min_raw = cfg.min_alt_count.clamp(1, 2) as u32;
    let long_reads = cfg.reads == ReadKind::Long;
    let mut candidates: Vec<Vec<Candidate>> = Vec::with_capacity(contigs);
    let mut beside: Vec<Vec<(u32, u32)>> = Vec::with_capacity(contigs);
    let total_bp: u64 = chunks.iter().map(|c| c.end - c.start).sum();
    let block_bp = block_size(total_bp);
    let run_model =
        long_reads.then(|| RunLengthModel::fit(std::mem::take(&mut runs), cfg.min_depth, block_bp));
    for tid in 0..contigs {
        let (seq, depth) = (sequences[tid], &depth[tid]);
        let mut at_site: HashMap<usize, Vec<(usize, usize, u32)>> = HashMap::new();
        let mut list = Vec::new();
        for (event, &(n, n_spanning)) in &events[tid] {
            let (kind, cell) = classify(event, seq);
            let site = at_site.entry(event.start).or_default();
            match site.iter_mut().find(|(k, c, _)| (*k, *c) == (kind, cell)) {
                Some(entry) => entry.2 += n,
                None => site.push((kind, cell, n)),
            }
            // The largest single allele decides whether the site looks variant.
            site.push((2, 0, n));
            let span_end = event.span_end(seq);
            let reads_spanning = spanning(
                &span_depth[tid],
                &ends[tid],
                event.start.saturating_sub(SPAN_FLANK),
                span_end + SPAN_FLANK,
            );
            let long_fraction = match (long_reads, event.bases().len()) {
                (false, _) => 0.0,
                (true, 1 | 2) => LONG_MIN_FRACTION_SMALL,
                (true, _) => LONG_MIN_FRACTION_LARGE,
            };
            // The share is of the reads that span the event: beside the end of an amplicon most
            // reads at the site stop short of it and can show neither it nor its absence.
            if n >= min_raw
                && f64::from(n_spanning) >= long_fraction * f64::from(reads_spanning.max(1))
            {
                let run = run_model
                    .as_ref()
                    .and_then(|m| m.evidence(tid as u32, event, seq));
                list.push(Candidate {
                    span_end,
                    event: event.clone(),
                    raw: n,
                    spanning: reads_spanning,
                    raw_spanning: n_spanning,
                    // In a run whose molecules mostly have another length, the kernel of that
                    // length explains this one.
                    shifted: run.is_some_and(|r| {
                        r.dominant.1 != 0
                            && r.dominant.0 >= SHIFT_DOMINANT_AF
                            && r.af * SHIFT_RATIO <= r.dominant.0
                    }),
                    run,
                    kind,
                    cell,
                });
            }
        }
        summary.distinct_alleles += events[tid].len() as u64;
        list.sort_by(|a, b| a.event.cmp(&b.event));
        if long_reads {
            flag_shifted(&mut list, seq, depth);
        }
        let mut stretches: Vec<(u32, u32)> = Vec::new();
        for c in &list {
            let reads = depth.get(c.event.start).copied().unwrap_or(0).max(1);
            if c.raw < BESIDE_MIN_READS || f64::from(c.raw) < BESIDE_MIN_FRACTION * f64::from(reads)
            {
                continue;
            }
            let lo = c.event.start.saturating_sub(BESIDE_REACH) as u32;
            let hi = (c.span_end + BESIDE_REACH) as u32;
            match stretches.last_mut() {
                Some(last) if lo <= last.1 => last.1 = last.1.max(hi),
                _ => stretches.push((lo, hi)),
            }
        }
        beside.push(stretches);
        summary.candidate_alleles += list.len() as u64;
        small_candidates += list.iter().filter(|c| c.event.bases().len() <= 2).count() as u64;
        candidates.push(list);
        for (p, &n) in depth.iter().enumerate() {
            if n == 0 || !is_acgt(seq[p]) {
                continue;
            }
            let seen = at_site.get(&p).map_or(&[][..], Vec::as_slice);
            let largest = seen
                .iter()
                .filter(|e| e.0 == 2)
                .map(|e| e.2)
                .max()
                .unwrap_or(0);
            if largest >= VARIANT_MIN_READS
                && f64::from(largest) >= VARIANT_MIN_FRACTION * f64::from(n)
            {
                summary.excluded_variant_sites += 1;
                variant_sites[tid].push(p);
                continue;
            }
            summary.training_sites += 1;
            let fold = fold_of(tid as u32, p as u64, block_bp);
            let ln_depth = (f64::from(n).ln() * 10.0).round() as i16;
            site_cells(seq, p, cfg.max_indel_len, |kind, cell| {
                let k = seen
                    .iter()
                    .find(|e| (e.0, e.1) == (kind, cell))
                    .map_or(0, |e| e.2);
                folds[fold][kind][cell].add(Counts {
                    observations: u64::from(n),
                    events: u64::from(k),
                    sites: 1,
                });
                let key = (
                    fold as u8,
                    kind as u8,
                    cell as u8,
                    grouped_count(k),
                    ln_depth,
                );
                *groups.entry(key).or_insert(0) += 1;
            });
        }
    }

    let fitted: Vec<(Table<f64>, Table<f64>)> = (0..FOLDS)
        .map(|f| rates(&pooled(&folds, Some(f))))
        .collect();
    // Sorted keys keep the floating-point sums independent of hash order.
    let mut keys: Vec<_> = groups.into_iter().collect();
    keys.sort_unstable();
    let mut stats: [[Vec<(u32, f64, u64)>; DISPERSION_CLASSES]; 2] = Default::default();
    let mut sites = [[0u64; DISPERSION_CLASSES]; 2];
    for ((fold, kind, cell, k, ln_depth), count) in keys {
        let (kind, cell) = (kind as usize, cell as usize);
        let mu = (f64::from(ln_depth) / 10.0).exp() * fitted[fold as usize].0[kind][cell];
        let class = dispersion_class(cell);
        stats[kind][class].push((k, mu, count));
        if mu >= 1e-3 {
            sites[kind][class] += count;
        }
    }
    let censoring = Censoring {
        cap: censor,
        contamination: CONTAMINATION,
    };
    let class_cap = |class: usize| {
        if matches!(class, 0 | 1 | 2 | 4 | 6) {
            f64::INFINITY
        } else {
            RUN_DISPERSION_MAX
        }
    };
    let mut phi = [[0.0; DISPERSION_CLASSES]; 2];
    for kind in 0..2 {
        // A class with too few sites borrows from its neighbour in the run-length order, or, for the
        // others, from the one-base class; when that class is itself short of sites, from all the
        // kind's sites together. The class cap applies to a borrowed value as to a fitted one.
        let pooled_sites: u64 = sites[kind].iter().sum();
        let pooled = if pooled_sites >= MIN_DISPERSION_SITES {
            estimate_dispersion_censored(stats[kind].iter().flatten().copied(), &censoring)
        } else {
            0.0
        };
        for class in 0..DISPERSION_CLASSES {
            let value = if sites[kind][class] >= MIN_DISPERSION_SITES {
                estimate_dispersion_censored(stats[kind][class].iter().copied(), &censoring)
            } else if (1..4).contains(&class) {
                phi[kind][class - 1]
            } else if class != 0 && sites[kind][0] >= MIN_DISPERSION_SITES {
                phi[kind][0]
            } else {
                pooled
            };
            phi[kind][class] = value.min(class_cap(class));
        }
    }

    let all = pooled(&folds, None);
    let (_, upper_all) = rates(&all);
    summary.insertion = kind_summary(&all[0], &upper_all[0]);
    summary.deletion = kind_summary(&all[1], &upper_all[1]);
    for (kind, target) in [&mut summary.insertion, &mut summary.deletion]
        .into_iter()
        .enumerate()
    {
        target.dispersion = phi[kind];
        target.dispersion_sites = sites[kind];
    }
    let max_short_span = candidates
        .iter()
        .map(|list| {
            list.iter()
                .filter(|c| c.event.bases().len() <= 3)
                .map(|c| c.span_end.saturating_sub(c.event.start))
                .max()
                .unwrap_or(0)
        })
        .collect();
    Ok(IndelModel {
        candidates,
        max_short_span,
        upper: fitted.into_iter().map(|(_, upper)| upper).collect(),
        phi,
        classified: None,
        variant_sites,
        common,
        beside,
        summary,
        tested_bases,
        small_candidates,
        dropouts,
        block_bp,
    })
}

#[cfg(test)]
pub(crate) mod tests_support {
    use super::*;

    pub(crate) fn candidate(event: Event, reference: &[u8]) -> Candidate {
        let (kind, cell) = classify(&event, reference);
        Candidate {
            span_end: event.span_end(reference),
            event,
            raw: 2,
            spanning: 2,
            raw_spanning: 2,
            shifted: false,
            run: None,
            kind,
            cell,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn event(start: usize, deleted: &[u8], inserted: &[u8]) -> Event {
        Event {
            start,
            deleted: deleted.to_vec(),
            inserted: inserted.to_vec(),
        }
    }

    /// Every class an event can be given is a class its site is counted in, so
    /// events and opportunities meet in the same cell.
    #[test]
    fn every_left_aligned_event_falls_in_a_class_its_site_offers() {
        let reference = b"GATTTTACACACGGCATGCATGCCCCCCCCCCCAGTTAGG";
        let mut checked = 0;
        for start in 0..reference.len() - 12 {
            let mut raw = Vec::new();
            for len in 1..=6 {
                raw.push(event(start, &reference[start..start + len], b""));
                raw.push(event(start, b"", &reference[start..start + len]));
                raw.push(event(start, b"", &b"ACGTAC"[..len]));
            }
            for e in raw {
                let Some(aligned) = left_aligned(&e, reference) else {
                    continue;
                };
                let class = classify(&aligned, reference);
                let mut offered = false;
                site_cells(reference, aligned.start, 50, |kind, cell| {
                    offered |= (kind, cell) == class;
                });
                assert!(offered, "{aligned:?} classed {class:?}");
                checked += 1;
            }
        }
        assert!(checked > 300);
        // One T of the run of four, a new base, a copied dinucleotide, a long deletion.
        assert_eq!(
            classify(&event(2, b"T", b""), reference),
            (1, 3 * RUN_BINS + 3)
        );
        assert_eq!(classify(&event(2, b"", b"C"), reference), (0, NOVEL));
        assert_eq!(classify(&event(6, b"", b"AC"), reference), (0, MULTI + 1));
        assert_eq!(
            classify(&event(13, b"GCATGCAT", b""), reference),
            (1, MULTI + 4)
        );
        assert_eq!(
            classify(&event(2, b"TT", b""), reference),
            (1, RUN_MULTI + 2)
        );
        assert_eq!(
            classify(&event(22, b"", b"CCCC"), reference),
            (0, RUN_MULTI + 7)
        );
        assert_eq!(classify(&event(1, b"", b"CC"), reference), (0, MULTI));
    }

    #[test]
    fn rates_follow_the_counts_and_stay_cautious_without_data() {
        let mut counts = [[Counts::default(); CELLS]; 2];
        let (_, empty) = rates(&counts);
        assert!((empty[0][0] - 0.01).abs() < 0.02 && empty[1][NOVEL] > 0.005);
        for count in &mut counts[1] {
            *count = Counts {
                observations: 10_000_000,
                events: 100,
                sites: 5_000,
            };
        }
        counts[1][5] = Counts {
            observations: 1_000_000,
            events: 5_000,
            sites: 500,
        };
        // Three deep sites of a class say little: its rate stays near its parent's.
        counts[1][RUN_MULTI + 6] = Counts {
            observations: 6_000,
            events: 0,
            sites: 3,
        };
        let (mean, upper) = rates(&counts);
        assert!((mean[1][5] - 0.005).abs() < 3e-4 && upper[1][5] > mean[1][5]);
        assert!(upper[1][0] < 2e-5 && upper[1][MULTI] < 2e-5);
        assert!(mean[1][RUN_MULTI + 6] > 5e-6 && mean[1][RUN_MULTI + 6] < 2e-5);
    }

    #[test]
    fn primer_near_indel_does_not_collapse_spanning_depth() {
        use rust_htslib::bam::{
            header::{Header, HeaderRecord},
            record::{Cigar, CigarString},
            Format, Writer,
        };

        let dir = std::env::temp_dir().join(format!(
            "minorcall_indel_span_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let ref_seq = b"ACGT".repeat(50);
        let bam_path = dir.join("reads.bam");
        let bed_path = dir.join("primers.bed");
        std::fs::write(&bed_path, "ctg\t120\t145\tR1\n").unwrap();

        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "ctg").push_tag(b"LN", ref_seq.len());
        header.push_record(&sq);
        {
            let mut writer = Writer::from_path(&bam_path, &header, Format::Bam).unwrap();
            let make_rec = |name: &str, seq: &[u8], cigar: CigarString| {
                let mut rec = bam::Record::new();
                rec.set(name.as_bytes(), Some(&cigar), seq, &vec![30u8; seq.len()]);
                rec.set_tid(0);
                rec.set_pos(0);
                rec.set_mapq(60);
                rec
            };
            let ref_135 = &ref_seq[..135];
            // 393 reference amplicon reads ending inside primer [120, 145).
            for i in 0..393usize {
                writer
                    .write(&make_rec(
                        &format!("r{i}"),
                        ref_135,
                        CigarString(vec![Cigar::Match(135)]),
                    ))
                    .unwrap();
            }
            // 2 reads (<1% of 400) carry a 3 bp insertion at pos0=115, 4 bp before the primer.
            let mut ins_115 = Vec::with_capacity(138);
            ins_115.extend_from_slice(&ref_seq[..116]);
            ins_115.extend_from_slice(b"ACA");
            ins_115.extend_from_slice(&ref_seq[116..135]);
            for i in 0..2usize {
                writer
                    .write(&make_rec(
                        &format!("rare{i}"),
                        &ins_115,
                        CigarString(vec![Cigar::Match(116), Cigar::Ins(3), Cigar::Match(19)]),
                    ))
                    .unwrap();
            }
            // 5 reads (1.23% >= 1% of 405) carry a non-repeating 3 bp insertion at pos0=115.
            let mut ins_115_real = Vec::with_capacity(138);
            ins_115_real.extend_from_slice(&ref_seq[..115]);
            ins_115_real.extend_from_slice(b"CCC");
            ins_115_real.extend_from_slice(&ref_seq[115..135]);
            for i in 0..5usize {
                writer
                    .write(&make_rec(
                        &format!("real{i}"),
                        &ins_115_real,
                        CigarString(vec![Cigar::Match(115), Cigar::Ins(3), Cigar::Match(20)]),
                    ))
                    .unwrap();
            }
            // 5 reads carry an insertion inside the primer [120, 145), still excluded.
            let mut ins_122 = Vec::with_capacity(138);
            ins_122.extend_from_slice(&ref_seq[..123]);
            ins_122.extend_from_slice(b"ACA");
            ins_122.extend_from_slice(&ref_seq[123..135]);
            for i in 0..5usize {
                writer
                    .write(&make_rec(
                        &format!("prm{i}"),
                        &ins_122,
                        CigarString(vec![Cigar::Match(123), Cigar::Ins(3), Cigar::Match(12)]),
                    ))
                    .unwrap();
            }
        }
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

        let refs = HashMap::from([("ctg".to_owned(), ref_seq.clone())]);
        let primers = Intervals::read(&bed_path, &refs).unwrap();
        let cfg = CallerConfig {
            reads: ReadKind::Long,
            min_baseq: 20,
            ..CallerConfig::default()
        };
        let chunks = vec![Chunk {
            id: "ctg",
            seq: &ref_seq,
            tid: 0,
            start: 0,
            end: ref_seq.len() as u64,
        }];
        let model = train(&bam_path, &chunks, None, &primers, &cfg, &DepthCap::default()).unwrap();
        let cands = model.candidates(0);
        assert!(
            cands.iter().all(|c| c.event.start != 116),
            "0.5% insertion near primer must stay below LONG_MIN_FRACTION_LARGE (got {} cands)",
            cands.len()
        );
        let kept = cands.iter().find(|c| c.event.start == 115);
        assert!(
            kept.is_some_and(|c| c.spanning >= 400),
            "1.25% insertion near primer should see full spanning depth"
        );
        assert!(
            cands.iter().all(|c| c.event.start != 123),
            "insertion inside primer end must remain excluded"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
