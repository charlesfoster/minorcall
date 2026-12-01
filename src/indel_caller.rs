//! Indel calling by comparing each read with the haplotypes an allele implies.
//!
//! A candidate allele is not judged from where the aligner happened to put a
//! gap. For each read near it, the bases running from a trusted aligned
//! position on one side, across the allele and the stretch of reference it can
//! slide over, are compared with the sequence the reference predicts and with
//! the sequence the allele predicts (alone, together with other candidate
//! alleles beside it, and in the combinations with its neighbours that the reads'
//! alignments show together). The read counts for whichever fits clearly better, so
//! equivalent gap placements, gaps written as mismatches or clipped off at a
//! read's end, and several alleles at one site are all counted the same way.
//! The allele's molecule count is then tested against the sample's own error
//! rate for that class of event ([`crate::indel_model`]).

use crate::artifact::{self, ReadEvidence};
use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::depth_cap::DepthCap;
use crate::error_model;
use crate::indel::{self, cigar_events, cigar_events_at, haplotype, left_aligned, mapping_error, Event};
use crate::indel_candidate::IndelCandidate;
use crate::indel_model::{Candidate, IndelModel, SPAN_FLANK};
use crate::read_identity::{molecule_key, KeyMap};
use crate::reference::{base_index, is_acgt};
use crate::site_test::{self, artifact_info, candidate_test, lperr_from_ln, statistical_filters};
use crate::summary::CallSummary;
use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read, Record};
use std::cell::RefCell;
use std::collections::hash_map::Entry;
use std::collections::HashMap;

/// Reference bases between the anchor and the allele's stretch.
const FLANK: usize = 5;
/// Reference bases compared beyond the allele's stretch.
const TAIL: usize = 12;
/// The anchor may sit this many bases further out when the nearest position is
/// not an aligned base of the read.
const ANCHOR_SLACK: usize = 3;
/// Aligned bases a read needs on the anchor's side for the anchor to be trusted.
const MIN_ANCHOR_BASES: usize = 8;
/// Phred-scaled cost by which one reading must beat the other.
const MARGIN: u32 = 20;
/// Cost of one mismatch is the base quality, at most this.
const MISMATCH_CAP: u8 = 30;
/// A read must show this many bases past the point where the allele's sequence
/// and the reference's first differ, whichever of the two it then fits, so
/// that the reads able to count for the allele and against it are the same
/// reads. The last few bases of a read (before a clipped primer, say) decide nothing.
const MIN_DECIDING_BASES: usize = 6;
/// Cost of each indel a reading supposes, when deciding that a read carries the
/// allele: an indel is a rarer explanation of a read than a mismatch. Without
/// it one real SNV near the end of a read fits a one-base insertion as well as
/// it fits the reference.
const INDEL_PRIOR: u32 = 45;
/// A read's far end may also be sequence that does not belong here at all (an
/// adapter, a chimera, what an aligner would clip): that reading costs this
/// much, plus [`RANDOM_BASE`] for every base it leaves unexplained, since a
/// base of such a tail fits anything one time in four. A short tail that fits
/// the allele is therefore weak evidence for it, and a long one strong.
const JUNK_PRIOR: u32 = 20;
const RANDOM_BASE: u32 = 6;
/// Other candidate alleles beside an allele considered together with it.
const MAX_NEIGHBOURS: usize = 4;
/// Alleles at or above this fraction are tested without the site-to-site
/// widening of the error tail. The widening protects the low-frequency range,
/// where hotspot errors look like variants; at 10% or more a real indel in a
/// long homopolymer otherwise needs about 17 times the class's mean error rate
/// to pass, which cost a third of the true indels at 10% or more in the HCMV
/// strain mixtures (docs/validation.md).
pub(crate) const INDEL_WIDENING_MAX_AF: f64 = 0.10;
/// Long reads: filter an indel `MESSY_LOCUS` when at least `messy_other_share`
/// (`PlatformTuning`) of covering molecules carry neither the reference nor this allele while
/// more than twice as many carry other alleles/haplotypes as carry this allele (preserving
/// variants at >= 1/3 AF).
#[inline]
pub(crate) fn is_messy_locus(
    reads: crate::config::ReadKind,
    messy_other_share: f64,
    depth: usize,
    count: usize,
    other_depth: usize,
) -> bool {
    let ref_depth = depth.saturating_sub(count + other_depth);
    let fixed_nonref = ref_depth * 50 < depth && count * 5 >= depth;
    reads == crate::config::ReadKind::Long
        && !fixed_nonref
        && other_depth as f64 >= messy_other_share * depth as f64
        && other_depth > 2 * count
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Shows {
    Reference,
    Allele,
    /// Fits neither: another allele, or several.
    Other,
    /// The two mates of a pair show different things.
    Discordant,
}

#[derive(Clone, Copy)]
struct Molecule {
    shows: Shows,
    reverse: bool,
    mapq: u8,
    /// Probability that a read counted for the allele fits it only through base errors.
    doubt: f32,
    /// Counted for the allele although its alignment does not show it.
    realigned: bool,
    evidence: ReadEvidence,
}

/// The sequence one combination of alleles predicts, read away from an anchor.
struct Hypothesis {
    carries: bool,
    /// Number of indels it supposes; none for the reference.
    indels: u32,
    bases: Vec<u8>,
    /// What a mismatch costs at most at each base, for each read base: less
    /// where the sample commonly shows that base (a real SNV on the molecule).
    caps: Vec<[u8; 4]>,
}

struct Locus<'a> {
    candidate: &'a Candidate,
    vcf: indel::VcfAlleles,
    /// Preferred anchor left of the allele, when the contig has room for one,
    /// the reference span the forward sequences cover, and those sequences.
    left: Option<usize>,
    forward_from: usize,
    forward_to: usize,
    forward: Vec<Hypothesis>,
    /// Index in those sequences where the reference's and the allele's first differ.
    forward_differs: usize,
    /// The same to the right; the backward sequences run leftwards from `backward_to - 1`.
    right: Option<usize>,
    backward_from: usize,
    backward_to: usize,
    backward: Vec<Hypothesis>,
    backward_differs: usize,
    /// A read bears on the locus only if it ends after `first` and starts at or before `last`.
    first: i64,
    last: i64,
    molecules: KeyMap<Molecule>,
    /// Reads that cover the locus but fit both readings about equally.
    undecided: u64,
    /// Stretch in which other candidate alleles are considered with this one.
    reach: (usize, usize),
    /// Candidates (indices into the contig's list) whose combinations the reads may carry: this
    /// allele first, then the common candidates in reach. Empty for an isolated allele.
    tracked: Vec<usize>,
    /// Combinations of `tracked` (as indices into it) that reads spanning `reach` show in their
    /// alignments, and how many such reads there are.
    combinations: HashMap<Vec<u8>, u32>,
    applied_combinations: Vec<Vec<usize>>,
    spanning: u32,
    /// The neighbours (indices) whose single readings are among the readings.
    near: Vec<usize>,
}

/// The sequence `events` (sorted, compatible) predict over `[lo, hi)`, read forwards from `lo`
/// or backwards from `hi`. Every sequence covers the same number of read bases, so their costs
/// compare: one with a deletion takes that many more reference bases.
fn reading(
    reference: &[u8],
    caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
    (lo, hi): (usize, usize),
    events: &[&Event],
    carries: bool,
    backward: bool,
) -> Hypothesis {
    let deleted: usize = events.iter().map(|e| e.deleted.len()).sum();
    let (mut bases, mut positions) = if backward {
        let (mut bases, mut positions) =
            haplotype(reference, lo.saturating_sub(deleted), hi, events);
        bases.reverse();
        positions.reverse();
        (bases, positions)
    } else {
        haplotype(reference, lo, (hi + deleted).min(reference.len()), events)
    };
    bases.truncate(hi - lo);
    positions.truncate(hi - lo);
    Hypothesis {
        carries,
        indels: events.len() as u32,
        bases,
        caps: caps(&positions),
    }
}

/// Add a reading unless one already spells the same sequence. A combination that spells what
/// a reading already there spells is explained by that reading; one that carries the allele
/// the same way may lower its prior.
fn add_reading(out: &mut Vec<Hypothesis>, h: Hypothesis) {
    match out.iter_mut().find(|o| o.bases == h.bases) {
        Some(o) if o.carries == h.carries => o.indels = o.indels.min(h.indels),
        Some(_) => (),
        None => out.push(h),
    }
}

fn hypotheses(
    reference: &[u8],
    caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
    (lo, hi): (usize, usize),
    allele: &Event,
    neighbours: &[&Event],
    backward: bool,
) -> Vec<Hypothesis> {
    let build = |events: &[&Event], carries: bool| {
        reading(reference, caps, (lo, hi), events, carries, backward)
    };
    let inside: Vec<&Event> = neighbours
        .iter()
        .copied()
        .filter(|other| other.start >= lo && other.end() <= hi)
        .collect();
    let mut out = vec![build(&[], false), build(&[allele], true)];
    out.extend(inside.iter().map(|&other| build(&[other], false)));
    // The allele together with a neighbour can spell what a single allele (or
    // the reference) spells: in a run, one base inserted and two deleted is
    // one base deleted. A read showing that is explained by the single allele
    // and says nothing for this one. Insertions and deletions whose lengths
    // cancel out spell a substitution block rather than an indel.
    let allele_net = allele.inserted.len() as i64 - allele.deleted.len() as i64;
    for &other in inside.iter().filter(|&&other| {
        allele.compatible(other)
            && allele_net + other.inserted.len() as i64 - other.deleted.len() as i64 != 0
    }) {
        let mut pair = [allele, other];
        pair.sort();
        let pair = build(&pair, true);
        if out.iter().all(|h| h.bases != pair.bases) {
            out.push(pair);
        }
    }
    out
}

/// A candidate common enough that the reads' combinations of it with its neighbours become
/// readings: carried by at least this share of the reads that span it.
const COMMON_SHARE: f64 = 0.02;
/// A combination of nearby candidates becomes a reading when at least this many reads, and
/// [`COMMON_SHARE`] of the reads spanning the stretch, show it together.
const COMBINATION_MIN_READS: u32 = 2;
/// Combinations taken per locus, the most frequent first.
const MAX_COMBINATIONS: usize = 8;
/// Aligned bases a read needs beyond the stretch on each side for its combination to count.
const COMBINATION_FLANK: usize = 20;
/// Candidates followed per locus for combinations (this allele included).
const MAX_TRACKED: usize = 8;

fn common(c: &Candidate) -> bool {
    c.raw >= COMBINATION_MIN_READS
        && f64::from(c.raw_spanning) >= COMMON_SHARE * f64::from(c.spanning.max(1))
}

impl<'a> Locus<'a> {
    fn new(
        reference: &[u8],
        index: usize,
        all: &'a [Candidate],
        caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
        avoid: &[usize],
    ) -> Option<Self> {
        let candidate = &all[index];
        let event = &candidate.event;
        let vcf = indel::vcf_alleles(event, reference)?;
        let (s, e, len) = (event.start, candidate.span_end, reference.len());
        let mut left = s.checked_sub(FLANK + 1);
        let mut right = Some(e + FLANK).filter(|&b| b < len);
        // No neighbour that reads carry together with the allele may lie where the anchor can
        // sit: a read carrying it would have its anchor moved onto it, past where the readings
        // begin. Common neighbours in general are not avoided: on R9.4.1 reads error indels at a
        // few percent lie near most alleles, and the longer comparison then fits fewer reads.
        for _ in 0..8 {
            let Some(a) = left else { break };
            let lo = a.saturating_sub(ANCHOR_SLACK);
            match avoid
                .iter()
                .map(|&i| &all[i])
                .find(|c| c.event.start <= a && c.span_end > lo)
            {
                Some(c) => left = c.event.start.checked_sub(1),
                None => break,
            }
        }
        for _ in 0..8 {
            let Some(b) = right else { break };
            let hi = b + ANCHOR_SLACK;
            match avoid
                .iter()
                .map(|&i| &all[i])
                .filter(|c| c.event.start <= hi && c.span_end >= b)
                .max_by_key(|c| c.span_end)
            {
                Some(c) => right = Some(c.span_end + 1).filter(|&b| b < len),
                None => break,
            }
        }
        let mut reach = (s.saturating_sub(TAIL), (e + TAIL).min(len));
        if let Some(a) = left {
            reach.0 = reach.0.min(a.saturating_sub(ANCHOR_SLACK));
        }
        if let Some(b) = right {
            reach.1 = reach.1.max((b + ANCHOR_SLACK + 1).min(len));
        }
        let from = all.partition_point(|c| c.event.start < reach.0);
        let in_reach: Vec<usize> = (from..all.len())
            .take_while(|&i| all[i].event.start <= reach.1)
            .filter(|&i| i != index && all[i].raw > 0 && all[i].event.end() <= reach.1)
            .collect();
        let mut near: Vec<usize> = in_reach.clone();
        near.sort_by(|&a, &b| {
            all[b]
                .raw
                .cmp(&all[a].raw)
                .then_with(|| all[a].event.cmp(&all[b].event))
        });
        near.truncate(MAX_NEIGHBOURS);
        let neighbours: Vec<&Event> = near.iter().map(|&i| &all[i].event).collect();
        // The common neighbours whose combinations with the allele the reads are asked about;
        // none for an isolated allele, which keeps the single-allele readings only.
        let mut others: Vec<usize> = in_reach.into_iter().filter(|&i| common(&all[i])).collect();
        others.sort_by(|&a, &b| all[b].raw.cmp(&all[a].raw).then(a.cmp(&b)));
        others.truncate(MAX_TRACKED - 1);
        let tracked = if others.is_empty() {
            Vec::new()
        } else {
            std::iter::once(index).chain(others).collect()
        };
        // Sequences start one base inside the outermost anchor position, so
        // every allowed anchor has the bases beyond it. For a multi-base
        // insertion, extend the far end by its extra bases (`len - 1`) so the
        // reading still covers reference sequence past the inserted bases
        // instead of truncating inside them.
        let extra_ins = event.inserted.len().saturating_sub(1);
        let forward_from = left.map_or(0, |a| a.saturating_sub(ANCHOR_SLACK) + 1);
        let forward_to = (reach.1 + extra_ins).min(len);
        let backward_from = reach.0.saturating_sub(extra_ins);
        let backward_to = right.map_or(len, |b| (b + ANCHOR_SLACK).min(len - 1));
        // An allele between the allowed anchor positions would shift the anchor itself.
        let ahead: Vec<&Event> = neighbours
            .iter()
            .copied()
            .filter(|n| left.is_some_and(|a| n.start > a))
            .collect();
        let behind: Vec<&Event> = neighbours
            .iter()
            .copied()
            .filter(|n| right.is_some_and(|b| n.end() < b))
            .collect();
        let forward = hypotheses(
            reference,
            caps,
            (forward_from, forward_to),
            event,
            &ahead,
            false,
        );
        let backward = hypotheses(
            reference,
            caps,
            (backward_from, backward_to),
            event,
            &behind,
            true,
        );
        // The first two sequences are the reference's and the allele's.
        let differs = |h: &[Hypothesis]| {
            let (r, a) = (&h[0].bases, &h[1].bases);
            r.iter().zip(a).take_while(|(x, y)| x == y).count()
        };
        Some(Self {
            candidate,
            vcf,
            left,
            forward_from,
            forward_to,
            forward_differs: differs(&forward),
            forward,
            right,
            backward_from,
            backward_to,
            backward_differs: differs(&backward),
            backward,
            first: left.map_or(-1, |a| a as i64 - ANCHOR_SLACK as i64),
            last: right.map_or(len as i64, |b| (b + ANCHOR_SLACK) as i64),
            molecules: KeyMap::default(),
            undecided: 0,
            reach,
            tracked,
            combinations: HashMap::new(),
            applied_combinations: Vec::new(),
            spanning: 0,
            near,
        })
    }

    /// The combinations of this allele with its neighbours that the reads showed often enough,
    /// as sorted candidate indices, fewest events first.
    fn chosen_combinations(&mut self, all: &[Candidate]) -> Vec<Vec<usize>> {
        let counts = std::mem::take(&mut self.combinations);
        let need =
            COMBINATION_MIN_READS.max((COMMON_SHARE * f64::from(self.spanning)).ceil() as u32);
        let mut chosen: Vec<(Vec<u8>, u32)> = counts
            .into_iter()
            .filter(|(combo, n)| *n >= need && combo.len() >= 2 && combo[0] == 0)
            .collect();
        chosen.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        chosen.truncate(MAX_COMBINATIONS);
        chosen.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then(b.1.cmp(&a.1)));
        chosen
            .into_iter()
            .map(|(combo, _)| {
                let mut ids: Vec<usize> = combo.iter().map(|&k| self.tracked[k as usize]).collect();
                ids.sort_by(|&x, &y| all[x].event.cmp(&all[y].event));
                ids
            })
            .filter(|ids| {
                ids.windows(2)
                    .all(|w| all[w[0]].event.compatible(&all[w[1]].event))
            })
            // Insertions and deletions that add up to no change of length spell a block of
            // substitutions, which an aligner may write with gaps (HCMV strain differences:
            // five substitutions written as a 3-base insertion and a 3-base deletion); counted
            // through them, both indels passed where the substitutions are the one haplotype.
            .filter(|ids| {
                ids.iter()
                    .map(|&i| {
                        all[i].event.inserted.len() as i64 - all[i].event.deleted.len() as i64
                    })
                    .sum::<i64>()
                    != 0
            })
            .collect()
    }

    /// The readings a combination (carrying the allele) gives, forwards and backwards.
    fn combination_readings(
        &self,
        reference: &[u8],
        all: &[Candidate],
        caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
        combo: &[usize],
    ) -> (Option<Hypothesis>, Option<Hypothesis>) {
        let events: Vec<&Event> = combo.iter().map(|&i| &all[i].event).collect();
        let forward = self.left.map(|a| {
            let ahead: Vec<&Event> = events.iter().copied().filter(|n| n.start > a).collect();
            let range = (self.forward_from, self.forward_to);
            reading(reference, caps, range, &ahead, true, false)
        });
        let backward = self.right.map(|b| {
            let behind: Vec<&Event> = events
                .iter()
                .copied()
                .filter(|n| n.end() < b && n.start >= self.reach.0)
                .collect();
            let range = (self.backward_from, self.backward_to);
            reading(reference, caps, range, &behind, true, true)
        });
        (forward, backward)
    }

    /// Whether a combination spells what a reading without the allele spells, give or take one
    /// base: it is then that reading with a slip (on long reads, a dominant deletion written as
    /// two deletions around a homopolymer run that lost a base), not evidence for this allele.
    fn slipped(
        &self,
        reference: &[u8],
        all: &[Candidate],
        caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
        combo: &[usize],
    ) -> bool {
        let (forward, backward) = self.combination_readings(reference, all, caps, combo);
        let close = |h: &Option<Hypothesis>, o: &Option<Hypothesis>| match (h, o) {
            (Some(h), Some(o)) => within_one_slip(&o.bases, &h.bases),
            _ => false,
        };
        // The reference, and each neighbour reading that is not part of the combination (a
        // combination is always one indel from the same combination without one of its events).
        std::iter::once(&[][..])
            .chain(
                self.near
                    .iter()
                    .filter(|i| !combo.contains(i))
                    .map(std::slice::from_ref),
            )
            .any(|other| {
                let (f, b) = self.combination_readings(reference, all, caps, other);
                close(&forward, &f) || close(&backward, &b)
            })
    }

    /// Add combinations (each carrying the allele) as readings. Each costs one supposed indel,
    /// since a haplotype that many reads carry is no rarer an explanation of a read than one
    /// indel; charged per indel, three deletions within twenty bases would lose to a junk tail.
    /// Combinations without the allele are not added: on R9.4.1 reads, error indels a few bases
    /// apart co-occur at a few percent, and reads fitting such a pair best were then counted as
    /// showing another allele rather than the reference.
    fn add_combinations(
        &mut self,
        reference: &[u8],
        all: &[Candidate],
        caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
        combinations: &[Vec<usize>],
    ) {
        for combo in combinations {
            let (forward, backward) = self.combination_readings(reference, all, caps, combo);
            if let Some(h) = forward {
                add_reading(&mut self.forward, Hypothesis { indels: 1, ..h });
            }
            if let Some(h) = backward {
                add_reading(&mut self.backward, Hypothesis { indels: 1, ..h });
            }
        }
    }
}

/// Whether two sequences of the same length are equal, or equal once one base is taken out of
/// either (the sequence then runs one base further).
fn within_one_slip(a: &[u8], b: &[u8]) -> bool {
    if a == b {
        return true;
    }
    let n = a.len().min(b.len());
    let same = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    if same >= n {
        return true;
    }
    let tail = n - 1;
    same < tail && (a[same + 1..n] == b[same..tail] || b[same + 1..n] == a[same..tail])
}

/// One read, decoded once for all the loci it bears on.
struct ReadView {
    /// Aligned blocks: reference start, query start, length.
    blocks: Vec<(usize, usize, usize)>,
    bases: Vec<u8>,
    qualities: Vec<u8>,
    /// Query range of the aligned bases (inside any soft clips).
    aligned: (usize, usize),
    /// Query range of the bases a comparison may use: the whole read, less clipped bases that
    /// are not this stretch of the template (any clip of a long read; the clip where a split
    /// read leaves this alignment).
    usable: (usize, usize),
    /// Long reads: the reference stretch the aligned bases cover, which must contain an allele's
    /// stretch with [`SPAN_FLANK`] bases either side for the read to count there.
    spans: Option<(usize, usize)>,
    events: Option<Vec<Event>>,
    /// Reference comparisons at the same aligned anchor are shared by many
    /// alternate hypotheses. Prefix sums preserve their exact costs when the
    /// available comparison length differs between alleles.
    reference_scores: Option<ReferenceScoreCache>,
}

type ReferenceScoreCache = RefCell<HashMap<(bool, usize, usize), ReferenceScores>>;

struct ReferenceScores {
    prefix: Vec<(u32, u32)>,
}

impl ReadView {
    fn new(record: &Record, long_reads: bool) -> Self {
        let mut blocks = Vec::new();
        let (mut ref_pos, mut query_pos) = (record.pos().max(0) as usize, 0usize);
        let mut aligned = (usize::MAX, 0);
        for &op in record.raw_cigar() {
            let len = (op >> 4) as usize;
            match op & 0xf {
                0 | 7 | 8 => {
                    blocks.push((ref_pos, query_pos, len));
                    aligned = (aligned.0.min(query_pos), query_pos + len);
                    ref_pos += len;
                    query_pos += len;
                }
                1 | 4 => query_pos += len,
                2 | 3 => ref_pos += len,
                _ => (),
            }
        }
        let mut bases = record.seq().as_bytes();
        bases.make_ascii_uppercase();
        let mut usable = (0, bases.len());
        if aligned.0 <= aligned.1 {
            if long_reads {
                let (j_lo, j_hi) = crate::bam_io::junction_bounds(record);
                usable.0 = aligned.0.max(j_lo).min(aligned.1);
                usable.1 = aligned.1.min(j_hi).max(usable.0);
            } else {
                let junction = crate::bam_io::junction_test(record);
                if aligned.0 > 0 && junction(0) {
                    usable.0 = aligned.0;
                }
                if aligned.1 < bases.len() && junction(bases.len() - 1) {
                    usable.1 = aligned.1;
                }
            }
        }
        let spans = long_reads.then(|| {
            let first = blocks.first().map_or(0, |b| b.0);
            (first, blocks.last().map_or(first, |b| b.0 + b.2))
        });
        Self {
            blocks,
            bases,
            qualities: record.qual().to_vec(),
            aligned,
            usable,
            spans,
            events: None,
            reference_scores: None,
        }
    }

    /// Query index of the base aligned to reference position `p`.
    fn query_at(&self, p: usize) -> Option<usize> {
        self.blocks
            .iter()
            .find(|&&(r, _, len)| p >= r && p < r + len)
            .map(|&(r, q, _)| q + (p - r))
    }

    fn mismatch(&self, query: usize, expected: u8, caps: &[u8; 4]) -> u32 {
        let base = self.bases[query];
        if base == expected || base == b'N' || expected == b'N' {
            0
        } else {
            u32::from(self.qualities[query].min(caps[base_index(base)]))
        }
    }

    fn reference_cost(
        &self,
        anchor: (bool, usize, usize),
        expected: &[u8],
        caps: &[[u8; 4]],
        pre_end: usize,
    ) -> (u32, u32, u32) {
        let (forward, _, query) = anchor;
        let at = |i: usize| {
            let q = if forward {
                query + 1 + i
            } else {
                query - 1 - i
            };
            self.mismatch(q, expected[i], &caps[i])
        };
        if let Some(cache) = &self.reference_scores {
            // Zero-indel hypotheses use the same reference bases and
            // position-specific mismatch caps at a shared aligned anchor.
            let mut cache = cache.borrow_mut();
            let scores = cache.entry(anchor).or_insert_with(|| ReferenceScores {
                prefix: vec![(0, 0)],
            });
            for i in scores.prefix.len() - 1..expected.len() {
                let (matched, junk) = scores.prefix[i];
                let matched = matched + at(i);
                scores
                    .prefix
                    .push((matched, matched.min(junk + RANDOM_BASE)));
            }
            let (matched, junk) = scores.prefix[expected.len()];
            (matched, junk, scores.prefix[pre_end].0)
        } else {
            let (mut matched, mut junk, mut before) = (0, 0, 0);
            for i in 0..expected.len() {
                matched += at(i);
                junk = matched.min(junk + RANDOM_BASE);
                if i + 1 == pre_end {
                    before = matched;
                }
            }
            (matched, junk, before)
        }
    }
}

struct Verdict {
    shows: Shows,
    doubt: f32,
    /// Query index of the anchor base.
    anchor: usize,
    forward: bool,
    compared: usize,
    with: u32,
    with_prior: u32,
    without: u32,
    without_prior: u32,
}

/// What a read shows at a locus, or `None` when it has no trusted anchor or
/// fits the allele and its absence about equally.
fn classify(read: &ReadView, locus: &Locus, undecided: &mut u64) -> Option<Verdict> {
    // A long read is counted where it spans the allele, as for the candidate gate: the last bases
    // of an amplicon read are its primer, which shows the reference whatever the template, and a
    // split read ends at the join with the next molecule.
    if let Some((first, end)) = read.spans {
        let c = locus.candidate;
        if first + SPAN_FLANK > c.event.start || end < c.span_end + SPAN_FLANK {
            *undecided += 1;
            return None;
        }
    }
    let anchor = |target: Option<usize>, outward: i64| {
        let target = target?;
        (0..=ANCHOR_SLACK as i64)
            .filter_map(|step| usize::try_from(target as i64 + outward * step).ok())
            .find_map(|p| read.query_at(p).map(|q| (p, q)))
    };
    let left =
        anchor(locus.left, -1).filter(|&(_, q)| q + 1 >= read.aligned.0.max(read.usable.0) + MIN_ANCHOR_BASES);
    let right =
        anchor(locus.right, 1).filter(|&(_, q)| read.aligned.1.min(read.usable.1) >= q + MIN_ANCHOR_BASES);
    enum DirOutcome {
        Decided(Verdict),
        NothingFits(Option<Verdict>),
        Undecided,
        Unavailable,
    }
    let score = |forward: bool, anchor_pair: Option<(usize, usize)>| -> DirOutcome {
        let Some((p, anchor_q)) = anchor_pair else {
            return DirOutcome::Unavailable;
        };
        let (hypotheses, differs, offset, available) = if forward {
            (
                &locus.forward,
                locus.forward_differs,
                p + 1 - locus.forward_from,
                read.usable.1.saturating_sub(anchor_q + 1),
            )
        } else {
            (
                &locus.backward,
                locus.backward_differs,
                locus.backward_to - p,
                anchor_q.saturating_sub(read.usable.0),
            )
        };
        let Some(shortest) = hypotheses
            .iter()
            .map(|h| h.bases.len())
            .min()
            .and_then(|m| m.checked_sub(offset))
        else {
            return DirOutcome::Unavailable;
        };
        let Some(longest) = hypotheses.iter().map(|h| h.bases.len()).max() else {
            return DirOutcome::Unavailable;
        };
        let longest = longest - offset;
        let n = available.min(shortest);
        if offset + n < differs + MIN_DECIDING_BASES {
            return DirOutcome::Undecided;
        }
        let extra_ins = locus.candidate.event.inserted.len().saturating_sub(1);
        let pre_end = differs.saturating_sub(offset).min(n);
        let post_len = (offset + n).saturating_sub(differs + extra_ins);
        // Lowest cost with and without the allele: from mismatches alone, and with
        // the cost of the indels each reading supposes.
        let (mut with, mut without, mut without_is_reference) = (u32::MAX, u32::MAX, false);
        let (mut with_prior, mut without_prior) = (u32::MAX, u32::MAX);
        for h in hypotheses {
            let (expected, caps) = (&h.bases[offset..offset + n], &h.caps[offset..offset + n]);
            let at = |i: usize| {
                let query = if forward {
                    anchor_q + 1 + i
                } else {
                    anchor_q - 1 - i
                };
                read.mismatch(query, expected[i], &caps[i])
            };
            let cost: u32 = if h.indels == 0 {
                // The reference up to some base, then junk: the cheapest such split.
                // For a multi-base insertion, a chimera or adapter break at `differs` can
                // match the candidate's own inserted bases, so do not charge junk for those
                // extra inserted bases; the bases past the insertion must prove the read
                // returns to the reference.
                let (matched, mut junk, before) =
                    read.reference_cost((forward, p, anchor_q), expected, caps, pre_end);
                if extra_ins > 0 {
                    junk = junk.min(before + RANDOM_BASE * post_len as u32);
                }
                without_prior = without_prior.min(JUNK_PRIOR + junk);
                matched
            } else {
                (0..n).map(at).sum()
            };
            let supposed = cost + INDEL_PRIOR * h.indels;
            if h.carries {
                with = with.min(cost);
                with_prior = with_prior.min(supposed);
            } else {
                without_prior = without_prior.min(supposed);
                if cost < without {
                    without = cost;
                    without_is_reference = h.indels == 0;
                }
            }
        }
        let verdict = |shows, doubt| Verdict {
            shows,
            doubt,
            anchor: anchor_q,
            forward,
            compared: n,
            with,
            with_prior,
            without,
            without_prior,
        };
        if with.min(without) > u32::from(MISMATCH_CAP) * (2 + n as u32 / 25) {
            // Nothing fits. A read that reaches across the whole comparison shows something else.
            return DirOutcome::NothingFits((available >= longest).then(|| verdict(Shows::Other, 0.0)));
        }
        if without_prior >= with_prior + MARGIN {
            DirOutcome::Decided(verdict(
                Shows::Allele,
                10f32.powf(-((without_prior - with_prior) as f32) / 10.0),
            ))
        } else if with >= without + MARGIN {
            let shows = if without_is_reference {
                Shows::Reference
            } else {
                Shows::Other
            };
            DirOutcome::Decided(verdict(shows, 0.0))
        } else {
            DirOutcome::Undecided
        }
    };
    // The side with more of the read behind it is tried first; if a sequencing error in the far
    // tail leaves that direction unable to fit, try the opposite anchor before giving up.
    let forward = match (left, right) {
        (Some((_, ql)), Some((_, qr))) => ql + 1 - read.aligned.0 >= read.aligned.1 - qr,
        (Some(_), None) => true,
        (None, Some(_)) => false,
        (None, None) => return None,
    };
    let (first_anchor, second_anchor) = if forward { (left, right) } else { (right, left) };
    match score(forward, first_anchor) {
        DirOutcome::Decided(v) => Some(v),
        DirOutcome::NothingFits(fallback) => match score(!forward, second_anchor) {
            DirOutcome::Decided(v) => Some(v),
            _ => fallback,
        },
        DirOutcome::Undecided => match score(!forward, second_anchor) {
            DirOutcome::Decided(v) => Some(v),
            _ => {
                *undecided += 1;
                None
            }
        },
        DirOutcome::Unavailable => match score(!forward, second_anchor) {
            DirOutcome::Decided(v) => Some(v),
            DirOutcome::NothingFits(v) => v,
            DirOutcome::Undecided => {
                *undecided += 1;
                None
            }
            DirOutcome::Unavailable => None,
        },
    }
}

/// Cost (mismatch sum, indel count) of a read's own CIGAR alignment over the same `n` query bases
/// compared in [`classify`], when the read is aligned across them with at least one indel.
/// Used to prevent a realigned read whose own alignment shows a different indel (or multiple
/// independent slips) from being stolen by a nearby candidate that leaves mismatches in the read.
fn own_cigar_cost(
    read: &ReadView,
    locus: &Locus,
    reference: &[u8],
    forward: bool,
    anchor_q: usize,
    n: usize,
) -> Option<(u32, u32)> {
    let (q_lo, q_hi) = if forward {
        (anchor_q + 1, anchor_q + 1 + n)
    } else {
        (anchor_q.checked_sub(n)?, anchor_q)
    };
    let (gap_lo, gap_hi) = (q_lo.min(anchor_q), q_hi.max(anchor_q + 1));
    if read.aligned.0 > gap_lo || read.aligned.1 < gap_hi {
        return None;
    }
    let default_cap = [MISMATCH_CAP; 4];
    let mut cost = 0u32;
    let mut indels = 0u32;
    let mut only_same_ins = false;
    let cand = locus.candidate;
    let cand_ins_len = cand.event.inserted.len();
    let mut prev: Option<(usize, usize, usize)> = None;
    for &(r, qb, len) in &read.blocks {
        if qb >= gap_hi {
            break;
        }
        if qb + len <= gap_lo {
            continue;
        }
        if let Some((r0, q0, len0)) = prev {
            let has_del = r > r0 + len0 && q0 + len0 > gap_lo && q0 + len0 < gap_hi;
            let has_ins = qb > q0 + len0 && q0 + len0 < q_hi && qb > q_lo;
            let added = u32::from(has_del) + u32::from(has_ins);
            if added > 0 {
                // A single insertion of the same length at the candidate's own locus is the
                // candidate with base-call error(s) inside its inserted bases, not a separate
                // competing indel (true multi-allelic insertions at one site are already in
                // `Locus` neighbours).
                only_same_ins = indels == 0
                    && added == 1
                    && has_ins
                    && !has_del
                    && cand_ins_len >= 2
                    && qb - (q0 + len0) == cand_ins_len
                    && r >= cand.event.start
                    && r <= cand.span_end;
                indels += added;
            }
        }
        prev = Some((r, qb, len));
        let s = qb.max(q_lo);
        let e = (qb + len).min(q_hi);
        for q in s..e {
            let rp = r + (q - qb);
            if rp >= reference.len() {
                return None;
            }
            let cap = if forward {
                rp.checked_sub(locus.forward_from)
                    .and_then(|idx| locus.forward[0].caps.get(idx))
                    .unwrap_or(&default_cap)
            } else {
                locus
                    .backward_to
                    .checked_sub(rp + 1)
                    .and_then(|idx| locus.backward[0].caps.get(idx))
                    .unwrap_or(&default_cap)
            };
            cost += read.mismatch(q, reference[rp], cap);
        }
    }
    (indels > 0 && !only_same_ins).then_some((cost, indels))
}

fn homopolymer_run(seq: &[u8], start: usize) -> (u8, usize) {
    let Some(&first) = seq.get(start) else {
        return (b'N', 0);
    };
    let base = first.to_ascii_uppercase();
    let len = seq[start..]
        .iter()
        .take_while(|b| b.to_ascii_uppercase() == base)
        .count();
    (base, len)
}

/// Whether the whole REF allele lies on callable A/C/G/T bases of the target.
fn within_callable(ctx: &ChunkContext, start: usize, len: usize) -> bool {
    let seq = ctx.chunk.seq;
    let end = start + len;
    end <= seq.len()
        && (start..end).all(|p| {
            is_acgt(seq[p])
                && ctx
                    .targets
                    .is_none_or(|t| t.contains(ctx.chunk.id, p as u64))
        })
}

/// A tested allele, the neighbour-indel combinations applied in its evaluation, and
/// (when control/linkage checks may want them) which molecules carry it.
pub(crate) type Tested = (IndelCandidate, Vec<Vec<usize>>, Option<KeyMap<Shows>>);

/// Test one allele on the molecules gathered for it.
fn judge(
    ctx: &ChunkContext,
    model: &IndelModel,
    locus: &mut Locus,
    summary: &mut CallSummary,
) -> Result<Option<Tested>> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let candidate = locus.candidate;
    let gathered = std::mem::take(&mut locus.molecules);
    let discordant = gathered
        .values()
        .filter(|m| m.shows == Shows::Discordant)
        .count() as u64;
    summary.indel_discordant_molecules += discordant;
    let molecules: Vec<&Molecule> = gathered
        .values()
        .filter(|m| m.shows != Shows::Discordant)
        .collect();
    let support: Vec<&Molecule> = molecules
        .iter()
        .copied()
        .filter(|m| m.shows == Shows::Allele)
        .collect();
    let (depth, count) = (molecules.len(), support.len());
    if count == 0 {
        return Ok(None);
    }
    summary.indel_usable_observations += depth as u64;
    let ref_depth = molecules
        .iter()
        .filter(|m| m.shows == Shows::Reference)
        .count();
    let forward = support.iter().filter(|m| !m.reverse).count();
    let reverse = count - forward;
    let mut strands = artifact::StrandTable::default();
    for m in &molecules {
        strands.add(m.evidence.stratum, m.reverse, m.shows == Shows::Allele);
    }
    let strand = strands.test();
    let (strand_p, sor) = (strand.p, strand.sor);
    // Any molecule may show the allele through an indel error of its class or
    // by being mapped here wrongly; one counted for it may also only seem to fit.
    let rate = model.rate(chunk.tid, candidate);
    let probs: Vec<f64> = molecules
        .iter()
        .map(|m| {
            let keep = (1.0 - rate) * (1.0 - mapping_error(m.mapq));
            1.0 - keep * (1.0 - f64::from(m.doubt))
        })
        .collect();
    let phi = if count as f64 >= INDEL_WIDENING_MAX_AF * depth as f64 {
        0.0
    } else {
        model.phi(chunk.tid, candidate)
    };
    let (p, method, ln_p) = candidate_test(&probs, count);
    // Site-to-site variation of the error rate widens the tail, and the reported score with it.
    let total = probs.iter().sum::<f64>();
    let (p, ln_p) = error_model::widen_scored_tail(p, ln_p, count, total, total, phi);
    summary.indel_pvalues.push(p);
    let lperr = lperr_from_ln(ln_p, p);
    let corrected = (p * ctx.indel_tests as f64).min(1.0);
    // As for SNVs: a majority allele leaves too few reference molecules to tell what strand split
    // to expect (a handful of reference errors is often one-stranded); keep testing short reads
    // whose own alt split disagrees with the site's overall strand balance.
    let test_p = if count > depth - count
        && (cfg.reads == crate::config::ReadKind::Long || strand.site_balance >= 0.1)
    {
        1.0
    } else {
        strand_p
    };
    let mut filters = statistical_filters(cfg, depth, count, method, corrected, test_p, sor);
    // Long reads: molecules that lean heavily to one strand relative to the site's reads are a
    // systematic error of the pore.
    if cfg.reads == crate::config::ReadKind::Long
        && !filters.contains(&"STRAND_BIAS")
        && site_test::long_strand_bias(&strand, test_p, cfg.artifact.sor_max, &cfg.tuning)
    {
        filters.push("STRAND_BIAS");
    }
    let other_depth = depth - ref_depth - count;
    if is_messy_locus(cfg.reads, cfg.tuning.messy_other_share, depth, count, other_depth) {
        filters.push("MESSY_LOCUS");
    }
    let pos0 = locus.vcf.pos as u64 - 1;
    let artifact_info = artifact_info(summary, sor, &filters, || {
        let alt: Vec<_> = support.iter().map(|m| &m.evidence).collect();
        let pool: Vec<_> = molecules
            .iter()
            .filter(|m| m.shows != Shows::Allele)
            .map(|m| &m.evidence)
            .collect();
        artifact::assess(chunk.id, pos0, &locus.vcf.alternate, &alt, &pool).info()
    });
    let realigned = support.iter().filter(|m| m.realigned).count();
    summary.indel_realigned_support += realigned as u64;
    let tested = IndelCandidate {
        pos: locus.vcf.pos as u64,
        reference: String::from_utf8(locus.vcf.reference.clone()).context("non-ASCII indel REF")?,
        alternate: String::from_utf8(locus.vcf.alternate.clone()).context("non-ASCII indel ALT")?,
        kind: if candidate.event.is_insertion() {
            "INS"
        } else {
            "DEL"
        },
        hrun: homopolymer_run(chunk.seq, pos0 as usize + 1),
        genotype: site_test::genotype(cfg, count, depth),
        depth,
        ref_depth,
        count,
        other_depth,
        forward,
        reverse,
        p,
        corrected,
        lperr,
        method,
        strand_p,
        error_q: -10.0 * rate.log10(),
        null_sites: model.classified_sites(chunk.tid, candidate),
        mean_mapping_q: support.iter().map(|m| f64::from(m.mapq)).sum::<f64>() / count as f64,
        realigned,
        undecided: locus.undecided + discordant,
        event: candidate.event.clone(),
        shifted: candidate.shifted,
        run: candidate.run,
        control: None,
        filters,
        artifact_info,
        link: None,
        haplotype_link: None,
    };
    // Long reads: a small indel that may be held for a control, or an indel stopped only by the
    // error test, may pass by haplotype linkage instead.
    let may_be_held = cfg.reads == crate::config::ReadKind::Long
        && tested.filters.is_empty()
        && (tested.event.bases().len() <= 2 || tested.run.is_some());
    let wanted = crate::linkage::linkage_eligible(cfg, &tested)
        || may_be_held
        || crate::linkage::haplotype_linkage_eligible(cfg, &tested);
    let carriers = (cfg.linkage_rescue && wanted).then(|| {
        gathered
            .iter()
            .filter(|(_, m)| m.shows != Shows::Discordant)
            .map(|(&key, m)| (key, m.shows))
            .collect()
    });
    let applied_combinations = if cfg.controls.is_empty() {
        Vec::new()
    } else {
        std::mem::take(&mut locus.applied_combinations)
    };
    Ok(Some((tested, applied_combinations, carriers)))
}

/// Exclusive reference end of an alignment, from the raw CIGAR.
fn reference_end(record: &Record) -> i64 {
    record.pos()
        + record
            .raw_cigar()
            .iter()
            .map(|&op| match op & 0xf {
                0 | 2 | 3 | 7 | 8 => i64::from(op >> 4),
                _ => 0,
            })
            .sum::<i64>()
}

/// Read `bam` across `loci` (sorted by start) and gather, for each, what every
/// molecule shows. `done` is given each locus once the reads have moved past it.
fn gather(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    cap: Option<&DepthCap>,
    loci: &mut [Locus],
    mut done: impl FnMut(usize, &mut Locus) -> Result<()>,
) -> Result<()> {
    let chunk = ctx.chunk;
    gather_with(
        bam,
        ctx,
        cap,
        loci,
        &mut (),
        |_, _, locus, key, verdict, record, realigned| {
            let molecule = Molecule {
                shows: verdict.shows,
                reverse: record.is_reverse(),
                mapq: record.mapq(),
                doubt: verdict.doubt,
                realigned,
                evidence: ReadEvidence::from_record(
                    record,
                    verdict.anchor,
                    ctx.primers.of_contig(chunk.id),
                ),
            };
            match locus.molecules.entry(key) {
                Entry::Vacant(slot) => {
                    slot.insert(molecule);
                }
                Entry::Occupied(mut slot) => {
                    let old = slot.get_mut();
                    let realigned = old.realigned && molecule.realigned;
                    if old.shows != molecule.shows {
                        old.shows = Shows::Discordant;
                    } else if (molecule.mapq, old.doubt) > (old.mapq, molecule.doubt) {
                        // Mates that agree count once, through the better mate.
                        *old = molecule;
                    }
                    old.realigned = realigned;
                }
            }
        },
        |_, i, locus| done(i, locus),
    )
}

fn gather_with<S>(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    cap: Option<&DepthCap>,
    loci: &mut [Locus],
    state: &mut S,
    mut observe: impl FnMut(&mut S, usize, &mut Locus, u128, Verdict, &Record, bool),
    mut done: impl FnMut(&mut S, usize, &mut Locus) -> Result<()>,
) -> Result<()> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let (Some(lo), Some(hi)) = (
        loci.iter().map(|l| l.first).min(),
        loci.iter().map(|l| l.last).max(),
    ) else {
        return Ok(());
    };
    bam.fetch((chunk.tid, lo.max(0), (hi + 1).min(chunk.seq.len() as i64)))
        .with_context(|| format!("fetching reads for indels of {}", chunk.id))?;
    let mut order: Vec<usize> = (0..loci.len()).collect();
    order.sort_by_key(|&i| loci[i].first);
    let (mut next, mut active): (usize, Vec<usize>) = (0, Vec::new());
    let mut record = Record::new();
    let mut scratch = Vec::new();
    let mut cap_scratch = Vec::new();
    let long_reads = cfg.reads == crate::config::ReadKind::Long;
    let contig_primers = ctx.primers.of_contig(chunk.id);
    let memoize_reference = loci.iter().any(|l| l.candidate.raw == 0);
    while let Some(result) = bam.read(&mut record) {
        result?;
        let pos = record.pos();
        let mut k = 0;
        while k < active.len() {
            if loci[active[k]].last < pos {
                let i = active.swap_remove(k);
                done(state, i, &mut loci[i])?;
            } else {
                k += 1;
            }
        }
        if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates)
            || cap.is_some_and(|c| !c.keep_record(&record, &mut cap_scratch))
        {
            continue;
        }
        let end = reference_end(&record);
        let span = (pos.max(0) as u64, end.max(0) as u64);
        while next < order.len() && loci[order[next]].first < end {
            active.push(order[next]);
            next += 1;
        }
        let mut view: Option<ReadView> = None;
        let mut key: Option<u128> = None;
        for &i in &active {
            let locus = &mut loci[i];
            if locus.first >= end || pos > locus.last {
                continue;
            }
            if !contig_primers.is_empty()
                && (locus.candidate.event.start
                    ..locus
                        .candidate
                        .span_end
                        .max(locus.candidate.event.start + 1))
                    .any(|p| bam_io::in_primer_end(contig_primers, span, p as u64))
            {
                continue;
            }
            let read = view.get_or_insert_with(|| {
                let mut read = ReadView::new(&record, long_reads);
                if memoize_reference {
                    read.reference_scores = Some(RefCell::new(HashMap::new()));
                }
                read
            });
            let mut undecided = 0;
            let verdict = classify(read, locus, &mut undecided);
            locus.undecided += undecided;
            let Some(mut verdict) = verdict else {
                continue;
            };
            let realigned = verdict.shows == Shows::Allele && {
                let events = read.events.get_or_insert_with(|| {
                    let mut events = Vec::new();
                    cigar_events(&record, chunk.seq, cfg.max_indel_len, &mut 0, |e| {
                        events.extend(left_aligned(&e, chunk.seq));
                    });
                    events
                });
                !events.contains(&locus.candidate.event)
            };
            // A read whose alignment does not carry this allele may instead carry a different
            // indel (or two slips) not among the top neighbours: let its own alignment compete as
            // an alternative reading without the allele.
            if realigned {
                if let Some((own_cost, own_indels)) = own_cigar_cost(
                    read,
                    locus,
                    chunk.seq,
                    verdict.forward,
                    verdict.anchor,
                    verdict.compared,
                ) {
                    let without_prior = verdict
                        .without_prior
                        .min(own_cost + INDEL_PRIOR * own_indels);
                    let without = verdict.without.min(own_cost);
                    if without_prior >= verdict.with_prior + MARGIN {
                        verdict.doubt =
                            10f32.powf(-((without_prior - verdict.with_prior) as f32) / 10.0);
                    } else if verdict.with >= without + MARGIN {
                        verdict.shows = Shows::Other;
                        verdict.doubt = 0.0;
                    } else {
                        locus.undecided += 1;
                        continue;
                    }
                }
            }
            let key = *key.get_or_insert_with(|| molecule_key(&mut scratch, &record));
            observe(state, i, locus, key, verdict, &record, realigned);
        }
    }
    for i in active {
        done(state, i, &mut loci[i])?;
    }
    Ok(())
}

fn apply_combinations<'a>(
    reference: &[u8],
    all: &'a [Candidate],
    locus: &mut Locus<'a>,
    caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
    combinations: Vec<Vec<usize>>,
) {
    if combinations.is_empty() {
        return;
    }
    let Some(&index) = locus.tracked.first() else {
        return;
    };
    let mut avoid: Vec<usize> = combinations.iter().flatten().copied().collect();
    avoid.sort_unstable();
    avoid.dedup();
    if let Some(mut moved) = Locus::new(reference, index, all, caps, &avoid) {
        moved.tracked = std::mem::take(&mut locus.tracked);
        *locus = moved;
    }
    locus.add_combinations(reference, all, caps, &combinations);
    locus.applied_combinations = combinations;
}

/// Count, for each locus that follows combinations, which of its tracked candidates the
/// alignments of the reads spanning its reach show together, then add the common combinations
/// (plus any `extra` combinations carried over from the sample) as readings.
fn observe_combinations<'a>(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    cap: Option<&DepthCap>,
    all: &'a [Candidate],
    loci: &mut [Locus<'a>],
    caps: &dyn Fn(&[u32]) -> Vec<[u8; 4]>,
    extra: &[&[Vec<usize>]],
) -> Result<()> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let contig_primers = ctx.primers.of_contig(chunk.id);
    let long_reads = cfg.reads == crate::config::ReadKind::Long;
    let mut wanted: Vec<usize> = (0..loci.len())
        .filter(|&i| !loci[i].tracked.is_empty() || !extra.get(i).is_none_or(|e| e.is_empty()))
        .collect();
    if wanted.is_empty() {
        return Ok(());
    }
    wanted.sort_by_key(|&i| loci[i].reach.0);
    let lo = loci[wanted[0]].reach.0;
    let hi = wanted.iter().map(|&i| loci[i].reach.1).max().unwrap_or(lo);
    bam.fetch((chunk.tid, lo as i64, (hi + 1).min(chunk.seq.len()) as i64))
        .with_context(|| format!("fetching reads for indel combinations of {}", chunk.id))?;
    let mut record = Record::new();
    let mut shown: Vec<usize> = Vec::new();
    let mut cap_scratch = Vec::new();
    while let Some(result) = bam.read(&mut record) {
        result?;
        if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates)
            || cap.is_some_and(|c| !c.keep_record(&record, &mut cap_scratch))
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
        let (pos, end) = (
            record.pos().max(0) as usize,
            reference_end(&record) as usize,
        );
        // Only reads with aligned bases well beyond the stretch on both sides: within a primer's
        // length of where amplicon reads start, the aligner writes a primer that differs from
        // the reference as a run of indels that every such read shows together.
        let (pos, end) = (
            pos + COMBINATION_FLANK,
            end.saturating_sub(COMBINATION_FLANK),
        );
        let from = wanted.partition_point(|&i| loci[i].reach.0 < pos);
        let mut decoded = false;
        for &i in &wanted[from..] {
            let locus = &mut loci[i];
            if locus.reach.0 > end {
                break;
            }
            if locus.reach.1 > end {
                continue;
            }
            if locus.tracked.is_empty() {
                continue;
            }
            if !decoded {
                decoded = true;
                shown.clear();
                cigar_events_at(&record, chunk.seq, cfg.max_indel_len, &mut 0, |e, q| {
                    if q >= junction.0
                        && q < junction.1
                        && !bam_io::in_primer_end(contig_primers, span, e.start as u64)
                    {
                        if let Some(e) = left_aligned(&e, chunk.seq) {
                            if let Ok(k) = all.binary_search_by(|c| c.event.cmp(&e)) {
                                shown.push(k);
                            }
                        }
                    }
                });
            }
            locus.spanning += 1;
            let combo: Vec<u8> = (0..locus.tracked.len() as u8)
                .filter(|&k| shown.contains(&locus.tracked[k as usize]))
                .collect();
            if combo.len() >= 2 && combo[0] == 0 {
                *locus.combinations.entry(combo).or_insert(0) += 1;
            }
        }
    }
    for &i in &wanted {
        let mut combinations = if loci[i].tracked.is_empty() {
            Vec::new()
        } else {
            let index = loci[i].tracked[0];
            let mut found = loci[i].chosen_combinations(all);
            // Each combination is judged with the anchors moved off its own events.
            found.retain(|combo| {
                Locus::new(chunk.seq, index, all, caps, combo)
                    .is_some_and(|l| !l.slipped(chunk.seq, all, caps, combo))
            });
            found
        };
        if let Some(sample_combos) = extra.get(i) {
            for combo in *sample_combos {
                if !combinations.contains(combo) {
                    combinations.push(combo.clone());
                }
            }
        }
        apply_combinations(chunk.seq, all, &mut loci[i], caps, combinations);
    }
    Ok(())
}

/// Test every candidate allele the chunk owns (by its VCF position).
pub(crate) fn call_indels(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    model: &IndelModel,
    summary: &mut CallSummary,
) -> Result<Vec<Tested>> {
    let chunk = ctx.chunk;
    let all = model.candidates(chunk.tid);
    let caps = |positions: &[u32]| model.mismatch_caps(chunk.tid, positions, MISMATCH_CAP);
    let owned = |c: &Candidate| c.event.start.saturating_sub(1) as u64;
    let from = all.partition_point(|c| owned(c) < chunk.start);
    let mut loci: Vec<Locus> = (from..all.len())
        .take_while(|&i| owned(&all[i]) < chunk.end)
        .filter_map(|i| Locus::new(chunk.seq, i, all, &caps, &[]))
        .filter(|l| within_callable(ctx, l.vcf.pos - 1, l.vcf.reference.len()))
        .collect();
    observe_combinations(bam, ctx, Some(ctx.depth_cap), all, &mut loci, &caps, &[])?;
    let mut tested = Vec::new();
    // A locus is judged as soon as the reads have moved past it, which frees its molecules.
    gather(bam, ctx, Some(ctx.depth_cap), &mut loci, |_, locus| {
        tested.extend(judge(ctx, model, locus, summary)?);
        Ok(())
    })?;
    Ok(tested)
}

/// Four bytes per read/locus; identity and uncertainty dictionaries are shared
/// across loci. Calibration does not need the artifact/strand evidence carried
/// by the ordinary caller's hash entries.
#[derive(Default)]
struct NullMolecules {
    keys: KeyMap<usize>,
    last: Option<(u128, usize)>,
    nuisance: std::collections::BTreeMap<(u8, u32), u32>,
    qualities: Vec<(u8, f32)>,
    /// Low three bits are Shows+1 (zero means absent); the remaining bits
    /// index the shared exact (mapping quality, f32 doubt) dictionary.
    states: Vec<Vec<u32>>,
}

impl NullMolecules {
    fn add(&mut self, locus: usize, key: u128, shows: Shows, mapq: u8, doubt: f32) {
        let id = match self.last {
            Some((old, id)) if old == key => id,
            _ => {
                let next = self.keys.len();
                let id = *self.keys.entry(key).or_insert(next);
                self.last = Some((key, id));
                id
            }
        };
        let next = self.qualities.len() as u32;
        let code = *self
            .nuisance
            .entry((mapq, doubt.to_bits()))
            .or_insert_with(|| {
                self.qualities.push((mapq, doubt));
                next
            });
        assert!(code < (1 << 29), "bounded uncertainty dictionary");
        let states = &mut self.states[locus];
        if id >= states.len() {
            // Geometric growth wastes up to another complete read/locus
            // matrix. Fixed 16 KiB steps bound slack without per-read reallocs.
            if id >= states.capacity() {
                let target = if id < 4096 {
                    (id + 1).next_power_of_two()
                } else {
                    (id / 4096 + 1) * 4096
                };
                states.reserve_exact(target - states.len());
            }
            states.resize(id + 1, 0);
        }
        let old = states[id];
        let tag = shows as u32 + 1;
        states[id] = if old == 0 {
            (code << 3) | tag
        } else if old & 7 != tag {
            (old & !7) | (Shows::Discordant as u32 + 1)
        } else {
            let (old_mapq, old_doubt) = self.qualities[(old >> 3) as usize];
            if (mapq, old_doubt) > (old_mapq, doubt) {
                (code << 3) | tag
            } else {
                old
            }
        };
    }

    fn reduce(
        &mut self,
        locus: usize,
        mut r: crate::indel_null::Observation,
    ) -> (crate::indel_null::Observation, usize) {
        let mut depth = 0;
        let mut groups = std::collections::BTreeMap::new();
        for state in std::mem::take(&mut self.states[locus]) {
            let tag = state & 7;
            if tag == 0 || tag == Shows::Discordant as u32 + 1 {
                continue;
            }
            depth += 1;
            r.count += usize::from(tag == Shows::Allele as u32 + 1);
            let (mapq, doubt) = self.qualities[(state >> 3) as usize];
            *groups.entry((mapq, doubt.to_bits())).or_insert(0usize) += 1;
        }
        for ((mapq, doubt), n) in groups {
            let keep = (1.0 - mapping_error(mapq)) * (1.0 - f64::from(f32::from_bits(doubt)));
            r.offset += (1.0 - keep) * n as f64;
            r.exposure += keep * n as f64;
        }
        (r, depth)
    }
}

/// The same classifier on fixed reference-only hypotheses, including zeros.
/// Synthetic targets never become neighbours/combination evidence. The sample's
/// original candidate pool and fitted mismatch caps remain unchanged.
pub(crate) fn null_observations(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    positions: &std::collections::BTreeSet<(u32, usize)>,
) -> Result<Vec<crate::indel_null::Observation>> {
    let chunk = ctx.chunk;
    let model = ctx.indel_model;
    let mut requested = std::collections::BTreeSet::new();
    let lo = (chunk.tid, chunk.start as usize + 1);
    let hi = (chunk.tid, chunk.end as usize + 1);
    for &(_, start) in positions.range(lo..hi) {
        for len in 1..=2 {
            if !chunk.seq[start - 1..start + len + 1]
                .iter()
                .all(|&b| is_acgt(b))
            {
                continue;
            }
            let mut events = vec![Event {
                start,
                deleted: chunk.seq[start..start + len].to_vec(),
                inserted: Vec::new(),
            }];
            for code in 0..4usize.pow(len as u32) {
                let inserted = (0..len)
                    .map(|i| b"ACGT"[(code >> (2 * (len - 1 - i))) & 3])
                    .collect();
                events.push(Event {
                    start,
                    deleted: Vec::new(),
                    inserted,
                });
            }
            for event in events {
                if let Some(e) = left_aligned(&event, chunk.seq) {
                    if e.start == start {
                        requested.insert(e);
                    }
                }
            }
        }
    }
    if requested.is_empty() {
        return Ok(Vec::new());
    }
    let mut all = model.candidates(chunk.tid).to_vec();
    for event in &requested {
        if !all.iter().any(|c| c.event == *event) {
            all.push(IndelModel::null_candidate(event.clone(), chunk.seq));
        }
    }
    all.sort_by(|a, b| a.event.cmp(&b.event));
    let caps = |p: &[u32]| model.mismatch_caps(chunk.tid, p, MISMATCH_CAP);
    let mut loci: Vec<_> = all
        .iter()
        .enumerate()
        .filter(|(_, c)| requested.contains(&c.event))
        .filter_map(|(i, _)| Locus::new(chunk.seq, i, &all, &caps, &[]))
        .filter(|l| within_callable(ctx, l.vcf.pos - 1, l.vcf.reference.len()))
        .collect();
    observe_combinations(bam, ctx, Some(ctx.depth_cap), &all, &mut loci, &caps, &[])?;
    let mut observations = Vec::new();
    let mut state = NullMolecules {
        states: vec![Vec::new(); loci.len()],
        ..Default::default()
    };
    gather_with(
        bam,
        ctx,
        Some(ctx.depth_cap),
        &mut loci,
        &mut state,
        |state, i, _, key, verdict, record, _| {
            state.add(i, key, verdict.shows, record.mapq(), verdict.doubt)
        },
        |state, i, locus| {
            let (r, depth) = state.reduce(i, model.null_observation(chunk.tid, locus.candidate));
            if depth >= ctx.cfg.min_depth {
                observations.push(r);
            }
            Ok(())
        },
    )?;
    Ok(observations)
}

/// Molecules of a control at each of `events` (sorted, left-aligned candidate
/// alleles of this contig), and those showing the allele: one entry per event, zeros where the
/// control has no locus for it.
pub(crate) fn control_counts(
    control: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    model: &IndelModel,
    events: &[(&Event, &[Vec<usize>])],
) -> Result<Vec<(usize, usize)>> {
    let all = model.candidates(ctx.chunk.tid);
    let caps = |positions: &[u32]| model.mismatch_caps(ctx.chunk.tid, positions, MISMATCH_CAP);
    let mut loci = Vec::with_capacity(events.len());
    let mut extra = Vec::with_capacity(events.len());
    // Where each locus's counts go: an event with no locus keeps zero molecules, and the later
    // events keep their own slots.
    let mut slot = Vec::with_capacity(events.len());
    for (k, &(event, combos)) in events.iter().enumerate() {
        if let Some(locus) = all
            .binary_search_by(|c| c.event.cmp(event))
            .ok()
            .and_then(|i| Locus::new(ctx.chunk.seq, i, all, &caps, &[]))
        {
            loci.push(locus);
            extra.push(combos);
            slot.push(k);
        }
    }
    observe_combinations(control, ctx, None, all, &mut loci, &caps, &extra)?;
    let mut counts = vec![(0, 0); events.len()];
    gather(control, ctx, None, &mut loci, |i, locus| {
        let molecules = std::mem::take(&mut locus.molecules);
        let shown = |what: Shows| molecules.values().filter(|m| m.shows == what).count();
        let count = shown(Shows::Allele);
        counts[slot[i]] = (count + shown(Shows::Reference) + shown(Shows::Other), count);
        Ok(())
    })?;
    Ok(counts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString};

    const REFERENCE: &[u8] = b"ACGTTGCATGCCAGTACGGATCCTTTTTGACCGTAGGCTAACGTGCATCGATTGCA";

    #[test]
    fn shared_reference_scores_preserve_truncation_direction_and_junk_costs() {
        let mut cached = read(0, vec![Cigar::Match(REFERENCE.len() as u32)], REFERENCE);
        let direct = read(0, vec![Cigar::Match(REFERENCE.len() as u32)], REFERENCE);
        cached.reference_scores = Some(RefCell::new(HashMap::new()));
        let expected = b"AGGTACGAACGT";
        let caps: Vec<_> = (0..expected.len()).map(|i| [10 + i as u8; 4]).collect();
        for forward in [false, true] {
            for ref_anchor in [100, 101] {
                // Extend, truncate and extend again at the same anchor. The
                // allele-specific adapter break may move within that prefix.
                for n in [3, 9, 5, 12, 1] {
                    for pre in [0, n / 2, n] {
                        let anchor = (forward, ref_anchor, 20);
                        assert_eq!(
                            cached.reference_cost(anchor, &expected[..n], &caps[..n], pre),
                            direct.reference_cost(anchor, &expected[..n], &caps[..n], pre),
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn compact_null_counts_deduplicate_agreement_and_exclude_discordance() {
        let mut state = NullMolecules {
            states: vec![Vec::new(); 2],
            ..Default::default()
        };
        state.add(0, 42, Shows::Reference, 30, 0.01);
        state.add(0, 42, Shows::Reference, 40, 0.02);
        let chosen = state.qualities[(state.states[0][0] >> 3) as usize];
        assert_eq!(chosen, (40, 0.02));
        state.add(0, 42, Shows::Allele, 60, 0.0);
        state.add(0, 42, Shows::Allele, 60, 0.0); // disagreement remains sticky
        state.add(1, 42, Shows::Allele, 30, 0.01);
        state.add(1, 42, Shows::Allele, 30, 0.02); // poorer duplicate cannot replace it
        state.add(1, 77, Shows::Reference, 60, 0.0);
        assert_eq!(std::mem::size_of_val(&state.states[1][0]), 4);
        assert!(state.states[1].capacity() < 4096); // shallow data stays small
        let blank = crate::indel_null::Observation {
            tid: 0,
            pos: 0,
            fold: 0,
            kind: 0,
            cell: 36,
            count: 0,
            offset: 0.0,
            exposure: 0.0,
            excluded: false,
        };
        assert_eq!(state.reduce(0, blank).1, 0);
        let (row, depth) = state.reduce(1, blank);
        assert_eq!((row.count, depth), (1, 2));
        let expected = 1.0 - (1.0 - 0.001) * (1.0 - f64::from(0.01f32)) + 1e-6;
        assert!((row.offset - expected).abs() < 1e-12);
        assert!((row.offset + row.exposure - 2.0).abs() < 1e-12);
    }

    fn read(pos: i64, cigar: Vec<Cigar>, bases: &[u8]) -> ReadView {
        let mut record = Record::new();
        record.set(
            b"r",
            Some(&CigarString(cigar)),
            bases,
            &vec![35; bases.len()],
        );
        record.set_pos(pos);
        ReadView::new(&record, false)
    }

    fn locus(candidates: &[Candidate], i: usize) -> Locus<'_> {
        let caps = |positions: &[u32]| vec![[MISMATCH_CAP; 4]; positions.len()];
        Locus::new(REFERENCE, i, candidates, &caps, &[]).unwrap()
    }

    fn candidate(event: Event) -> Vec<Candidate> {
        let model_event = left_aligned(&event, REFERENCE).unwrap();
        vec![crate::indel_model::tests_support::candidate(
            model_event,
            REFERENCE,
        )]
    }

    fn shows(read: &ReadView, locus: &Locus) -> Option<Shows> {
        classify(read, locus, &mut 0).map(|v| v.shows)
    }

    /// One T fewer in the run of five at 23..28, wherever the aligner put the
    /// gap, and also when it clipped the read or wrote mismatches instead.
    #[test]
    fn a_deletion_is_recognised_however_the_read_was_aligned() {
        let candidates = candidate(Event {
            start: 25,
            deleted: b"T".to_vec(),
            inserted: vec![],
        });
        let locus = locus(&candidates, 0);
        assert_eq!(
            (locus.candidate.event.start, locus.candidate.span_end),
            (23, 28)
        );
        let carrier = [&REFERENCE[4..27], &REFERENCE[28..50]].concat();
        for gap_at in [19usize, 21, 23] {
            let cigar = vec![
                Cigar::Match(gap_at as u32),
                Cigar::Del(1),
                Cigar::Match((carrier.len() - gap_at) as u32),
            ];
            assert_eq!(
                shows(&read(4, cigar, &carrier), &locus),
                Some(Shows::Allele)
            );
        }
        let clipped = vec![Cigar::Match(23), Cigar::SoftClip(22)];
        assert_eq!(
            shows(&read(4, clipped, &carrier), &locus),
            Some(Shows::Allele)
        );
        // Anchored on the right, with the left end written as mismatches.
        let ungapped = vec![Cigar::Match(carrier.len() as u32)];
        assert_eq!(
            shows(&read(5, ungapped, &carrier), &locus),
            Some(Shows::Allele)
        );
        let plain = &REFERENCE[4..50];
        let matched = vec![Cigar::Match(plain.len() as u32)];
        assert_eq!(
            shows(&read(4, matched, plain), &locus),
            Some(Shows::Reference)
        );
    }

    /// Three one-base deletions three bases apart (C 30, A 34, T 38): a read carrying all three
    /// fits no single allele or pair, and counts for each once the reads' combination is a reading.
    #[test]
    fn a_read_carrying_three_nearby_deletions_counts_for_each_through_their_combination() {
        let del = |start: usize| Event {
            start,
            deleted: REFERENCE[start..start + 1].to_vec(),
            inserted: vec![],
        };
        let candidates: Vec<Candidate> = [30, 34, 38]
            .into_iter()
            .map(|p| {
                let e = left_aligned(&del(p), REFERENCE).unwrap();
                crate::indel_model::tests_support::candidate(e, REFERENCE)
            })
            .collect();
        let carrier = [
            &REFERENCE[2..30],
            &REFERENCE[31..34],
            &REFERENCE[35..38],
            &REFERENCE[39..56],
        ]
        .concat();
        let cigar = vec![Cigar::Match(carrier.len() as u32)];
        let caps = |positions: &[u32]| vec![[MISMATCH_CAP; 4]; positions.len()];
        for i in 0..3 {
            let mut locus = Locus::new(REFERENCE, i, &candidates, &caps, &[]).unwrap();
            assert_eq!(locus.tracked.len(), 3);
            assert_ne!(
                shows(&read(2, cigar.clone(), &carrier), &locus),
                Some(Shows::Allele)
            );
            locus.combinations.insert(vec![0, 1, 2], 40);
            locus.spanning = 100;
            let combinations = locus.chosen_combinations(&candidates);
            let mut locus = Locus::new(REFERENCE, i, &candidates, &caps, &[0, 1, 2]).unwrap();
            locus.add_combinations(REFERENCE, &candidates, &caps, &combinations);
            assert_eq!(
                shows(&read(2, cigar.clone(), &carrier), &locus),
                Some(Shows::Allele)
            );
            let plain = &REFERENCE[2..56];
            let matched = vec![Cigar::Match(plain.len() as u32)];
            assert_eq!(
                shows(&read(2, matched, plain), &locus),
                Some(Shows::Reference)
            );
        }
    }

    #[test]
    fn a_read_ending_inside_the_run_decides_nothing_and_a_third_length_is_other() {
        let candidates = candidate(Event {
            start: 23,
            deleted: b"T".to_vec(),
            inserted: vec![],
        });
        let locus = locus(&candidates, 0);
        let short = &REFERENCE[4..26];
        let mut undecided = 0;
        let cigar = vec![Cigar::Match(short.len() as u32)];
        assert!(classify(&read(4, cigar, short), &locus, &mut undecided).is_none());
        assert_eq!(undecided, 1);
        // Two more T than the reference: neither the reference nor the allele.
        let longer = [&REFERENCE[4..28], b"TT".as_slice(), &REFERENCE[28..50]].concat();
        let cigar = vec![Cigar::Match(24), Cigar::Ins(2), Cigar::Match(22)];
        assert_eq!(shows(&read(4, cigar, &longer), &locus), Some(Shows::Other));
    }

    #[test]
    fn long_read_messy_locus_guard_respects_read_kind_and_af() {
        use crate::config::ReadKind;
        // Short reads are never filtered by MESSY_LOCUS.
        assert!(!is_messy_locus(ReadKind::Short, 0.65, 100, 10, 80));
        // Long reads with >= 65% other_depth and other_depth > 2 * count are filtered.
        assert!(is_messy_locus(ReadKind::Long, 0.65, 100, 10, 65));
        assert!(!is_messy_locus(ReadKind::Long, 0.65, 100, 10, 64));
        // Variants at >= 1/3 allele fraction (other_depth <= 2 * count) are preserved.
        assert!(!is_messy_locus(ReadKind::Long, 0.65, 626, 218, 408));
    }
}
