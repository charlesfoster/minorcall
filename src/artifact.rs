//! Strand effect size and read-level evidence for an alternate allele.
//!
//! The strand test (Fisher-type p-value and GATK's SOR) filters, and so does
//! distance from the read end (`ENDD`/`ENDB`/`ENDP`) for SNVs; fragment
//! diversity (`NFRAG`/`FRAGP`) is INFO only. With `--primers` both filters
//! compare the alternate molecules with the other molecules at the same site
//! within amplicons ([`ReadEvidence::from_record`]): the molecules of a
//! haplotype that one of two overlapping amplicons does not carry have a
//! geometry of their own, and that is not an artefact. The
//! read-end null comes from the site itself with a fixed-seed Monte Carlo so
//! output does not depend on thread count. Filters built on fragment diversity
//! and on per-amplicon balance were removed: on amplicon mixtures they removed
//! true variants or almost no errors (docs/validation.md).

use crate::stats;
use anyhow::{bail, Result};
use rust_htslib::bam::record::Record;
use std::collections::{BTreeMap, HashMap, HashSet};

/// Distance from the alignment end is capped here; farther bases are "interior".
const END_CAP: u16 = 75;
/// Monte Carlo draws; the smallest reportable p-value is 1 / (draws + 1).
const DRAWS: usize = 2_000;
/// The pool must offer at least this many molecules for a Monte Carlo null.
const MIN_POOL: usize = 20;

/// How the strand test combines the Fisher p-value and the GATK SOR effect size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrandTest {
    /// Fisher p-value below `strand_alpha` (the behaviour before SOR existed).
    Fisher,
    /// SOR above `sor_max`, ignoring the p-value.
    Sor,
    /// Both: a significant imbalance that is also large (the default).
    Both,
}

impl StrandTest {
    pub fn name(self) -> &'static str {
        match self {
            StrandTest::Fisher => "fisher",
            StrandTest::Sor => "sor",
            StrandTest::Both => "both",
        }
    }
}

/// How the strand filter is applied.
#[derive(Clone, Debug)]
pub struct ArtifactConfig {
    pub strand_test: StrandTest,
    /// SOR above this counts as a large strand imbalance.
    pub sor_max: f64,
}

impl Default for ArtifactConfig {
    fn default() -> Self {
        Self {
            strand_test: StrandTest::Both,
            sor_max: 3.0,
        }
    }
}

impl ArtifactConfig {
    pub fn validate(&self) -> Result<()> {
        if !(self.sor_max.is_finite() && self.sor_max > 0.0) {
            bail!("sor-max must be positive");
        }
        Ok(())
    }

    /// True when the strand evidence is strong enough to filter.
    pub fn strand_flag(&self, fisher_p: f64, sor: f64, strand_alpha: f64) -> bool {
        let significant = fisher_p < strand_alpha;
        let large = sor > self.sor_max;
        match self.strand_test {
            StrandTest::Fisher => significant,
            StrandTest::Sor => large,
            StrandTest::Both => significant && large,
        }
    }
}

/// GATK's strand odds ratio: the symmetric odds ratio of the reference/alternate
/// by forward/reverse table (each cell plus one), penalised when the reference
/// is more balanced than the alternate. Independent of depth, unlike a p-value.
pub fn strand_odds_ratio(ref_fw: usize, ref_rv: usize, alt_fw: usize, alt_rv: usize) -> f64 {
    odds_ratio_of(ref_fw as f64, ref_rv as f64, alt_fw as f64, alt_rv as f64)
}

fn odds_ratio_of(ref_fw: f64, ref_rv: f64, alt_fw: f64, alt_rv: f64) -> f64 {
    let (a, b, c, d) = (ref_fw + 1.0, ref_rv + 1.0, alt_fw + 1.0, alt_rv + 1.0);
    let ratio = (a * d) / (b * c);
    let symmetric = ratio + 1.0 / ratio;
    let ref_ratio = a.min(b) / a.max(b);
    let alt_ratio = c.min(d) / c.max(d);
    symmetric.ln() + ref_ratio.ln() - alt_ratio.ln()
}

/// What one aligned base says about independence and position.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ReadEvidence {
    /// Fragment (template) extent, zero-based half-open. The read's own
    /// extent when it is unpaired or its mate is unavailable.
    pub frag: (i64, i64),
    /// Bases from this base to the nearer end of the read as sequenced (clipped
    /// bases included), capped at 75. Not the end of the aligned part: reads
    /// from a divergent haplotype are clipped where they stop matching, which
    /// would put that haplotype's own variants near an "end".
    pub end_distance: u16,
    /// Read-geometry stratum (see [`ReadEvidence::from_record`]).
    pub stratum: u64,
}

/// An alignment that starts or ends this close outside a primer interval still
/// counts as starting or ending in it (as in `bam_io::primer_end_mask`).
const PRIMER_SLACK: i64 = 5;

/// The merged primer interval within [`PRIMER_SLACK`] of position `x`,
/// counted from one, or zero for none.
fn primer_index(primers: &[(u64, u64)], x: i64) -> u64 {
    let i = primers.partition_point(|&(start, _)| start as i64 <= x + PRIMER_SLACK);
    if i > 0 && x < primers[i - 1].1 as i64 + PRIMER_SLACK {
        i as u64
    } else {
        0
    }
}

fn frag_and_stratum(
    rec: &Record,
    start: i64,
    ref_pos: i64,
    primers: &[(u64, u64)],
) -> ((i64, i64), u64) {
    let frag = if rec.is_paired() && !rec.is_mate_unmapped() && rec.mtid() == rec.tid() {
        let tlen = rec.insert_size();
        if tlen > 0 {
            (start, start + tlen)
        } else if tlen < 0 {
            (rec.mpos(), ref_pos)
        } else {
            (start, ref_pos)
        }
    } else {
        (start, ref_pos)
    };
    let stratum = if primers.is_empty() {
        0
    } else {
        // The amplicon is where the fragment's two sequenced ends lie. Primer clipping after
        // alignment can leave TLEN as it was while the read's own alignment moves, and TLEN
        // would then put the mates of one fragment in different amplicons, one per strand.
        // Only fragments anchored in primers at both ends form an amplicon stratum; overhang or
        // unanchored reads collapse to stratum 0 so they do not form private one-strand strata.
        let span = crate::bam_io::fragment_span(rec).unwrap_or(frag);
        let n = primers.len() as u64 + 1;
        let pl = primer_index(primers, span.0);
        let pr = primer_index(primers, span.1 - 1);
        if pl > 0 && pr > 0 {
            pl * n + pr
        } else {
            0
        }
    };
    (frag, stratum)
}

/// Read-level fragment span and hard-clip geometry cached once per read.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReadGeometry {
    frag: (i64, i64),
    stratum: u64,
    lead: i64,
    trail_base: i64,
}

impl ReadGeometry {
    /// Builds cached geometry from a precomputed reference `end_pos` and hard-clip lengths.
    pub(crate) fn from_record_with_span(
        rec: &Record,
        end_pos: i64,
        lead_hard_clip: u32,
        trail_hard_clip: u32,
        primers: &[(u64, u64)],
    ) -> Self {
        let (frag, stratum) = frag_and_stratum(rec, rec.pos(), end_pos, primers);
        Self {
            frag,
            stratum,
            lead: i64::from(lead_hard_clip),
            trail_base: rec.seq_len() as i64 - 1 + i64::from(trail_hard_clip),
        }
    }

    /// Evaluates [`ReadEvidence`] at query offset `qpos` in O(1) without scanning CIGAR.
    #[inline]
    pub(crate) fn at(&self, qpos: usize) -> ReadEvidence {
        let q = qpos as i64;
        let from_start = q + self.lead;
        let from_end = self.trail_base - q;
        ReadEvidence {
            frag: self.frag,
            end_distance: from_start.min(from_end).clamp(0, END_CAP as i64) as u16,
            stratum: self.stratum,
        }
    }
}

impl ReadEvidence {
    /// Evidence from the base at query position `qpos` of `rec`. `primers` are
    /// the contig's merged primer intervals, empty without `--primers`.
    ///
    /// The stratum is the amplicon: the primer intervals the fragment starts
    /// and ends in. Tiled amplicons overlap, and a haplotype that one of them
    /// does not carry is seen only by the reads of the other, which may cover
    /// the overlap from one side. Without primers every read is in one stratum.
    /// Classes from the alignment itself (which aligned end the base is nearer,
    /// and whether that end is clipped) were tried and dropped: clipping and
    /// alignment extent follow from the read's own errors, so stratifying on
    /// them explained strand errors away and passed more calls in pure
    /// controls than true variants in mixtures.
    pub fn from_record(rec: &Record, qpos: usize, primers: &[(u64, u64)]) -> Self {
        let start = rec.pos();
        let mut ref_pos = start;
        // Hard-clipped bases are not in the record but were part of the read.
        let (mut lead, mut trail, mut aligned) = (0u32, 0u32, false);
        for &op in rec.raw_cigar() {
            let len = op >> 4;
            match op & 0xf {
                0 | 2 | 3 | 7 | 8 => {
                    ref_pos += i64::from(len);
                    aligned = true;
                }
                5 if aligned => trail += len,
                5 => lead += len,
                _ => (),
            }
        }
        ReadGeometry::from_record_with_span(rec, ref_pos, lead, trail, primers).at(qpos)
    }
}

/// Forward and reverse counts of the other molecules and of the alternate
/// ones, by read-geometry stratum.
#[derive(Default)]
pub(crate) struct StrandTable(Vec<(u64, [usize; 4])>);

/// At most this many alternate molecules in informative strata get the exact
/// stratified test; more get the Cochran-Mantel-Haenszel approximation.
const EXACT_MAX_ALT: usize = 200;

impl StrandTable {
    pub(crate) fn add(&mut self, stratum: u64, reverse: bool, alternate: bool) {
        let cell = usize::from(alternate) * 2 + usize::from(reverse);
        match self.0.iter_mut().find(|(s, _)| *s == stratum) {
            Some((_, t)) => t[cell] += 1,
            None => {
                let mut t = [0usize; 4];
                t[cell] = 1;
                self.0.push((stratum, t));
            }
        }
    }

    /// The stratified strand test: the two-sided p-value of the alternate
    /// molecules' forward count given each stratum's margins (Fisher's exact
    /// test with one stratum, its exact stratified form with up to
    /// [`EXACT_MAX_ALT`] alternate molecules, Cochran-Mantel-Haenszel with
    /// more), and the strand odds ratio of the alternate against the other
    /// molecules standardised to the alternate's mix of strata. Strata without
    /// both kinds of molecule say nothing and are left out, so an imbalance
    /// the other molecules share within a stratum is not bias.
    pub(crate) fn test(&self) -> StrandResult {
        let has_amplicon_strata = self.0.len() > 1;
        let informative: Vec<[usize; 4]> = self
            .0
            .iter()
            .filter(|(s, t)| (!has_amplicon_strata || *s != 0) && t[0] + t[1] > 0 && t[2] + t[3] > 0)
            .map(|(_, t)| *t)
            .collect();
        let alt: usize = informative.iter().map(|t| t[2] + t[3]).sum();
        let all_alt: usize = self.0.iter().map(|(_, t)| t[2] + t[3]).sum();
        if self.0.len() > 1 && 2 * alt < all_alt {
            // Most alternate molecules have a geometry no other molecule shares
            // (reads that start or end at no primer, say): no stratum explains
            // them, so the pooled table decides.
            let mut pooled = [0usize; 4];
            for (_, t) in &self.0 {
                (0..4).for_each(|i| pooled[i] += t[i]);
            }
            return StrandTable(vec![(0, pooled)]).test();
        }
        if informative.is_empty() {
            let (fw, rv) = self
                .0
                .iter()
                .fold((0, 0), |(f, r), (_, t)| (f + t[2], r + t[3]));
            return StrandResult {
                p: 1.0,
                sor: strand_odds_ratio(0, 0, fw, rv),
                balance: 1.0,
                informative_alt: 0,
                informative_alt_fw: 0,
                expected_fw: if fw + rv > 0 {
                    fw as f64 / (fw + rv) as f64
                } else {
                    0.5
                },
                site_balance: 1.0,
            };
        }
        let other: usize = informative.iter().map(|t| t[0] + t[1]).sum();
        let (alt_fw, alt_rv) = informative
            .iter()
            .fold((0, 0), |(f, r), t| (f + t[2], r + t[3]));
        // The other molecules' forward share in each stratum, weighted by the
        // alternate molecules there: the split the alternate should show.
        let other_fw: f64 = informative
            .iter()
            .map(|t| (t[2] + t[3]) as f64 / alt as f64 * t[0] as f64 / (t[0] + t[1]) as f64)
            .sum();
        let sor = odds_ratio_of(
            other as f64 * other_fw,
            other as f64 * (1.0 - other_fw),
            alt_fw as f64,
            alt_rv as f64,
        );
        let p = if let [t] = informative.as_slice() {
            stats::fisher_two_sided(t[0], t[1], t[2], t[3])
        } else if alt <= EXACT_MAX_ALT {
            stats::stratified_exact(&informative)
        } else {
            stats::mantel_haenszel(&informative)
        };
        // The scarcer strand's alternate molecules over the number expected there.
        let ratio_balance = |share: f64| {
            let b = (alt_fw as f64 / (alt as f64 * share))
                .min(alt_rv as f64 / (alt as f64 * (1.0 - share)))
                .clamp(0.0, 1.0);
            if b.is_nan() {
                1.0
            } else {
                b
            }
        };
        let balance = ratio_balance(other_fw);
        // All molecules' forward share in each stratum, weighted by the alternate
        // molecules there: equal to the site's forward share without --primers.
        let expected_fw: f64 = if informative.iter().all(|t| t[1] == 0 && t[3] == 0) {
            1.0
        } else {
            informative
                .iter()
                .map(|t| {
                    let n = t[0] + t[1] + t[2] + t[3];
                    (t[2] + t[3]) as f64 / alt as f64 * (t[0] + t[2]) as f64 / n as f64
                })
                .sum::<f64>()
                .clamp(0.0, 1.0)
        };
        let site_balance = ratio_balance(expected_fw);
        StrandResult {
            p,
            sor,
            balance,
            informative_alt: alt,
            informative_alt_fw: alt_fw,
            expected_fw,
            site_balance,
        }
    }
}

/// What overlapping mate pairs say about an allele. Paired reads whose mates
/// both cover a base, one on each strand, see it twice: an error of one strand
/// makes the mates disagree, so a one-strand artefact has disagreeing pairs and
/// almost no agreeing ones, whatever the fragment lengths. Molecules seen on
/// one strand are left to the strand test.
#[derive(Default)]
pub(crate) struct MatePairs {
    /// Per stratum: other molecules seen on one strand, on both; alternate
    /// molecules seen on one strand, on both.
    strata: Vec<(u64, [usize; 4])>,
    /// Pairs on opposite strands whose mates disagree, one showing the allele.
    pub(crate) disagree: usize,
}

/// Fewest pairs that judge an allele either way.
const MIN_MATE_PAIRS: usize = 3;

impl MatePairs {
    pub(crate) fn add(&mut self, stratum: u64, both_strands: bool, alternate: bool) {
        let cell = usize::from(alternate) * 2 + usize::from(both_strands);
        match self.strata.iter_mut().find(|(s, _)| *s == stratum) {
            Some((_, t)) => t[cell] += 1,
            None => {
                let mut t = [0usize; 4];
                t[cell] = 1;
                self.strata.push((stratum, t));
            }
        }
    }

    /// Alternate molecules whose mates agree on opposite strands.
    pub(crate) fn agree(&self) -> usize {
        self.strata.iter().map(|(_, t)| t[3]).sum()
    }

    /// Most of the allele's overlapping pairs disagree: it is one mate's error.
    pub(crate) fn artefact(&self) -> bool {
        self.disagree >= MIN_MATE_PAIRS && self.disagree > self.agree()
    }

    /// Most of the allele's molecules behave as real ones: its agreeing pairs
    /// outnumber the disagreeing ones, and it is seen on both strands at least
    /// half as often as the other molecules of its strata are (artefact
    /// molecules, never seen on both strands, dilute that share). A strand
    /// imbalance of its molecules seen on one strand is then not an artefact.
    pub(crate) fn confirms(&self) -> bool {
        let agree = self.agree();
        if agree < MIN_MATE_PAIRS || agree <= self.disagree {
            return false;
        }
        let alt: usize = self.strata.iter().map(|(_, t)| t[2] + t[3]).sum();
        let expected: f64 = self
            .strata
            .iter()
            .filter(|(_, t)| t[0] + t[1] > 0)
            .map(|(_, t)| (t[2] + t[3]) as f64 / alt as f64 * t[1] as f64 / (t[0] + t[1]) as f64)
            .sum();
        agree as f64 / alt as f64 >= 0.5 * expected
    }
}

/// The stratified strand test of one allele.
#[derive(Clone, Copy)]
pub(crate) struct StrandResult {
    pub(crate) p: f64,
    pub(crate) sor: f64,
    /// Alternate molecules on the scarcer strand over the number the other
    /// molecules' split predicts there (at most 1): near zero when the allele
    /// is on one strand only.
    pub(crate) balance: f64,
    /// Total and forward alternate molecules across the informative strata.
    pub(crate) informative_alt: usize,
    pub(crate) informative_alt_fw: usize,
    /// All molecules' forward share across informative strata, weighted by
    /// alternate molecules per stratum.
    pub(crate) expected_fw: f64,
    /// Alternate molecules on the scarcer strand over the number `expected_fw`
    /// predicts there (at most 1).
    pub(crate) site_balance: f64,
}

/// Everything computed about one alternate allele.
#[derive(Clone, Debug)]
pub struct Assessment {
    pub distinct_fragments: usize,
    /// Probability that as few distinct fragments arise from the same number of
    /// non-alternate molecules drawn at random.
    pub fragment_p: f64,
    pub mean_end_distance: f64,
    pub pool_end_distance: f64,
    pub position_p: f64,
}

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        let mut r = Self(seed ^ 0x9E37_79B9_7F4A_7C15);
        for _ in 0..4 {
            r.next();
        }
        r
    }

    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn below(&mut self, n: usize) -> usize {
        ((self.next() >> 11) % n as u64) as usize
    }
}

fn site_seed(contig: &str, pos: u64, alt: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for b in contig
        .bytes()
        .chain(pos.to_le_bytes())
        .chain(alt.iter().copied())
    {
        h = (h ^ b as u64).wrapping_mul(0x100_0000_01b3);
    }
    h
}

/// Probability that `draws` random k-subsets of the pool have at most
/// `observed` distinct fragments.
fn fragment_diversity_p(
    alt: &[&ReadEvidence],
    pool: &[&ReadEvidence],
    rng: &mut Rng,
) -> (usize, f64) {
    let distinct: HashSet<_> = alt.iter().map(|e| e.frag).collect();
    let observed = distinct.len();
    let k = alt.len();
    if observed == k || pool.len() < MIN_POOL {
        return (observed, 1.0);
    }
    let mut ids: HashMap<(i64, i64), u32> = HashMap::new();
    let classes: Vec<u32> = pool
        .iter()
        .map(|e| {
            let next = ids.len() as u32;
            *ids.entry(e.frag).or_insert(next)
        })
        .collect();
    let mut stamp = vec![0u32; ids.len()];
    let mut hits = 0;
    for draw in 1..=DRAWS as u32 {
        let mut count = 0;
        for _ in 0..k {
            let class = classes[rng.below(classes.len())] as usize;
            if stamp[class] != draw {
                stamp[class] = draw;
                count += 1;
            }
        }
        hits += (count <= observed) as usize;
    }
    (observed, (1 + hits) as f64 / (DRAWS + 1) as f64)
}

/// One-sided probability that alternate molecules lie as near the read ends as
/// observed, drawn from the pool. Each alternate molecule is matched by pool
/// molecules of its own read-geometry stratum, or of the whole pool where that
/// stratum has fewer than [`MIN_POOL`]; the pool mean is that of the matches.
fn position_p(alt: &[&ReadEvidence], pool: &[&ReadEvidence], rng: &mut Rng) -> (f64, f64, f64) {
    let total: u64 = alt.iter().map(|e| e.end_distance as u64).sum();
    let mean = total as f64 / alt.len() as f64;
    if pool.len() < MIN_POOL {
        return (mean, mean, 1.0);
    }
    let all: Vec<u16> = pool.iter().map(|e| e.end_distance).collect();
    let mut strata: BTreeMap<u64, Vec<u16>> = BTreeMap::new();
    for e in pool {
        strata.entry(e.stratum).or_default().push(e.end_distance);
    }
    let groups: Vec<&[u16]> = alt
        .iter()
        .map(|e| match strata.get(&e.stratum) {
            Some(g) if g.len() >= MIN_POOL => g.as_slice(),
            _ => all.as_slice(),
        })
        .collect();
    let average = |g: &[u16]| g.iter().map(|&d| d as f64).sum::<f64>() / g.len() as f64;
    let pool_mean = groups.iter().map(|g| average(g)).sum::<f64>() / groups.len() as f64;
    let mut hits = 0;
    for _ in 0..DRAWS {
        let sum: u64 = groups.iter().map(|g| g[rng.below(g.len())] as u64).sum();
        hits += (sum <= total) as usize;
    }
    (mean, pool_mean, (1 + hits) as f64 / (DRAWS + 1) as f64)
}

/// Assess one alternate allele against the other molecules at its site.
pub fn assess(
    contig: &str,
    pos: u64,
    alt_allele: &[u8],
    alt: &[&ReadEvidence],
    pool: &[&ReadEvidence],
) -> Assessment {
    // Pileup order depends on hashing; sort so draws, and so output, do not.
    fn sorted<'a>(group: &[&'a ReadEvidence]) -> Vec<&'a ReadEvidence> {
        let mut v = group.to_vec();
        v.sort_unstable();
        v
    }
    let (alt, pool) = (sorted(alt), sorted(pool));
    let (alt, pool) = (alt.as_slice(), pool.as_slice());
    let mut rng = Rng::new(site_seed(contig, pos, alt_allele));
    let (distinct_fragments, fragment_p) = fragment_diversity_p(alt, pool, &mut rng);
    let (mean_end_distance, pool_end_distance, position_p) = position_p(alt, pool, &mut rng);
    Assessment {
        distinct_fragments,
        fragment_p,
        mean_end_distance,
        pool_end_distance,
        position_p,
    }
}

/// `READ_END` needs the alternate bases to lie nearer the read ends than the
/// other molecules' with at most this probability, and at less than this share
/// of their mean distance.
const READ_END_P: f64 = 0.001;
const READ_END_SHARE: f64 = 0.5;

impl Assessment {
    /// The alternate bases sit at read ends where the other molecules' bases
    /// do not: what a primer or adapter remnant, or a read misaligned at its
    /// end, looks like. A position where every read begins or ends (beside a
    /// clipped primer) is not flagged, because the other molecules sit there too.
    pub fn read_end_bias(&self) -> bool {
        self.position_p <= READ_END_P
            && self.mean_end_distance < READ_END_SHARE * self.pool_end_distance
    }

    /// A molecule this near its read end counts as near it, on the scale `read_end_bias` uses.
    pub(crate) fn near_end(&self, end_distance: u16) -> bool {
        (end_distance as f64) < READ_END_SHARE * self.pool_end_distance
    }

    /// INFO text for the evidence.
    pub fn info(&self) -> String {
        format!(
            "NFRAG={};FRAGP={:.4e};ENDD={:.2};ENDB={:.2};ENDP={:.4e}",
            self.distinct_fragments,
            self.fragment_p,
            self.mean_end_distance,
            self.pool_end_distance,
            self.position_p
        )
    }
}

pub const INFO_HEADER: &[(&str, &str, &str, &str)] = &[
    ("SOR", "A", "Float", "GATK strand odds ratio of the alternate against the other molecules, standardised to the alternate molecules' amplicons with --primers; large values mean a strong strand imbalance regardless of depth"),
    ("NFRAG", "A", "Integer", "Distinct fragment coordinates among the alternate molecules"),
    ("FRAGP", "A", "Float", "Probability that as few distinct fragment coordinates arise when the same number of non-alternate molecules is drawn at random; small values mean duplicate-like support"),
    ("ENDD", "A", "Float", "Mean distance of the alternate base from the nearer end of its read as sequenced (clipped bases included), capped at 75"),
    ("ENDB", "A", "Float", "The same mean distance among the non-alternate molecules (of the alternate molecules' amplicons, with --primers)"),
    ("ENDP", "A", "Float", "One-sided probability that random non-alternate molecules (of the same amplicons, with --primers) lie as near the read ends as the alternate molecules do"),
];

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(start: i64, end: i64, end_distance: u16) -> ReadEvidence {
        ReadEvidence {
            frag: (start, end),
            end_distance,
            stratum: 0,
        }
    }

    #[test]
    fn sor_matches_gatk_reference_values() {
        // Balanced reference and alternate: the minimum, ln 2.
        assert!((strand_odds_ratio(50, 50, 5, 5) - 2.0f64.ln()).abs() < 1e-9);
        // Alternate fully on one strand with 20 molecules: about 6.
        let one_strand = strand_odds_ratio(500, 500, 20, 0);
        assert!(one_strand > 5.5 && one_strand < 6.5, "{one_strand}");
        // Mirror image gives the same value.
        assert!((strand_odds_ratio(500, 500, 0, 20) - one_strand).abs() < 1e-12);
        // A mild 70:30 imbalance at high depth stays small even when
        // Fisher's p-value is tiny.
        let mild = strand_odds_ratio(1500, 1500, 70, 30);
        assert!(mild < 2.5, "{mild}");
        assert!(crate::stats::fisher_two_sided(1500, 1500, 70, 30) < 0.001);
    }

    #[test]
    fn strand_test_modes_combine_p_and_effect_size() {
        let mut cfg = ArtifactConfig::default();
        assert_eq!(cfg.strand_test, StrandTest::Both);
        assert!(!cfg.strand_flag(1e-5, 1.0, 0.001));
        assert!(cfg.strand_flag(1e-5, 7.0, 0.001));
        assert!(!cfg.strand_flag(0.5, 7.0, 0.001));
        cfg.strand_test = StrandTest::Fisher;
        assert!(cfg.strand_flag(1e-5, 1.0, 0.001));
        cfg.strand_test = StrandTest::Sor;
        assert!(cfg.strand_flag(0.5, 7.0, 0.001));
    }

    #[test]
    fn identical_fragments_are_unlikely_among_diverse_molecules() {
        let pool_owned: Vec<_> = (0..500).map(|i| ev(i, i + 300, 40)).collect();
        let pool: Vec<_> = pool_owned.iter().collect();
        let same: Vec<_> = (0..12).map(|_| ev(7, 307, 40)).collect();
        let same: Vec<_> = same.iter().collect();
        let (distinct, p) = fragment_diversity_p(&same, &pool, &mut Rng::new(1));
        assert_eq!(distinct, 1);
        assert!(p < 0.001, "{p}");
        let diverse_owned: Vec<_> = (0..12).map(|i| ev(i * 3, i * 3 + 300, 40)).collect();
        let diverse: Vec<_> = diverse_owned.iter().collect();
        assert_eq!(
            fragment_diversity_p(&diverse, &pool, &mut Rng::new(1)),
            (12, 1.0)
        );
    }

    #[test]
    fn shared_coordinates_are_normal_in_an_amplicon_library() {
        // Two amplicon classes; alternate molecules from one of them are
        // unremarkable at small counts and the pool shows the same collapse.
        let pool_owned: Vec<_> = (0..400)
            .map(|i| {
                if i % 2 == 0 {
                    ev(0, 300, 40)
                } else {
                    ev(200, 500, 40)
                }
            })
            .collect();
        let pool: Vec<_> = pool_owned.iter().collect();
        let alt_owned: Vec<_> = (0..6).map(|_| ev(0, 300, 40)).collect();
        let alt: Vec<_> = alt_owned.iter().collect();
        let (distinct, p) = fragment_diversity_p(&alt, &pool, &mut Rng::new(3));
        assert_eq!(distinct, 1);
        assert!(p > 0.01, "{p}");
    }

    #[test]
    fn read_end_support_is_detected_against_interior_pool() {
        let pool_owned: Vec<_> = (0..500)
            .map(|i| ev(i, i + 300, 5 + (i % 70) as u16))
            .collect();
        let pool: Vec<_> = pool_owned.iter().collect();
        let alt_owned: Vec<_> = (0..10)
            .map(|i| ev(i, i + 300, 1 + (i % 3) as u16))
            .collect();
        let alt: Vec<_> = alt_owned.iter().collect();
        let (mean, pool_mean, p) = position_p(&alt, &pool, &mut Rng::new(5));
        assert!(mean < 3.0 && pool_mean > 30.0);
        assert!(p < 0.001, "{p}");
    }

    #[test]
    fn read_geometry_matches_from_record_across_clips_pairs_and_primers() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        let primers = [(5u64, 25u64), (110, 140)];
        let make = |flag: u16, pos: i64, mpos: i64, tlen: i64, cigar: Vec<Cigar>| {
            let qlen: usize = cigar
                .iter()
                .filter_map(|op| match *op {
                    Cigar::Match(n) | Cigar::Ins(n) | Cigar::SoftClip(n) => Some(n as usize),
                    _ => None,
                })
                .sum();
            let mut r = Record::new();
            r.set(b"p", Some(&CigarString(cigar)), &vec![b'A'; qlen], &vec![30; qlen]);
            r.set_flags(flag);
            r.set_tid(0);
            r.set_pos(pos);
            r.set_mtid(0);
            r.set_mpos(mpos);
            r.set_insert_size(tlen);
            r
        };
        let cases = [
            // Unpaired with hard+soft clips and internal deletion
            make(0, 10, -1, 0, vec![Cigar::HardClip(7), Cigar::SoftClip(3), Cigar::Match(20), Cigar::Del(4), Cigar::Match(15), Cigar::HardClip(9)]),
            // Forward mate with positive TLEN
            make(0x41 | 0x2, 12, 90, 125, vec![Cigar::Match(30)]),
            // Reverse mate with negative TLEN
            make(0x81 | 0x10 | 0x2, 90, 12, -125, vec![Cigar::SoftClip(4), Cigar::Match(25), Cigar::HardClip(6)]),
            // Mate on same pos / TLEN = 0
            make(0x41, 105, 105, 0, vec![Cigar::Match(25)]),
        ];
        for r in &cases {
            let mut ref_pos = r.pos();
            let (mut lead, mut trail, mut aligned) = (0u32, 0u32, false);
            for &op in r.raw_cigar() {
                let len = op >> 4;
                match op & 0xf {
                    0 | 2 | 3 | 7 | 8 => {
                        ref_pos += i64::from(len);
                        aligned = true;
                    }
                    5 if aligned => trail += len,
                    5 => lead += len,
                    _ => {}
                }
            }
            let geom = ReadGeometry::from_record_with_span(r, ref_pos, lead, trail, &primers);
            for qpos in 0..r.seq_len() {
                assert_eq!(geom.at(qpos), ReadEvidence::from_record(r, qpos, &primers));
            }
        }
    }

    #[test]
    fn unanchored_amplicon_overhangs_collapse_and_do_not_hide_strand_bias() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        let primers = [(30u64, 55u64), (350u64, 375u64)];
        let make_read = |pos: i64, len: u32, rev: bool| {
            let mut r = Record::new();
            let cig = CigarString(vec![Cigar::Match(len)]);
            r.set(b"r", Some(&cig), &vec![b'A'; len as usize], &vec![30u8; len as usize]);
            r.set_pos(pos);
            if rev {
                r.set_flags(0x10);
            }
            r
        };
        // Anchored at both ends -> non-zero amplicon stratum; overhang past right primer -> stratum 0.
        let anchored = make_read(32, 340, false);
        let overhang = make_read(32, 360, false); // end=392 (> 375 + 5)
        let ev_anch = ReadEvidence::from_record(&anchored, 100, &primers);
        let ev_ov = ReadEvidence::from_record(&overhang, 100, &primers);
        assert_ne!(ev_anch.stratum, 0);
        assert_eq!(ev_ov.stratum, 0);

        // One-stranded overhang alt reads + balanced interior reads: pooled strand test catches bias.
        let mut st = StrandTable::default();
        for _ in 0..50 {
            st.add(ev_anch.stratum, false, false);
            st.add(ev_anch.stratum, true, false);
        }
        for _ in 0..40 {
            st.add(0, false, false);
            st.add(0, false, true);
        }
        let res = st.test();
        assert!(res.p < 1e-6 && res.sor > 3.0, "p={} sor={}", res.p, res.sor);

        // Without --primers (single stratum 0): still tests normally.
        let mut single = StrandTable::default();
        for _ in 0..50 {
            single.add(0, false, false);
            single.add(0, true, false);
        }
        for _ in 0..20 {
            single.add(0, false, true);
        }
        let res_single = single.test();
        assert!(res_single.p < 1e-4 && res_single.sor > 3.0);
    }

    #[test]
    fn many_primers_do_not_overflow_or_alias_stratum() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        let primers: Vec<(u64, u64)> = (0..66_000u64)
            .map(|i| (i * 100, i * 100 + 25))
            .collect();
        let seq = vec![b'A'; 125];
        let qual = vec![30u8; 125];
        let make = |pos: i64, len: u32| {
            let mut r = Record::new();
            let cig = CigarString(vec![Cigar::Match(len)]);
            r.set(b"r", Some(&cig), &seq, &qual);
            r.set_pos(pos);
            r
        };
        let r1 = make(0, 125); // primers 1 and 2
        let r2 = make(65_900 * 100, 125); // primers 65901 and 65902
        let ev1 = ReadEvidence::from_record(&r1, 0, &primers);
        let ev2 = ReadEvidence::from_record(&r2, 65_900 * 100, &primers);
        assert_eq!(ev1.stratum, 66_001 + 2);
        assert_eq!(ev2.stratum, 65_901 * 66_001 + 65_902);
        assert_ne!(ev1.stratum, ev2.stratum);
    }
}
