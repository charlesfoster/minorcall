//! Evidence that an alternate allele is an artefact rather than a variant:
//! strand effect size, independence of the supporting molecules, their position
//! along the read, amplicon balance, and nearby indels.
//!
//! Everything here describes alternate molecules relative to the other
//! molecules at the same site, so thresholds stay valid for amplicon libraries
//! where many fragments legitimately share coordinates. Tests that need a null
//! distribution (fragment diversity, distance from the read end) draw it from
//! the site's own non-alternate molecules with a fixed-seed Monte Carlo, so
//! output does not depend on thread count.

use anyhow::{anyhow, bail, Context, Result};
use rust_htslib::bam::record::Record;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

/// Indel-context window in reference bases.
pub const NEAR_INDEL_WINDOW: i64 = 5;
/// Distance from the alignment end is capped here; farther bases are "interior".
const END_CAP: u16 = 75;
/// A read lying this far outside an amplicon still belongs to it (soft clips,
/// primer trimming differences).
const AMPLICON_TOLERANCE: i64 = 10;
/// Monte Carlo draws; the smallest reportable p-value is 1 / (draws + 1).
const DRAWS: usize = 2_000;
/// The pool must offer at least this many molecules for a Monte Carlo null.
const MIN_POOL: usize = 20;

/// How the strand test combines the Fisher p-value and the GATK SOR effect size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrandTest {
    /// Fisher p-value below `strand_alpha` (the original behaviour).
    Fisher,
    /// SOR above `sor_max`, ignoring the p-value.
    Sor,
    /// Both: a significant imbalance that is also large.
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

/// Which artefact filters are applied. A filter that is off still has its
/// INFO evidence computed whenever the evidence is available.
#[derive(Clone, Debug)]
pub struct ArtifactConfig {
    pub strand_test: StrandTest,
    /// SOR above this counts as a large strand imbalance.
    pub sor_max: f64,
    /// Fragment-diversity filter (LOW_INDEPENDENT_SUPPORT) on or off.
    pub independence_filter: bool,
    pub independence_alpha: f64,
    /// Read-position filter (READ_POSITION_BIAS) on or off.
    pub position_filter: bool,
    pub position_alpha: f64,
    /// Alternate molecules must lie this fraction or less of the pool's mean
    /// distance from the read end.
    pub position_ratio: f64,
    /// Amplicon-balance filter (AMPLICON_BIAS); needs `amplicons`.
    pub amplicon_filter: bool,
    pub amplicon_alpha: f64,
    /// The weakest amplicon's alternate fraction must be at most this fraction
    /// of the strongest's.
    pub amplicon_ratio: f64,
    /// Assignable molecules an amplicon needs before it takes part.
    pub amplicon_min_molecules: usize,
    /// An allele carried by more than this fraction of the strongest
    /// amplicon's molecules is a variant that the other amplicon lost (for
    /// example to a primer-site mutation), not amplicon-specific noise.
    pub amplicon_max_af: f64,
    /// Amplicon intervals or an ARTIC-style primer scheme (BED).
    pub amplicons: Option<PathBuf>,
}

impl Default for ArtifactConfig {
    fn default() -> Self {
        Self {
            strand_test: StrandTest::Fisher,
            sor_max: 6.0,
            independence_filter: false,
            independence_alpha: 0.001,
            position_filter: false,
            position_alpha: 0.001,
            position_ratio: 0.5,
            amplicon_filter: false,
            amplicon_alpha: 0.001,
            amplicon_ratio: 0.2,
            amplicon_min_molecules: 20,
            amplicon_max_af: 0.5,
            amplicons: None,
        }
    }
}

impl ArtifactConfig {
    pub fn validate(&self) -> Result<()> {
        for (name, alpha) in [
            ("independence", self.independence_alpha),
            ("position", self.position_alpha),
            ("amplicon", self.amplicon_alpha),
        ] {
            if !(alpha > 0.0 && alpha <= 1.0) {
                bail!("{name} alpha must be in (0, 1]");
            }
        }
        if !(self.sor_max.is_finite() && self.sor_max > 0.0) {
            bail!("sor-max must be positive");
        }
        let in_unit = |x: f64| x > 0.0 && x <= 1.0;
        if !in_unit(self.position_ratio)
            || !in_unit(self.amplicon_ratio)
            || !in_unit(self.amplicon_max_af)
        {
            bail!("position and amplicon ratios must be in (0, 1]");
        }
        if self.amplicon_filter && self.amplicons.is_none() {
            bail!("the amplicon filter needs --amplicons");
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

    pub fn any_filter(&self) -> bool {
        self.independence_filter || self.position_filter || self.amplicon_filter
    }
}

/// GATK's strand odds ratio: the symmetric odds ratio of the reference/alternate
/// by forward/reverse table (each cell plus one), penalised when the reference
/// is more balanced than the alternate. Independent of depth, unlike a p-value.
pub fn strand_odds_ratio(ref_fw: usize, ref_rv: usize, alt_fw: usize, alt_rv: usize) -> f64 {
    let (a, b, c, d) = (
        ref_fw as f64 + 1.0,
        ref_rv as f64 + 1.0,
        alt_fw as f64 + 1.0,
        alt_rv as f64 + 1.0,
    );
    let ratio = (a * d) / (b * c);
    let symmetric = ratio + 1.0 / ratio;
    let ref_ratio = a.min(b) / a.max(b);
    let alt_ratio = c.min(d) / c.max(d);
    symmetric.ln() + ref_ratio.ln() - alt_ratio.ln()
}

/// What one aligned base says about independence, position and context.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ReadEvidence {
    /// Fragment (template) extent, zero-based half-open. The read's own
    /// extent when it is unpaired or its mate is unavailable.
    pub frag: (i64, i64),
    /// Aligned bases from this base to the nearer end of the alignment,
    /// excluding soft clips, capped at 75.
    pub end_distance: u16,
    /// An insertion or deletion in this read lies within [`NEAR_INDEL_WINDOW`]
    /// bases of the site.
    pub near_indel: bool,
}

impl ReadEvidence {
    /// `site` is the zero-based reference position of the base at `qpos`.
    pub fn from_record(rec: &Record, qpos: usize, site: i64) -> Self {
        let start = rec.pos();
        let mut ref_pos = start;
        let (mut lead, mut trail) = (0i64, 0i64);
        let mut near = false;
        let cigar = rec.raw_cigar();
        for (i, &op) in cigar.iter().enumerate() {
            let len = (op >> 4) as i64;
            match op & 0xf {
                0 | 7 | 8 | 3 => ref_pos += len,
                1 => {
                    near |= site >= ref_pos - 1 - NEAR_INDEL_WINDOW
                        && site <= ref_pos + NEAR_INDEL_WINDOW
                }
                2 => {
                    near |= site + NEAR_INDEL_WINDOW >= ref_pos
                        && site - NEAR_INDEL_WINDOW < ref_pos + len;
                    ref_pos += len;
                }
                4 if i == 0 => lead = len,
                4 => trail = len,
                _ => (),
            }
        }
        let query_len = rec.seq_len() as i64;
        let from_start = qpos as i64 - lead;
        let from_end = query_len - trail - 1 - qpos as i64;
        let end_distance = from_start.min(from_end).clamp(0, END_CAP as i64) as u16;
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
        Self {
            frag,
            end_distance,
            near_indel: near,
        }
    }
}

type PrimerPair = (Option<i64>, Option<i64>);

/// Amplicon intervals per contig, zero-based half-open and sorted by start.
#[derive(Default, Debug)]
pub struct Amplicons {
    by_contig: HashMap<String, Vec<Amplicon>>,
    /// Primer names ignored because no partner defines an amplicon.
    pub unpaired_primers: usize,
}

#[derive(Clone, Debug)]
pub struct Amplicon {
    pub start: i64,
    pub end: i64,
    pub name: String,
}

/// Strip the primer role from a name: `nCoV-2019_12_LEFT` and `x_12_RIGHT_alt1`
/// both give the amplicon key `nCoV-2019_12`.
fn amplicon_key(name: &str) -> String {
    let mut key = name;
    if let Some(i) = key.rfind("_alt") {
        if key[i + 4..].chars().all(|c| c.is_ascii_digit()) {
            key = &key[..i];
        }
    }
    for suffix in ["_LEFT", "_RIGHT", "_F", "_R"] {
        if let Some(stripped) = key.strip_suffix(suffix) {
            return stripped.to_owned();
        }
    }
    key.to_owned()
}

impl Amplicons {
    /// Read amplicon intervals (BED3/BED4: start and end of the whole
    /// amplicon, primers included) or an ARTIC-style six-column primer
    /// scheme, whose `+` and `-` primers sharing a name (less `_LEFT`/`_RIGHT`
    /// or `_F`/`_R`, and `_alt`) are paired into amplicons spanning the
    /// outermost primer coordinates.
    pub fn read(path: &Path, reference: &HashMap<String, Vec<u8>>) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("opening BED {}", path.display()))?;
        let mut plain: HashMap<String, Vec<Amplicon>> = HashMap::new();
        // contig -> key -> (left start, right end)
        let mut scheme: HashMap<String, HashMap<String, PrimerPair>> = HashMap::new();
        for (line_no, line) in BufReader::new(file).lines().enumerate() {
            let line = line?;
            let line = line.trim();
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                continue;
            }
            let at = || format!("{}:{}", path.display(), line_no + 1);
            let fields: Vec<_> = line.split_whitespace().collect();
            if fields.len() < 3 {
                bail!("{}: BED requires at least three columns", at());
            }
            let len = reference
                .get(fields[0])
                .ok_or_else(|| anyhow!("{}: BED contig {} absent from FASTA", at(), fields[0]))?
                .len() as i64;
            let start: i64 = fields[1]
                .parse()
                .with_context(|| format!("{}: invalid BED start", at()))?;
            let end: i64 = fields[2]
                .parse()
                .with_context(|| format!("{}: invalid BED end", at()))?;
            if start < 0 || start >= end || end > len {
                bail!("{}: BED interval outside contig or empty", at());
            }
            let strand = fields.get(5).copied();
            if let (Some(name), Some(s @ ("+" | "-"))) = (fields.get(3), strand) {
                let entry = scheme
                    .entry(fields[0].to_owned())
                    .or_default()
                    .entry(amplicon_key(name))
                    .or_default();
                if s == "+" {
                    entry.0 = Some(entry.0.map_or(start, |x| x.min(start)));
                } else {
                    entry.1 = Some(entry.1.map_or(end, |x| x.max(end)));
                }
            } else {
                let name = fields.get(3).map_or_else(
                    || format!("{}:{}-{}", fields[0], start + 1, end),
                    |n| (*n).to_owned(),
                );
                plain
                    .entry(fields[0].to_owned())
                    .or_default()
                    .push(Amplicon { start, end, name });
            }
        }
        let mut by_contig = plain;
        let mut unpaired_primers = 0;
        for (contig, keys) in scheme {
            for (key, (left, right)) in keys {
                match (left, right) {
                    (Some(start), Some(end)) if start < end => {
                        by_contig.entry(contig.clone()).or_default().push(Amplicon {
                            start,
                            end,
                            name: key,
                        });
                    }
                    // A primer without its partner (an alternate or stray
                    // entry) cannot define an amplicon.
                    _ => unpaired_primers += 1,
                }
            }
        }
        if by_contig.values().all(Vec::is_empty) {
            bail!("{}: no amplicons found", path.display());
        }
        for list in by_contig.values_mut() {
            list.sort_by(|a, b| (a.start, a.end, &a.name).cmp(&(b.start, b.end, &b.name)));
        }
        Ok(Self {
            by_contig,
            unpaired_primers,
        })
    }

    pub fn is_empty(&self) -> bool {
        self.by_contig.is_empty()
    }

    pub fn len(&self) -> usize {
        self.by_contig.values().map(Vec::len).sum()
    }

    pub fn from_intervals(contig: &str, intervals: &[(i64, i64)]) -> Self {
        let mut list: Vec<_> = intervals
            .iter()
            .enumerate()
            .map(|(i, &(start, end))| Amplicon {
                start,
                end,
                name: format!("amp{}", i + 1),
            })
            .collect();
        list.sort_by_key(|a| (a.start, a.end));
        Self {
            by_contig: HashMap::from([(contig.to_owned(), list)]),
            unpaired_primers: 0,
        }
    }

    /// The only amplicon that can contain a fragment, or `None` when none or
    /// several can (a fragment inside an overlap cannot be told apart).
    fn unique(&self, list: &[Amplicon], frag: (i64, i64)) -> Option<usize> {
        let mut found = None;
        let upper = list.partition_point(|a| a.start <= frag.0 + AMPLICON_TOLERANCE);
        for (i, a) in list[..upper].iter().enumerate().rev() {
            if frag.0 >= a.start - AMPLICON_TOLERANCE && frag.1 <= a.end + AMPLICON_TOLERANCE {
                if found.is_some() {
                    return None;
                }
                found = Some(i);
            }
        }
        found
    }
}

/// Alternate and other molecules that only one amplicon can explain.
#[derive(Clone, Debug, PartialEq)]
pub struct AmpCount {
    pub name: String,
    pub alt: usize,
    pub other: usize,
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
    /// Alternate molecules with an indel nearby, and the same among the pool.
    pub near_indel_alt: usize,
    pub near_indel_pool: usize,
    pub amplicons: Vec<AmpCount>,
    pub amplicon_p: Option<f64>,
    pub amplicon_flag: bool,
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
/// observed, drawn from the pool.
fn position_p(alt: &[&ReadEvidence], pool: &[&ReadEvidence], rng: &mut Rng) -> (f64, f64, f64) {
    let total: u64 = alt.iter().map(|e| e.end_distance as u64).sum();
    let mean = total as f64 / alt.len() as f64;
    if pool.len() < MIN_POOL {
        return (mean, mean, 1.0);
    }
    let distances: Vec<u16> = pool.iter().map(|e| e.end_distance).collect();
    let pool_mean = distances.iter().map(|&d| d as f64).sum::<f64>() / distances.len() as f64;
    let mut hits = 0;
    for _ in 0..DRAWS {
        let sum: u64 = (0..alt.len())
            .map(|_| distances[rng.below(distances.len())] as u64)
            .sum();
        hits += (sum <= total) as usize;
    }
    (mean, pool_mean, (1 + hits) as f64 / (DRAWS + 1) as f64)
}

/// Compare the alternate fraction between amplicons that each have enough
/// molecules that only they can explain.
fn amplicon_balance(counts: &[AmpCount], cfg: &ArtifactConfig) -> (Option<f64>, bool) {
    let usable: Vec<_> = counts
        .iter()
        .filter(|c| c.alt + c.other >= cfg.amplicon_min_molecules)
        .collect();
    if usable.len() < 2 {
        return (None, false);
    }
    let fraction = |c: &&AmpCount| c.alt as f64 / (c.alt + c.other) as f64;
    let high = usable
        .iter()
        .max_by(|a, b| fraction(a).total_cmp(&fraction(b)))
        .unwrap();
    let low = usable
        .iter()
        .min_by(|a, b| fraction(a).total_cmp(&fraction(b)))
        .unwrap();
    let p = crate::stats::fisher_two_sided(high.other, high.alt, low.other, low.alt);
    let flag = p < cfg.amplicon_alpha
        && fraction(low) <= cfg.amplicon_ratio * fraction(high)
        && fraction(high) <= cfg.amplicon_max_af;
    (Some(p), flag)
}

/// Assess one alternate allele against the other molecules at its site.
pub fn assess(
    cfg: &ArtifactConfig,
    amplicons: &Amplicons,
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
    let counts = match amplicons.by_contig.get(contig) {
        Some(list) => {
            let mut table: Vec<(usize, usize)> = vec![(0, 0); list.len()];
            for (group, is_alt) in [(alt, true), (pool, false)] {
                for e in group {
                    if let Some(i) = amplicons.unique(list, e.frag) {
                        if is_alt {
                            table[i].0 += 1;
                        } else {
                            table[i].1 += 1;
                        }
                    }
                }
            }
            table
                .into_iter()
                .enumerate()
                .filter(|(_, (a, o))| a + o > 0)
                .map(|(i, (alt, other))| AmpCount {
                    name: list[i].name.clone(),
                    alt,
                    other,
                })
                .collect()
        }
        None => Vec::new(),
    };
    let (amplicon_p, amplicon_flag) = amplicon_balance(&counts, cfg);
    Assessment {
        distinct_fragments,
        fragment_p,
        mean_end_distance,
        pool_end_distance,
        position_p,
        near_indel_alt: alt.iter().filter(|e| e.near_indel).count(),
        near_indel_pool: pool.iter().filter(|e| e.near_indel).count(),
        amplicons: counts,
        amplicon_p,
        amplicon_flag,
    }
}

impl Assessment {
    /// Artefact filters this evidence triggers under `cfg`.
    pub fn filters(&self, cfg: &ArtifactConfig) -> Vec<&'static str> {
        let mut out = Vec::new();
        if cfg.independence_filter && self.fragment_p < cfg.independence_alpha {
            out.push("LOW_INDEPENDENT_SUPPORT");
        }
        if cfg.position_filter
            && self.position_p < cfg.position_alpha
            && self.mean_end_distance <= cfg.position_ratio * self.pool_end_distance
        {
            out.push("READ_POSITION_BIAS");
        }
        if cfg.amplicon_filter && self.amplicon_flag {
            out.push("AMPLICON_BIAS");
        }
        out
    }

    /// INFO text for the evidence; `snv` adds the nearby-indel counts, which
    /// are meaningless at an indel's own anchor.
    pub fn info(&self, snv: bool, with_amplicons: bool) -> String {
        let mut s = format!(
            "NFRAG={};FRAGP={:.4e};ENDD={:.2};ENDB={:.2};ENDP={:.4e}",
            self.distinct_fragments,
            self.fragment_p,
            self.mean_end_distance,
            self.pool_end_distance,
            self.position_p
        );
        if snv {
            s.push_str(&format!(
                ";NEARINDEL={},{}",
                self.near_indel_alt, self.near_indel_pool
            ));
        }
        if with_amplicons {
            let table = if self.amplicons.is_empty() {
                ".".to_owned()
            } else {
                self.amplicons
                    .iter()
                    .map(|c| format!("{}|{}|{}", c.name, c.alt, c.other))
                    .collect::<Vec<_>>()
                    .join("/")
            };
            s.push_str(&format!(";AMPCOUNT={table}"));
            if let Some(p) = self.amplicon_p {
                s.push_str(&format!(";AMPP={p:.4e}"));
            }
        }
        s
    }
}

pub const INFO_HEADER: &[(&str, &str, &str, &str)] = &[
    ("SOR", "A", "Float", "GATK strand odds ratio of the alternate against the other molecules; large values mean a strong strand imbalance regardless of depth"),
    ("NFRAG", "A", "Integer", "Distinct fragment coordinates among the alternate molecules"),
    ("FRAGP", "A", "Float", "Probability that as few distinct fragment coordinates arise when the same number of non-alternate molecules is drawn at random; small values mean duplicate-like support"),
    ("ENDD", "A", "Float", "Mean aligned-base distance of the alternate base from the nearer alignment end, capped at 75"),
    ("ENDB", "A", "Float", "Mean aligned-base distance from the nearer alignment end among the non-alternate molecules, capped at 75"),
    ("ENDP", "A", "Float", "One-sided probability that random non-alternate molecules lie as near the alignment ends as the alternate molecules do"),
    ("NEARINDEL", "2", "Integer", "Alternate molecules and non-alternate molecules with an insertion or deletion within 5 bp of the site"),
    ("AMPCOUNT", "A", "String", "Amplicons that alone explain some molecules, as name|alternate|other separated by slashes; molecules inside an overlap are not assigned"),
    ("AMPP", "A", "Float", "Fisher p-value comparing the alternate fraction of the highest and lowest amplicon among those with enough assignable molecules"),
];

pub const FILTER_HEADER: &[(&str, &str)] = &[
    ("LOW_INDEPENDENT_SUPPORT", "Alternate molecules share fragment coordinates more than random molecules at this site would"),
    ("READ_POSITION_BIAS", "Alternate bases lie significantly nearer the alignment ends than other molecules' bases"),
    ("AMPLICON_BIAS", "The alternate fraction differs strongly between amplicons that cover the site"),
];

#[cfg(test)]
mod tests {
    use super::*;

    fn ev(start: i64, end: i64, end_distance: u16) -> ReadEvidence {
        ReadEvidence {
            frag: (start, end),
            end_distance,
            near_indel: false,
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
        assert!(cfg.strand_flag(1e-5, 1.0, 0.001));
        cfg.strand_test = StrandTest::Both;
        assert!(!cfg.strand_flag(1e-5, 1.0, 0.001));
        assert!(cfg.strand_flag(1e-5, 7.0, 0.001));
        assert!(!cfg.strand_flag(0.5, 7.0, 0.001));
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
    fn plain_intervals_and_primer_schemes_give_amplicons() {
        let dir = std::env::temp_dir().join(format!("minorcall-amp-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let reference = HashMap::from([("c".to_owned(), vec![b'A'; 1000])]);
        let scheme = dir.join("scheme.bed");
        std::fs::write(
            &scheme,
            "c\t10\t30\tp_1_LEFT\tpool1\t+\nc\t290\t310\tp_1_RIGHT\tpool1\t-\nc\t200\t225\tp_2_LEFT\tpool2\t+\nc\t190\t210\tp_2_LEFT_alt1\tpool2\t+\nc\t480\t500\tp_2_RIGHT\tpool2\t-\n",
        )
        .unwrap();
        let amplicons = Amplicons::read(&scheme, &reference).unwrap();
        let list = &amplicons.by_contig["c"];
        assert_eq!(
            list.iter()
                .map(|a| (a.start, a.end, a.name.as_str()))
                .collect::<Vec<_>>(),
            vec![(10, 310, "p_1"), (190, 500, "p_2")]
        );
        let plain = dir.join("plain.bed");
        std::fs::write(&plain, "c\t0\t300\ta\nc\t200\t500\n").unwrap();
        assert_eq!(Amplicons::read(&plain, &reference).unwrap().len(), 2);
        // A primer without a partner is ignored and counted.
        let unpaired = dir.join("unpaired.bed");
        std::fs::write(
            &unpaired,
            "c\t10\t30\tp_1_LEFT\tpool1\t+\nc\t290\t310\tp_1_RIGHT\tpool1\t-\nc\t400\t420\tq_9_RIGHT\tpool1\t-\n",
        )
        .unwrap();
        let loaded = Amplicons::read(&unpaired, &reference).unwrap();
        assert_eq!((loaded.len(), loaded.unpaired_primers), (1, 1));
        let none = dir.join("none.bed");
        std::fs::write(&none, "c\t10\t30\tp_1_LEFT\tpool1\t+\n").unwrap();
        assert!(Amplicons::read(&none, &reference).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn only_fragments_outside_the_overlap_are_assigned() {
        let amplicons = Amplicons::from_intervals("c", &[(0, 300), (200, 500)]);
        let list = &amplicons.by_contig["c"];
        assert_eq!(amplicons.unique(list, (0, 300)), Some(0));
        assert_eq!(amplicons.unique(list, (220, 280)), None); // in the overlap
        assert_eq!(amplicons.unique(list, (150, 290)), Some(0));
        assert_eq!(amplicons.unique(list, (210, 480)), Some(1));
        assert_eq!(amplicons.unique(list, (100, 400)), None); // spans both
    }

    #[test]
    fn amplicon_balance_flags_one_sided_support_only() {
        let cfg = ArtifactConfig {
            amplicon_filter: true,
            amplicons: Some(PathBuf::from("x")),
            ..Default::default()
        };
        let table = |a1: usize, o1, a2, o2| {
            vec![
                AmpCount {
                    name: "a".into(),
                    alt: a1,
                    other: o1,
                },
                AmpCount {
                    name: "b".into(),
                    alt: a2,
                    other: o2,
                },
            ]
        };
        // Same fraction in both amplicons: a real variant.
        assert!(!amplicon_balance(&table(10, 290, 9, 291), &cfg).1);
        // All in one amplicon, none in the other.
        assert!(amplicon_balance(&table(20, 280, 0, 300), &cfg).1);
        // One amplicon only: no test, nothing penalised.
        let single = vec![AmpCount {
            name: "a".into(),
            alt: 20,
            other: 280,
        }];
        assert_eq!(amplicon_balance(&single, &cfg), (None, false));
        // A variant most molecules of one amplicon carry is dropout in the
        // other amplicon, not noise.
        assert!(!amplicon_balance(&table(280, 20, 0, 300), &cfg).1);
        // An amplicon with too few assignable molecules does not take part.
        assert_eq!(amplicon_balance(&table(20, 280, 0, 5), &cfg), (None, false));
    }
}
