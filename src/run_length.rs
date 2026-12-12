//! Long reads: how the length of a homopolymer run reads back, learned from the sample.
//!
//! Nanopore reads often show a run one or two bases shorter or longer than it is, so a real indel
//! in a run is shown exactly by only some of its reads (badread R9.4.1: about a third of the reads
//! of a run of five that gained a base show six), and the read comparison measures it low. For
//! each base and run length, the sample's runs that do not look variant give the distribution of
//! the length the reads show (the kernel), cross-fitted over reference blocks so that no run sets
//! its own. At a run with a candidate, the shares of the true lengths L-2..L+2 among the molecules
//! are estimated by EM from every read spanning the run, each read's length being a draw from the
//! kernel of its molecule's true length. A read's length at a run is the number of the run's base
//! it shows between the reference bases either side, where it shows those exactly; the same way at
//! the runs that train the kernel and at the candidates. The estimate gives the allele fraction a
//! homopolymer indel has once the reads' length errors are accounted for (a fixed insertion that
//! only 27% of the reads show exactly measures about 0.6 to 1.0), and a likelihood ratio against
//! that length having no molecules.

use crate::error_model::{fold_of, FOLDS};
use crate::indel::Event;

/// Length changes counted, up to this many bases either way.
const MAX_SLIP: usize = 6;
const BINS: usize = 2 * MAX_SLIP + 1;
/// Kernels are fitted for runs of 1 to this many bases; longer true lengths use the last.
const MAX_RUN: usize = 12;
/// Reference bases either side of a run that a read must show exactly, besides the run's own
/// neighbours, for its length there to count: a substitution beside a run (a real one turns the
/// end of a run into another base) or an error there leaves the length unclear.
const EDGE: usize = 2;
/// A run is modelled only where the length can be read on at least this share of the reads
/// spanning it, relative to the median share over the sample's runs. Where a substitution the
/// sample carries lies in or beside the run, only reads with an error there show it cleanly, and
/// those mostly show it shorter (a fixed SNV in a run of two: 22 of 500 reads, most of them one
/// base short).
const MIN_READ_SHARE: f64 = 0.6;
/// Shortest reference run a candidate is measured at.
const MIN_RUN: usize = 2;
/// True lengths considered: the reference length and this many bases either side.
const SPREAD: usize = 3;
const COMPONENTS: usize = 2 * SPREAD + 1;
/// Smallest probability of a length change the kernel allows.
const FLOOR: f64 = 1e-5;
/// A run is left out of the kernel where some length change is shown by this much more of its reads
/// than the pooled kernel predicts: it may carry a real indel.
const EXCLUDE_EXCESS: f64 = 0.2;
/// A length's pooled kernel is pulled towards length-1 with the weight of this many runs;
/// shorter runs are systematically cleaner, so keep the cross-length pull light.
const PRIOR_PARENT_SITES: f64 = 2.0;
/// A base's kernel is pulled towards its same-length pooled parent with the weight of this many runs.
const PRIOR_SITES: f64 = 10.0;
const PRIOR_READS: f64 = 200.0;

/// Reads spanning one run, by the length change they show (index `MAX_SLIP + change`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct RunReads {
    counts: [u32; BINS],
}

impl RunReads {
    fn total(&self) -> u64 {
        self.counts.iter().map(|&n| u64::from(n)).sum()
    }
}

pub(crate) struct Run {
    start: usize,
    base: usize,
    len: usize,
    reads: RunReads,
    /// Reads whose alignment spans the run with flanks, whether or not their length was read.
    spanning: u32,
}

/// Kernel per base and run length: probability of each length change.
type Kernels = Vec<[[f64; BINS]; MAX_RUN + 1]>;

/// What the run-length model says about one candidate.
#[derive(Clone, Copy, Debug)]
pub(crate) struct RunEvidence {
    /// Estimated share of molecules with the candidate's run length.
    pub(crate) af: f64,
    /// Twice the log-likelihood gain from letting that length have molecules.
    pub(crate) lr: f64,
    /// The most common true length other than the candidate's: its estimated share and its change
    /// from the reference length (0 for the reference).
    pub(crate) dominant: (f64, i32),
    /// The share a minor allele of this length change needs at a run of this length.
    pub(crate) minor_af: f64,
    /// Whether the reference kernel at this run length emits the reference length more often than
    /// the candidate's length change; when not, the pore's own modal error matches the allele.
    pub(crate) identifiable: bool,
    /// The reference length of the run.
    pub(crate) run_len: usize,
}

impl RunEvidence {
    /// Whether the reads' run lengths alone carry the allele: the pore must read reference runs of
    /// this length as their own length more often than as the candidate's, and the run-length
    /// estimate must beat the null tail (`minor_af`) or put a clear majority (at least `MAJOR_AF`
    /// and twice the runner-up length) at the candidate's length.
    /// Runs longer than `MINOR_MAX_RUN` (up to the kernels' `MAX_RUN`): reads show a true indel
    /// at a fraction of its share there, so a platform can let the run-length estimate decide at a
    /// lower share and likelihood ratio than [`RunEvidence::carries`] (`PlatformTuning::long_run_*`).
    pub(crate) fn carries_long_run(&self, min_af: f64, min_lr: f64) -> bool {
        self.run_len > MINOR_MAX_RUN && self.identifiable && self.lr >= min_lr && self.af >= min_af
    }

    pub(crate) fn carries(&self) -> bool {
        self.identifiable
            && self.lr >= MIN_LR
            && (self.af >= self.minor_af
                || (self.af >= MAJOR_AF && self.af >= 2.0 * self.dominant.0))
    }
}

pub(crate) struct RunLengthModel {
    /// Per fold, fitted on the other folds.
    kernels: Vec<Kernels>,
    /// Runs of each contig, sorted by start, and at each the estimated shares of the true lengths
    /// with the log-likelihood.
    runs: Vec<Vec<Run>>,
    shares: Vec<Vec<([f64; COMPONENTS], f64)>>,
    /// Per held-out fold, length change and run-length class, the [`NULL_QUANTILE`] of its
    /// estimated share at other-fold runs whose molecules mostly have the reference length
    /// (1 where too few training runs say).
    tails: Vec<[[f64; LENGTH_CLASSES]; COMPONENTS]>,
    block_bp: u64,
}

/// Run-length classes of the spread: 2, 3, and 4 or more bases.
const LENGTH_CLASSES: usize = 3;

fn length_class(len: usize) -> usize {
    len.clamp(MIN_RUN, MIN_RUN + LENGTH_CLASSES - 1) - MIN_RUN
}

/// The spread of a class is measured over at least this many runs.
const MIN_NULL_RUNS: usize = 50;
pub(crate) const NULL_QUANTILE: f64 = 0.99;
/// Without a control, a one- or two-base indel in a run passes on the run-length estimate when the
/// candidate's length has at least [`MAJOR_AF`] of the molecules, or [`MINOR_AF`] (two-base runs) /
/// [`MINOR_AF_RUN3`] (three-to-six-base runs) and [`TAIL_FACTOR`] times the spread of its class in a
/// run of at most [`MINOR_MAX_RUN`] bases, with a likelihood ratio of at least [`MIN_LR`].
pub(crate) const MAJOR_AF: f64 = 0.5;
pub(crate) const MINOR_AF: f64 = 0.15;
pub(crate) const MINOR_AF_RUN3: f64 = 0.05;
pub(crate) const TAIL_FACTOR: f64 = 2.5;
pub(crate) const MIN_LR: f64 = 60.0;
/// Longer runs stutter more than the spread of their class (4 or more bases) shows: there only
/// [`MAJOR_AF`] passes.
pub(crate) const MINOR_MAX_RUN: usize = 6;

fn base_of(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn base_letter(i: usize) -> u8 {
    b"ACGT"[i]
}

/// The run of one base starting at `start` (the first base of its run), and its length.
fn run_at(seq: &[u8], start: usize) -> Option<(usize, usize)> {
    let base = base_of(*seq.get(start)?)?;
    if start > 0 && base_of(seq[start - 1]) == Some(base) {
        return None;
    }
    let len = seq[start..]
        .iter()
        .take_while(|&&b| base_of(b) == Some(base))
        .count();
    Some((base, len))
}

/// The run a left-aligned one- to three-base homopolymer indel changes, and the change. A deletion
/// of a whole run is not a change of its length, and three-base changes are modelled only in runs
/// of at least four bases.
fn run_change(event: &Event, seq: &[u8]) -> Option<(usize, usize, i32)> {
    let bases = event.bases();
    if bases.is_empty()
        || bases.len() > SPREAD
        || bases.iter().any(|&b| !b.eq_ignore_ascii_case(&bases[0]))
    {
        return None;
    }
    let (base, len) = run_at(seq, event.start)?;
    if base_of(bases[0]) != Some(base) || !(MIN_RUN..=MAX_RUN).contains(&len) {
        return None;
    }
    if bases.len() == 3 && len <= 3 {
        return None;
    }
    if !event.is_insertion() && len <= bases.len() {
        return None;
    }
    let k = bases.len() as i32;
    Some((base, len, if event.is_insertion() { k } else { -k }))
}

/// Shift a kernel to a run of `len` (no run loses more bases than it has) and normalise it.
fn fitted_to(mut k: [f64; BINS], len: usize) -> [f64; BINS] {
    for (i, v) in k.iter_mut().enumerate() {
        let change = i as i64 - MAX_SLIP as i64;
        if change < -(len as i64) {
            *v = 0.0;
        } else {
            *v = v.max(FLOOR);
        }
    }
    let sum: f64 = k.iter().sum();
    k.map(|v| v / sum)
}

/// Shrink counts towards a prior kernel, with the weight of `prior_sites` runs at their depth.
fn shrunk(
    counts: &[f64; BINS],
    sites: u64,
    prior: &[f64; BINS],
    len: usize,
    prior_sites: f64,
) -> [f64; BINS] {
    let reads: f64 = counts.iter().sum();
    let weight = PRIOR_READS.max(prior_sites * reads / sites.max(1) as f64);
    let mut k = [0.0; BINS];
    for i in 0..BINS {
        k[i] = counts[i] + weight * prior[i];
    }
    fitted_to(k, len)
}

fn kernels(counts: &[[[f64; BINS]; MAX_RUN + 1]; 4], sites: &[[u64; MAX_RUN + 1]; 4]) -> Kernels {
    let mut prior = [0.0; BINS];
    prior[MAX_SLIP] = 0.98;
    prior[MAX_SLIP - 1] = 0.01;
    prior[MAX_SLIP + 1] = 0.01;
    let mut out = vec![[[0.0; BINS]; MAX_RUN + 1]; 4];
    for len in 1..=MAX_RUN {
        let mut pooled = [0.0; BINS];
        let mut pooled_sites = 0;
        for base in 0..4 {
            for i in 0..BINS {
                pooled[i] += counts[base][len][i];
            }
            pooled_sites += sites[base][len];
        }
        let parent = shrunk(
            &pooled,
            pooled_sites,
            &fitted_to(prior, len),
            len,
            PRIOR_PARENT_SITES,
        );
        for base in 0..4 {
            out[base][len] = shrunk(&counts[base][len], sites[base][len], &parent, len, PRIOR_SITES);
        }
        prior = parent;
    }
    out
}

impl RunReads {
    fn add_to(&self, target: &mut [f64; BINS]) {
        for (t, &n) in target.iter_mut().zip(&self.counts) {
            *t += f64::from(n);
        }
    }
}

/// Probability that a molecule with a run of `truth` bases shows `shown` bases.
fn kernel_at(k: &[[f64; BINS]; MAX_RUN + 1], truth: usize, shown: i64) -> f64 {
    let change = shown - truth as i64;
    if change.unsigned_abs() as usize > MAX_SLIP || shown < 0 {
        return FLOOR * FLOOR;
    }
    k[truth.min(MAX_RUN)][(MAX_SLIP as i64 + change) as usize].max(FLOOR * FLOOR)
}

/// Shares of the true lengths `len - SPREAD ..= len + SPREAD` (none below one base, and none for
/// `without`) that best explain the reads, and the log-likelihood.
fn mixture(
    k: &[[f64; BINS]; MAX_RUN + 1],
    len: usize,
    reads: &RunReads,
    without: Option<usize>,
) -> ([f64; COMPONENTS], f64) {
    let allowed: Vec<bool> = (0..COMPONENTS)
        .map(|j| len + j > SPREAD && Some(j) != without)
        .collect();
    // Probability of each shown length under each true length.
    let mut lik = [[0.0; COMPONENTS]; BINS];
    for (i, row) in lik.iter_mut().enumerate() {
        let shown = len as i64 + i as i64 - MAX_SLIP as i64;
        for j in 0..COMPONENTS {
            if allowed[j] {
                row[j] = kernel_at(k, len + j - SPREAD, shown);
            }
        }
    }
    let n: Vec<f64> = reads.counts.iter().map(|&c| f64::from(c)).collect();
    let total: f64 = n.iter().sum();
    let mut pi = [0.0; COMPONENTS];
    let free = allowed.iter().filter(|&&a| a).count() as f64;
    for j in 0..COMPONENTS {
        if allowed[j] {
            pi[j] = if j == SPREAD || !allowed[SPREAD] {
                0.5
            } else {
                0.5 / free
            };
        }
    }
    let norm: f64 = pi.iter().sum();
    pi.iter_mut().for_each(|p| *p /= norm);
    if total <= 0.0 {
        return (pi, 0.0);
    }
    for _ in 0..2000 {
        let mut next = [0.0; COMPONENTS];
        for i in 0..BINS {
            if n[i] == 0.0 {
                continue;
            }
            let mix: f64 = (0..COMPONENTS).map(|j| pi[j] * lik[i][j]).sum();
            for j in 0..COMPONENTS {
                next[j] += n[i] * pi[j] * lik[i][j] / mix;
            }
        }
        next.iter_mut().for_each(|p| *p /= total);
        let change = (0..COMPONENTS)
            .map(|j| (next[j] - pi[j]).abs())
            .fold(0.0, f64::max);
        pi = next;
        if change < 1e-7 {
            break;
        }
    }
    let ll = (0..BINS)
        .filter(|&i| n[i] > 0.0)
        .map(|i| n[i] * (0..COMPONENTS).map(|j| pi[j] * lik[i][j]).sum::<f64>().ln())
        .sum();
    (pi, ll)
}

/// The runs of a chunk that start in `[start, end)`, with no reads counted yet.
pub(crate) fn chunk_runs(seq: &[u8], start: usize, end: usize) -> Vec<Run> {
    let mut runs = Vec::new();
    let mut p = start;
    while p < end.min(seq.len()) {
        let Some((base, len)) = run_at(seq, p) else {
            p += 1;
            continue;
        };
        if len <= MAX_RUN {
            runs.push(Run {
                start: p,
                base,
                len,
                reads: RunReads::default(),
                spanning: 0,
            });
        }
        p += len;
    }
    runs
}

/// The runs (sorted) that lie wholly within the reference stretch `[from, to)`.
pub(crate) fn runs_within(runs: &mut [Run], from: i64, to: i64) -> &mut [Run] {
    let a = runs.partition_point(|r| (r.start as i64) < from);
    let b = runs.partition_point(|r| ((r.start + r.len) as i64) <= to).max(a);
    &mut runs[a..b]
}

/// Per-read primer and split-read junction mask for [`observe`].
pub(crate) struct ReadMask {
    pub(crate) primer_mask: (u64, u64),
    pub(crate) junction: (usize, usize),
}

/// Count, at each of `runs` (sorted) that the read's alignment spans with `flank` aligned bases
/// either side, how many bases of the run's base the read shows between the reference bases on
/// either side of the run, when both are aligned and match and only the run's base lies between.
/// Skips bases at primer ends or beside a split-read join (`mask`).
pub(crate) fn observe(
    runs: &mut [Run],
    record: &rust_htslib::bam::Record,
    seq: &[u8],
    mask: &ReadMask,
    flank: usize,
    query_at: &mut Vec<u32>,
) {
    let first = record.pos().max(0) as usize;
    query_at.clear();
    let mut query = 0u32;
    for &op in record.raw_cigar() {
        let len = op >> 4;
        match op & 0xf {
            0 | 7 | 8 => {
                query_at.extend(query..query + len);
                query += len;
            }
            2 | 3 => query_at.extend(std::iter::repeat_n(u32::MAX, len as usize)),
            1 | 4 => query += len,
            _ => (),
        }
    }
    let end = first + query_at.len();
    let bases = record.seq();
    let from = runs.partition_point(|r| r.start < first + flank.max(EDGE + 1));
    for run in &mut runs[from..] {
        if run.start + run.len + flank > end {
            break;
        }
        let (left, right) = (run.start - 1 - EDGE, run.start + run.len + EDGE);
        let (ql, qr) = (query_at[left - first], query_at[right - first]);
        if crate::bam_io::in_primer_mask(mask.primer_mask, run.start as u64)
            || (ql != u32::MAX && (ql as usize) < mask.junction.0)
            || (qr != u32::MAX && (qr as usize) >= mask.junction.1)
        {
            continue;
        }
        run.spanning += 1;
        if ql == u32::MAX || qr == u32::MAX || (qr as usize) < ql as usize + 2 * EDGE + 1 {
            continue;
        }
        let (ql, qr) = (ql as usize, qr as usize);
        let same = |q: usize, p: usize| bases[q].eq_ignore_ascii_case(&seq[p]);
        let letter = base_letter(run.base);
        if !(0..=EDGE).all(|i| same(ql + i, left + i) && same(qr - i, right - i))
            || !(ql + EDGE + 1..qr - EDGE).all(|q| bases[q].eq_ignore_ascii_case(&letter))
        {
            continue;
        }
        let shown = qr - ql - 1 - 2 * EDGE;
        let change = shown as i64 - run.len as i64;
        if change.unsigned_abs() as usize <= MAX_SLIP {
            run.reads.counts[(MAX_SLIP as i64 + change) as usize] += 1;
        }
    }
}

impl RunLengthModel {
    /// Fit the kernels from the runs of each contig (sorted by start) and the reads counted at them.
    pub(crate) fn fit(runs: Vec<Vec<Run>>, min_depth: usize, block_bp: u64) -> Self {
        let share = |r: &Run| r.reads.total() as f64 / f64::from(r.spanning.max(1));
        let mut shares: Vec<f64> = runs
            .iter()
            .flatten()
            .filter(|r| r.spanning as usize >= min_depth)
            .map(share)
            .collect();
        shares.sort_by(f64::total_cmp);
        let typical = shares.get(shares.len() / 2).copied().unwrap_or(0.0);
        let runs: Vec<Vec<Run>> = runs
            .into_iter()
            .map(|list| {
                list.into_iter()
                    .filter(|r| {
                        r.reads.total() >= min_depth as u64 && share(r) >= MIN_READ_SHARE * typical
                    })
                    .collect()
            })
            .collect();
        let tally = |leave_out: Option<usize>, keep: &dyn Fn(u32, &Run) -> bool| {
            let mut counts = [[[0.0; BINS]; MAX_RUN + 1]; 4];
            let mut sites = [[0u64; MAX_RUN + 1]; 4];
            for (tid, list) in runs.iter().enumerate() {
                for run in list {
                    if Some(fold_of(tid as u32, run.start as u64, block_bp)) == leave_out
                        || !keep(tid as u32, run)
                    {
                        continue;
                    }
                    run.reads.add_to(&mut counts[run.base][run.len]);
                    sites[run.base][run.len] += 1;
                }
            }
            kernels(&counts, &sites)
        };
        // First every run, then without the runs that look variant against that first fit.
        let first = tally(None, &|_, _| true);
        let plain = |_: u32, run: &Run| {
            let total = run.reads.total() as f64;
            let k = &first[run.base][run.len];
            (0..BINS).all(|i| {
                i == MAX_SLIP || f64::from(run.reads.counts[i]) <= (k[i] + EXCLUDE_EXCESS) * total
            })
        };
        let kernels: Vec<Kernels> = (0..FOLDS).map(|f| tally(Some(f), &plain)).collect();
        // How far the estimated share of each length change strays at runs whose molecules have
        // the reference length: the site-to-site spread of the kernel, plus sampling noise.
        let mut strays: [[Vec<(usize, f64)>; LENGTH_CLASSES]; COMPONENTS] = Default::default();
        let mut shares = Vec::with_capacity(runs.len());
        for (tid, list) in runs.iter().enumerate() {
            let mut of_contig = Vec::with_capacity(list.len());
            for run in list {
                if run.len < MIN_RUN {
                    of_contig.push(([0.0; COMPONENTS], 0.0));
                    continue;
                }
                let fold = fold_of(tid as u32, run.start as u64, block_bp);
                let k = &kernels[fold][run.base];
                let (pi, ll) = mixture(k, run.len, &run.reads, None);
                if pi[SPREAD] >= 0.5 {
                    for j in (0..COMPONENTS).filter(|&j| j != SPREAD) {
                        strays[j][length_class(run.len)].push((fold, pi[j]));
                    }
                }
                of_contig.push((pi, ll));
            }
            shares.push(of_contig);
        }
        // Withhold the tested fold's estimated shares from its null tail. Use the same fold
        // assignment as the kernels; the minimum null-run count applies to the training folds.
        let tails = (0..FOLDS)
            .map(|held_out| {
                let mut tails = [[1.0; LENGTH_CLASSES]; COMPONENTS];
                for (j, classes) in strays.iter().enumerate() {
                    for (c, values) in classes.iter().enumerate() {
                        let mut training: Vec<f64> = values
                            .iter()
                            .filter_map(|&(fold, value)| (fold != held_out).then_some(value))
                            .collect();
                        if training.len() >= MIN_NULL_RUNS {
                            training.sort_by(f64::total_cmp);
                            let at = ((training.len() as f64 * NULL_QUANTILE) as usize)
                                .min(training.len() - 1);
                            tails[j][c] = training[at];
                        }
                    }
                }
                tails
            })
            .collect();
        Self {
            kernels,
            runs,
            shares,
            tails,
            block_bp,
        }
    }

    /// The model's view of a one- or two-base homopolymer indel, if it is one at a modelled run.
    pub(crate) fn evidence(&self, tid: u32, event: &Event, seq: &[u8]) -> Option<RunEvidence> {
        let (_, _, change) = run_change(event, seq)?;
        let list = self.runs.get(tid as usize)?;
        let i = list.binary_search_by_key(&event.start, |r| r.start).ok()?;
        Some(self.assess(tid, i, change))
    }

    fn assess(&self, tid: u32, i: usize, change: i32) -> RunEvidence {
        let run = &self.runs[tid as usize][i];
        let fold = fold_of(tid, run.start as u64, self.block_bp);
        let k = &self.kernels[fold][run.base];
        let j = (SPREAD as i32 + change) as usize;
        let (pi, ll) = self.shares[tid as usize][i];
        let (_, ll0) = mixture(k, run.len, &run.reads, Some(j));
        let dominant = (0..COMPONENTS)
            .filter(|&o| o != j)
            .map(|o| (pi[o], o as i32 - SPREAD as i32))
            .fold((0.0, 0), |a, b| if b.0 > a.0 { b } else { a });
        RunEvidence {
            af: pi[j],
            lr: (2.0 * (ll - ll0)).max(0.0),
            dominant,
            minor_af: if run.len <= MINOR_MAX_RUN {
                let floor = if run.len >= 3 {
                    MINOR_AF_RUN3
                } else {
                    MINOR_AF
                };
                floor.max(TAIL_FACTOR * self.tails[fold][j][length_class(run.len)])
            } else {
                MAJOR_AF
            },
            identifiable: k[run.len][MAX_SLIP] > k[run.len][(MAX_SLIP as i32 + change) as usize],
            run_len: run.len,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic_model(tail_len2: f64, tail_len3: f64, tail_len4: f64) -> RunLengthModel {
        let k = vec![[[0.0; BINS]; MAX_RUN + 1]; 4];
        let mut tails = [[0.0; LENGTH_CLASSES]; COMPONENTS];
        for row in &mut tails {
            row[0] = tail_len2;
            row[1] = tail_len3;
            row[2] = tail_len4;
        }
        let make_run = |start: usize, len: usize| Run {
            start,
            base: 0,
            len,
            reads: RunReads { counts: [0; BINS] },
            spanning: 100,
        };
        RunLengthModel {
            kernels: vec![k; FOLDS],
            runs: vec![vec![
                make_run(10, 2),
                make_run(20, 3),
                make_run(30, 5),
                make_run(40, 7),
            ]],
            shares: vec![vec![([0.0; COMPONENTS], 0.0); 4]],
            tails: vec![tails; FOLDS],
            block_bp: 1_000,
        }
    }

    #[test]
    fn minor_af_floor_adapts_for_runs_three_to_six_and_keeps_two_base_floor() {
        // Low background tail (2.5 * 0.01 = 0.025): len=2 keeps 0.15, len=3..=6 drops to 0.05.
        let clean = synthetic_model(0.01, 0.01, 0.01);
        assert!((clean.assess(0, 0, -1).minor_af - MINOR_AF).abs() < 1e-12);
        assert!((clean.assess(0, 1, -1).minor_af - MINOR_AF_RUN3).abs() < 1e-12);
        assert!((clean.assess(0, 2, 1).minor_af - MINOR_AF_RUN3).abs() < 1e-12);
        assert!((clean.assess(0, 3, -1).minor_af - MAJOR_AF).abs() < 1e-12);

        // Noisy background tail (2.5 * 0.08 = 0.20): tail factor still dominates above 0.05/0.15.
        let noisy = synthetic_model(0.08, 0.08, 0.08);
        assert!((noisy.assess(0, 0, -1).minor_af - 0.20).abs() < 1e-12);
        assert!((noisy.assess(0, 1, -1).minor_af - 0.20).abs() < 1e-12);
        assert!((noisy.assess(0, 2, 1).minor_af - 0.20).abs() < 1e-12);
    }

    #[test]
    fn a_run_does_not_set_its_own_null_tail() {
        for (background_runs, enough_null) in [(90, true), (60, false)] {
            let runs: Vec<Run> = (0..=background_runs)
                .map(|i| {
                    let mut counts = [0; BINS];
                    counts[MAX_SLIP] = if i == 0 { 900 } else { 1000 };
                    counts[MAX_SLIP + 1] = if i == 0 { 100 } else { 0 };
                    Run {
                        start: i * 10,
                        base: 0,
                        len: 3,
                        reads: RunReads { counts },
                        spanning: 1000,
                    }
                })
                .collect();
            let model = RunLengthModel::fit(vec![runs], 10, 100);
            let evidence = model.assess(0, 0, 1);
            assert!(evidence.af > 0.08);
            if enough_null {
                assert!((evidence.minor_af - MINOR_AF_RUN3).abs() < 1e-12);
                assert!(evidence.carries());
            } else {
                // Withholding a fold must not weaken the minimum-background guard.
                assert!(!evidence.carries());
            }
        }
    }
}

/// A confidently genotyped run in an already assigned haplotype's consensus.
#[derive(Debug)]
pub(crate) struct ConsensusRun {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) length: usize,
    pub(crate) base: u8,
}
/// Only short reference runs have the local stability needed for consensus correction.
pub(crate) fn consensus_runs(seq: &[u8]) -> Vec<Run> {
    chunk_runs(seq, 0, seq.len())
        .into_iter()
        .filter(|r| (MIN_RUN..=MINOR_MAX_RUN).contains(&r.len))
        .collect()
}
impl RunLengthModel {
    /// Compare singleton true lengths using kernels fitted outside each run's block.
    /// Preserve strong direct agreement: where at least `min_frac` of the measured reads show one
    /// length, that length stands (a pooled kernel cannot describe every local context), and a
    /// changed length is returned as it is. These genotypes do not admit haplotypes or alter read
    /// assignments or variant calls.
    pub(crate) fn consensus_genotypes(
        &self,
        tid: u32,
        runs: &[Run],
        min_depth: usize,
        min_frac: f64,
    ) -> Vec<ConsensusRun> {
        let mut measurable: Vec<_> = runs
            .iter()
            .filter(|r| r.spanning as usize >= min_depth)
            .map(|r| r.reads.total() as f64 / f64::from(r.spanning.max(1)))
            .collect();
        measurable.sort_by(f64::total_cmp);
        let typical = measurable.get(measurable.len() / 2).copied().unwrap_or(0.0);
        let mut result = Vec::new();
        for run in runs {
            let n = run.reads.total();
            if n < min_depth as u64
                || n as f64 / f64::from(run.spanning.max(1)) < MIN_READ_SHARE * typical
            {
                continue;
            }
            // Resolve uncertainty; preserve strong direct agreement under local kernel variation.
            // The raw pileup counts every read over the run, and those with other errors nearby
            // place its indel elsewhere: an agreed new length is applied here, not left to it.
            let (mode, &top) = run
                .reads
                .counts
                .iter()
                .enumerate()
                .max_by_key(|&(i, &count)| (count, std::cmp::Reverse(i)))
                .expect("length bins");
            if f64::from(top) >= min_frac * n as f64 {
                let shown = (run.len + mode).saturating_sub(MAX_SLIP);
                if shown >= 1 && shown != run.len && shown.abs_diff(run.len) <= 2 {
                    result.push(ConsensusRun {
                        start: run.start,
                        end: run.start + run.len,
                        length: shown,
                        base: base_letter(run.base),
                    });
                }
                continue;
            }
            let Some(background) = self.runs.get(tid as usize) else {
                continue;
            };
            if background
                .binary_search_by_key(&run.start, |r| r.start)
                .is_err()
            {
                continue;
            }
            let fold = fold_of(tid, run.start as u64, self.block_bp);
            let k = &self.kernels[fold][run.base];
            let mut scores: Vec<_> = (run.len.saturating_sub(SPREAD).max(1)
                ..=(run.len + SPREAD).min(MAX_RUN))
                .map(|truth| {
                    let ll: f64 = run
                        .reads
                        .counts
                        .iter()
                        .enumerate()
                        .filter(|(_, &n)| n > 0)
                        .map(|(b, &n)| {
                            f64::from(n)
                                * kernel_at(k, truth, run.len as i64 + b as i64 - MAX_SLIP as i64)
                                    .ln()
                        })
                        .sum();
                    (truth, ll)
                })
                .collect();
            scores.sort_by(|a, b| b.1.total_cmp(&a.1));
            if scores.len() < 2 {
                continue;
            }
            let (length, ll) = scores[0];
            let lr = 2.0 * (ll - scores[1].1);
            if length.abs_diff(run.len) > 2 || lr < MIN_LR {
                continue;
            }
            // Consensus reads may include relatives that share all phased sites. A large
            // singleton likelihood margin does not make their mixed lengths one genotype.
            let (shares, _) = mixture(k, run.len, &run.reads, None);
            if shares[length + SPREAD - run.len] < min_frac {
                continue;
            }
            result.push(ConsensusRun {
                start: run.start,
                end: run.start + run.len,
                length,
                base: base_letter(run.base),
            });
        }
        result
    }
}
/// Train the existing run-length model once for consensus FASTA export. Training and assigned
/// reads use the same exact-flank observation and primer/junction masks. No truth or VCF labels
/// enter the fit. The caller's model is not available to the separate reconstruction command.
pub(crate) fn train_consensus(
    bam: &mut rust_htslib::bam::IndexedReader,
    reference: &crate::reference::Reference,
    primers: &crate::reference::Intervals,
    cfg: &crate::haplotype::HaplotypeConfig,
) -> anyhow::Result<std::sync::Arc<RunLengthModel>> {
    use rust_htslib::bam::Read;
    let mut runs: Vec<Vec<Run>> = (0..bam.header().target_count())
        .map(|_| Vec::new())
        .collect();
    let mut query_at = Vec::new();
    for (name, seq) in reference {
        let Some(tid) = bam.header().tid(name.as_bytes()) else {
            continue;
        };
        let mut current = chunk_runs(seq, 0, seq.len());
        bam.fetch((tid, 0, seq.len() as i64))?;
        for record in bam.records() {
            let record = record?;
            if crate::bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates) {
                continue;
            }
            let p = primers.of_contig(name);
            let span = if p.is_empty() {
                (0, 0)
            } else {
                crate::bam_io::aligned_span(&record)
            };
            let mask = ReadMask {
                primer_mask: crate::bam_io::primer_mask_for_record(p, &record, span, cfg.long_reads),
                junction: crate::bam_io::junction_bounds(&record),
            };
            observe(
                &mut current,
                &record,
                seq,
                &mask,
                crate::indel_model::SPAN_FLANK,
                &mut query_at,
            );
        }
        runs[tid as usize] = current;
    }
    Ok(std::sync::Arc::new(RunLengthModel::fit(
        runs,
        10,
        crate::error_model::block_size(reference.values().map(|s| s.len() as u64).sum()),
    )))
}

#[cfg(test)]
mod consensus_kernel_tests {
    use super::*;
    fn read_run(start: usize, low: u32, same: u32, high: u32, spanning: u32) -> Run {
        let mut counts = [0; BINS];
        counts[MAX_SLIP - 1] = low;
        counts[MAX_SLIP] = same;
        counts[MAX_SLIP + 1] = high;
        Run {
            start,
            base: 0,
            len: 3,
            reads: RunReads { counts },
            spanning,
        }
    }
    #[test]
    fn consensus_kernel_corrects_modal_bias_and_keeps_evidence_guards() {
        // Every true length systematically reads one base short in 70% of reads.
        let mut k = vec![[[FLOOR; BINS]; MAX_RUN + 1]; 4];
        for base in &mut k {
            for row in base {
                row[MAX_SLIP - 1] = 0.7;
                row[MAX_SLIP] = 0.3;
                let sum: f64 = row.iter().sum();
                for p in row {
                    *p /= sum;
                }
            }
        }
        let m = RunLengthModel {
            kernels: vec![k; FOLDS],
            runs: vec![vec![read_run(20, 0, 0, 0, 0)]],
            shares: Vec::new(),
            tails: Vec::new(),
            block_bp: 1000,
        };
        let reference = m.consensus_genotypes(0, &[read_run(20, 700, 300, 0, 1000)], 5, 0.8);
        assert_eq!(reference[0].length, 3); // no false deletion from modal2
        let alternate = m.consensus_genotypes(0, &[read_run(20, 0, 700, 300, 1000)], 5, 0.8);
        assert_eq!(alternate[0].length, 4); // modal3 conceals a real +1
        // 25% true3 + 75% true4: a decisive singleton winner is still not a consensus.
        assert!(m
            .consensus_genotypes(0, &[read_run(20, 175, 600, 225, 1000)], 5, 0.8)
            .is_empty());
        assert!(m
            .consensus_genotypes(0, &[read_run(20, 0, 1000, 0, 1000)], 5, 0.8)
            .is_empty()); // clear local evidence wins
        // Agreement on a changed length is taken as shown, not re-read through the kernel.
        let agreed = m.consensus_genotypes(0, &[read_run(20, 0, 100, 900, 1000)], 5, 0.8);
        assert_eq!(agreed[0].length, 4);
        assert!(m
            .consensus_genotypes(0, &[read_run(20, 0, 3, 2, 5)], 5, 0.8)
            .is_empty()); // insufficient likelihood margin
        assert!(m
            .consensus_genotypes(0, &[read_run(20, 0, 2, 2, 4)], 5, 0.8)
            .is_empty()); // insufficient depth
        let changed_template = [
            read_run(20, 0, 14, 6, 1000),
            read_run(30, 700, 300, 0, 1000),
            read_run(40, 700, 300, 0, 1000),
            read_run(50, 700, 300, 0, 1000),
        ];
        assert!(m
            .consensus_genotypes(0, &changed_template, 5, 0.8)
            .is_empty());
    }
}
