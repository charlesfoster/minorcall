//! Control samples: is an allele that passes in the sample also in a control?
//!
//! A single sample cannot tell a site-specific artefact of the library or the
//! chemistry from a real low-frequency variant. A control prepared the same way
//! that cannot contain the variant (a reference stock, a no-template or
//! pre-treatment sample) can: the artefact is in it too. Each allele that
//! passes in the sample is counted in every control by the same rules, and
//! filtered `IN_CONTROL` when a control shows it at a comparable fraction.

use crate::bam_io;
use crate::config::{CallerConfig, ReadKind};
use crate::read_identity::{molecule_key_at, KeyMap};
use anyhow::Result;
use rust_htslib::bam::{self, Read};

/// An artefact's fraction differs between libraries; a control is taken to
/// carry an allele if it could have it at the sample's fraction over this.
const FOLD: f64 = 2.0;
/// An allele is cleared when a control carrying it at that fraction would show
/// as few alternate molecules as it does with a probability below this.
const CLEAR_ALPHA: f64 = 0.01;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Finding {
    /// The control would almost surely show more of the allele if it carried it.
    Absent,
    /// The control shows the allele and may carry it at a comparable fraction.
    Present,
    /// The control is too shallow at the site to say.
    Unclear,
}

/// What the controls say about one allele, with the counts of the control
/// that shows the most of it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Evidence {
    pub(crate) finding: Finding,
    pub(crate) depth: usize,
    pub(crate) count: usize,
}

impl Evidence {
    pub(crate) fn info(&self) -> String {
        let finding = match self.finding {
            Finding::Absent => "absent",
            Finding::Present => "present",
            Finding::Unclear => "unclear",
        };
        format!("CTRL={finding};CDP={};CAD={}", self.depth, self.count)
    }
}

/// Natural log of the probability of at most `k` successes in `n` trials.
fn ln_binomial_lower(n: usize, p: f64, k: usize) -> f64 {
    if k >= n || p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return f64::NEG_INFINITY;
    }
    let (ln_p, ln_q) = (p.ln(), (1.0 - p).ln());
    // Terms relative to the first, summed in log space.
    let mut ln_term = n as f64 * ln_q;
    let mut total = ln_term;
    for i in 0..k {
        ln_term += ((n - i) as f64 / (i + 1) as f64).ln() + ln_p - ln_q;
        let (hi, lo) = if total > ln_term {
            (total, ln_term)
        } else {
            (ln_term, total)
        };
        total = hi + (lo - hi).exp().ln_1p();
    }
    total.min(0.0)
}

fn finding(cfg: &CallerConfig, sample: (usize, usize), control: (usize, usize)) -> Finding {
    let (depth, count) = sample;
    let (control_depth, control_count) = control;
    let fraction = count as f64 / depth.max(1) as f64 / FOLD;
    if ln_binomial_lower(control_depth, fraction, control_count) < CLEAR_ALPHA.ln() {
        Finding::Absent
    } else if control_count >= cfg.min_alt_count {
        Finding::Present
    } else {
        Finding::Unclear
    }
}

/// Combine the controls: the allele is in control if any control may carry it,
/// cleared if at least one clears it and none carries it.
pub(crate) fn assess(
    cfg: &CallerConfig,
    sample: (usize, usize),
    controls: impl Iterator<Item = (usize, usize)>,
) -> Evidence {
    let mut out = Evidence {
        finding: Finding::Unclear,
        depth: 0,
        count: 0,
    };
    let mut most = -1.0;
    for control in controls {
        let fraction = control.1 as f64 / control.0.max(1) as f64;
        if fraction > most || (fraction == most && control.0 > out.depth) {
            most = fraction;
            (out.depth, out.count) = control;
        }
        out.finding = match (out.finding, finding(cfg, sample, control)) {
            (Finding::Present, _) | (_, Finding::Present) => Finding::Present,
            (Finding::Absent, _) | (_, Finding::Absent) => Finding::Absent,
            _ => Finding::Unclear,
        };
    }
    out
}

/// Molecules of a control with a usable base at `pos`, and those showing `alt`.
/// Mates that disagree are left out, as in the sample; bases from primers, beside a long
/// split-read junction or beside an indel of the same long read are excluded as in the sample.
pub(crate) fn snv_counts(
    control: &mut bam::IndexedReader,
    contig: &str,
    pos: u64,
    alt: u8,
    primers: &[(u64, u64)],
    cfg: &CallerConfig,
) -> Result<(usize, usize)> {
    // The control's contigs may be numbered differently from the sample's.
    let Some(tid) = control.header().tid(contig.as_bytes()) else {
        return Ok((0, 0));
    };
    control.fetch((tid, pos as i64, pos as i64 + 1))?;
    let mut bases: KeyMap<Option<u8>> = KeyMap::default();
    let mut record = bam::Record::new();
    let mut scratch = Vec::new();
    let long_reads = cfg.reads == ReadKind::Long;
    while let Some(result) = control.read(&mut record) {
        result?;
        let voff = control.tell();
        if bam_io::is_unusable(&record, cfg.min_mapq, cfg.exclude_duplicates)
            || (!primers.is_empty()
                && bam_io::in_primer_end_rec(
                    primers,
                    &record,
                    bam_io::aligned_span(&record),
                    pos,
                    long_reads,
                ))
        {
            continue;
        }
        let (mut ref_pos, mut query_pos) = (record.pos().max(0) as u64, 0usize);
        let mut query = None;
        for &op in record.raw_cigar() {
            let len = u64::from(op >> 4);
            match op & 0xf {
                0 | 7 | 8 => {
                    if pos >= ref_pos && pos < ref_pos + len {
                        query = Some(query_pos + (pos - ref_pos) as usize);
                        break;
                    }
                    ref_pos += len;
                    query_pos += len as usize;
                }
                1 | 4 => query_pos += len as usize,
                2 | 3 => ref_pos += len,
                _ => (),
            }
            if ref_pos > pos {
                break;
            }
        }
        let Some(query) = query else {
            continue;
        };
        if record
            .qual()
            .get(query)
            .is_none_or(|&q| !bam_io::usable_bq(q, cfg.min_baseq))
            || (long_reads
                && (bam_io::beside_junction(&record, query)
                    || bam_io::beside_indel(&record, query, bam_io::LONG_SNV_INDEL_MARGIN)))
        {
            continue;
        }
        let base = record.seq()[query].to_ascii_uppercase();
        if !matches!(base, b'A' | b'C' | b'G' | b'T') {
            continue;
        }
        bases
            .entry(molecule_key_at(&mut scratch, &record, Some(voff)))
            .and_modify(|seen| {
                if *seen != Some(base) {
                    *seen = None;
                }
            })
            .or_insert(Some(base));
    }
    let depth = bases.values().flatten().count();
    let count = bases.values().flatten().filter(|&&b| b == alt).count();
    Ok((depth, count))
}

/// Add the control evidence to a rendered record whose FILTER is PASS, and
/// replace PASS by `IN_CONTROL` when the allele is in a control.
pub(crate) fn annotate(line: &mut String, evidence: &Evidence) {
    let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
    if evidence.finding == Finding::Present {
        fields[6] = "IN_CONTROL".to_owned();
        fields[7] = fields[7].replace("AS_FILTER=PASS", "AS_FILTER=IN_CONTROL");
    }
    fields[7] = format!("{};{}", fields[7], evidence.info());
    *line = fields.join("\t");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lower_tail_matches_direct_sums() {
        let direct = |n: usize, p: f64, k: usize| -> f64 {
            let mut term = (1.0 - p).powi(n as i32);
            let mut total = term;
            for i in 0..k {
                term *= (n - i) as f64 / (i + 1) as f64 * p / (1.0 - p);
                total += term;
            }
            total
        };
        for (n, p, k) in [
            (200, 0.01, 1),
            (1_000, 0.005, 3),
            (50, 0.2, 0),
            (30, 0.5, 29),
        ] {
            assert!((ln_binomial_lower(n, p, k).exp() - direct(n, p, k)).abs() < 1e-12);
        }
        assert_eq!(ln_binomial_lower(10, 0.3, 10), 0.0);
        assert!(ln_binomial_lower(50_000, 0.005, 1) < -200.0);
    }

    #[test]
    fn a_control_clears_carries_or_cannot_say() {
        let cfg = CallerConfig::default();
        // 1% in the sample: a deep control with two stray reads clears it, a
        // control at 0.3% carries it, a shallow clean control cannot say.
        let sample = (5_000, 50);
        assert_eq!(finding(&cfg, sample, (5_000, 2)), Finding::Absent);
        assert_eq!(finding(&cfg, sample, (1_000, 3)), Finding::Present);
        assert_eq!(finding(&cfg, sample, (200, 0)), Finding::Unclear);
        let both = assess(&cfg, sample, [(5_000, 2), (1_000, 3)].into_iter());
        assert_eq!(
            (both.finding, both.depth, both.count),
            (Finding::Present, 1_000, 3)
        );
        let cleared = assess(&cfg, sample, [(200, 0), (5_000, 2)].into_iter());
        assert_eq!((cleared.finding, cleared.count), (Finding::Absent, 2));
        let mut line = "c\t5\t.\tA\tG\t.\tPASS\tDP=9;AS_FILTER=PASS\tDP\t9".to_owned();
        annotate(&mut line, &both);
        assert_eq!(
            line,
            "c\t5\t.\tA\tG\t.\tIN_CONTROL\tDP=9;AS_FILTER=IN_CONTROL;CTRL=present;CDP=1000;CAD=3\tDP\t9"
        );
    }
}
