//! Indel evidence at one pileup anchor.

use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::config::LongIndelPolicy;
use crate::indel_candidate::IndelCandidate;
use crate::read_identity::{molecule_key, KeyMap};
use crate::reference::is_acgt;
use crate::site_test::{self, artifact_info, candidate_test, lperr_from_ln, statistical_filters};
use crate::summary::{AbstainedIndelEvent, CallSummary, MAX_ABSTAINED_EVENTS};
use crate::unscored::{Reason, Shown, Unscored};
use crate::{artifact, calibration, error_model, indel, stats};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::pileup::{Indel, Pileup};
use rust_htslib::bam::record::{Cigar, Record};
use std::collections::BTreeMap;

/// Molecules needed before an unscored event is worth reporting.
const MIN_ABSTAINED_MOLECULES: u64 = 2;
/// Aligned bases required on each side of a CIGAR-only long event.
const LONG_EVENT_MIN_FLANK: usize = 20;
/// Alleles at or above this fraction are tested without the site-to-site
/// widening of the indel error tail. The widening protects the low-frequency
/// range, where hotspot errors look like variants; at 10% or more a real
/// indel in a long homopolymer otherwise needs about 17 times the class's mean
/// error rate to pass, which cost a third of the true indels at 10% or more in
/// the HCMV strain mixtures (docs/validation.md).
pub(crate) const INDEL_WIDENING_MAX_AF: f64 = 0.10;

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

/// Base and length of the homopolymer run in `seq` that starts at `start`.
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

/// The scored and unscored molecules at one indel anchor.
struct AnchorMolecules {
    molecules: KeyMap<IndelMolecule>,
    unscored: KeyMap<Unscored>,
}

/// An alignment whose evidence cannot be scored, to be reconciled with its
/// scored mates: molecule key, what it shows, right-flank span, strand, reason.
type Deferred = (u128, Shown, usize, bool, Reason);

/// One alignment's indel evidence at the anchor.
struct ScoredAlignment {
    event_observation: Option<indel::Observation>,
    insertion_error: f64,
    deletion_error: f64,
}

/// Score one alignment at the anchor, or say why it cannot be scored. Counters
/// are kept only for anchors the chunk owns (`pos < chunk.end`).
fn score_alignment(
    rec: &Record,
    qpos: usize,
    signed: i32,
    pos: u64,
    ctx: &ChunkContext,
    summary: &mut CallSummary,
) -> std::result::Result<ScoredAlignment, Reason> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let (Some((_, insertion_error)), Some((_, deletion_error))) = (
        indel::baseline_error(rec, qpos, indel::Kind::Insertion),
        indel::baseline_error(rec, qpos, indel::Kind::Deletion),
    ) else {
        if pos < chunk.end {
            summary.missing_indel_qualities += 1;
        }
        return Err(Reason::NoIndelQuality);
    };
    if signed.unsigned_abs() as usize > cfg.max_indel_len {
        if pos < chunk.end {
            summary.skipped_long_indels += 1;
        }
        return Err(Reason::TooLong);
    }
    let event_observation = if signed == 0 {
        None
    } else {
        let scored = indel::observe_alignment(
            rec,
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
            && event_flanks(rec, pos).is_some_and(|(left, right)| {
                left >= LONG_EVENT_MIN_FLANK && right >= LONG_EVENT_MIN_FLANK
            });
        match scored.or_else(|| {
            cigar_only
                .then(|| {
                    indel::observe_without_alignment_quality(
                        rec,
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
                return Err(Reason::NoAlignmentQuality);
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
    Ok(ScoredAlignment {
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
    })
}

/// Add a scored alignment to its molecule; mates that disagree about the allele
/// move the molecule to `unscored`.
fn add_scored(anchor: &mut AnchorMolecules, key: u128, candidate: IndelMolecule) {
    let AnchorMolecules {
        molecules,
        unscored,
    } = anchor;
    if let Some(old) = molecules.get_mut(&key) {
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
            molecules.remove(&key);
            unscored.insert(key, discordant);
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
        molecules.insert(key, candidate);
    }
}

/// Reconcile the unscorable alignments with the scored molecules.
fn reconcile_deferred(anchor: &mut AnchorMolecules, deferred: Vec<Deferred>) {
    let AnchorMolecules {
        molecules,
        unscored,
    } = anchor;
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
}

/// Classify every alignment at the anchor into scored and unscored molecules.
fn gather_molecules(
    pileup: &Pileup,
    ctx: &ChunkContext,
    pos: u64,
    summary: &mut CallSummary,
) -> AnchorMolecules {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let mut anchor = AnchorMolecules {
        molecules: KeyMap::default(),
        unscored: KeyMap::default(),
    };
    let mut scratch = Vec::new();
    let mut deferred: Vec<Deferred> = Vec::new();
    for aln in pileup.alignments() {
        let Some(qpos) = aln.qpos() else {
            continue;
        };
        let rec = aln.record();
        if bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates) {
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
        let scored = match score_alignment(&rec, qpos, signed, pos, ctx, summary) {
            Ok(scored) => scored,
            Err(reason) => {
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
                continue;
            }
        };
        let event = scored
            .event_observation
            .as_ref()
            .and_then(|o| o.event.clone());
        let right_ref_span = right_reference_span(&rec, pos);
        if let Some(conflicted) = anchor.unscored.get_mut(&molecule) {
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
            insertion_error: scored.insertion_error,
            deletion_error: scored.deletion_error,
            event_observation: scored.event_observation,
            reverse: rec.is_reverse(),
            right_ref_span,
            evidence: artifact::ReadEvidence::from_record(&rec, qpos),
        };
        add_scored(&mut anchor, molecule, candidate);
    }
    reconcile_deferred(&mut anchor, deferred);
    anchor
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
                && !ctx.primers.contains(ctx.chunk.id, p as u64)
        })
}

/// Unscored molecules that could support or contradict `event`, counted as
/// (may support, may contradict, either).
fn unscored_relevance(
    unscored: &KeyMap<Unscored>,
    event: &indel::Event,
    required_span: usize,
) -> (usize, usize, usize) {
    let (mut may_support, mut may_contradict, mut relevant) = (0, 0, 0);
    for molecule in unscored.values() {
        let supports = molecule.may_support(event);
        let contradicts = molecule.may_contradict(event, required_span);
        may_support += supports as usize;
        may_contradict += contradicts as usize;
        relevant += (supports || contradicts) as usize;
    }
    (may_support, may_contradict, relevant)
}

/// Mean indel quality, mean alignment quality (over molecules that have one) and
/// mean mapping quality of the supporting molecules.
fn support_means(support: &[&IndelMolecule]) -> (f64, Option<f64>, f64) {
    let count = support.len();
    let avg = |f: fn(&indel::Observation) -> f64| {
        support
            .iter()
            .map(|o| f(o.event_observation.as_ref().unwrap()))
            .sum::<f64>()
            / count as f64
    };
    let scored: Vec<_> = support
        .iter()
        .filter_map(|o| o.event_observation.as_ref())
        .filter(|o| o.alignment_scored)
        .collect();
    let mean_alignment_q = (!scored.is_empty()).then(|| {
        scored
            .iter()
            .map(|o| o.alignment_quality as f64)
            .sum::<f64>()
            / scored.len() as f64
    });
    (
        avg(|o| o.indel_quality as f64),
        mean_alignment_q,
        avg(|o| o.mapping_quality as f64),
    )
}

/// Test one observed indel allele at the anchor `pos`. `None` when the allele
/// cannot be reported from this chunk or lies outside the callable bases.
fn build_candidate(
    ctx: &ChunkContext,
    pos: u64,
    observations: &[IndelMolecule],
    unscored: &KeyMap<Unscored>,
    event: &indel::Event,
    support: &[&IndelMolecule],
    summary: &mut CallSummary,
) -> Result<Option<IndelCandidate>> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let Some(vcf) = indel::normalize(event, chunk.seq) else {
        return Ok(None);
    };
    let shift = event.start.saturating_sub(vcf.normalized_start);
    if shift > cfg.max_indel_shift {
        bail!(
            "indel at {}:{} left-shifts {} bases, beyond --max-indel-shift {}; increase the limit",
            chunk.id,
            pos + 1,
            shift,
            cfg.max_indel_shift
        );
    }
    let output_pos0 = vcf.pos as u64 - 1;
    if output_pos0 < chunk.start || output_pos0 >= chunk.end {
        return Ok(None);
    }
    if !within_callable(ctx, output_pos0 as usize, vcf.reference.len()) {
        return Ok(None);
    }
    // A reference molecule must align through the event's right flank.
    // Reads ending at the anchor (or inside a deletion) cannot refute it.
    let required_span = event.deleted.len().max(1);
    let eligible: Vec<_> = observations
        .iter()
        .filter(|o| o.event.as_ref() == Some(event) || o.right_ref_span >= required_span)
        .collect();
    let depth = eligible.len();
    let ref_depth = eligible.iter().filter(|o| o.event.is_none()).count();
    let count = support.len();
    let forward = support.iter().filter(|o| !o.reverse).count();
    let reverse = count - forward;
    let (other_fw, other_rv) = eligible
        .iter()
        .filter(|o| o.event.as_ref() != Some(event))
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
        .map_or(0.0, |bin| ctx.indel_dispersion.phi(insertion, bin));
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
        let corrected = (p * ((ctx.ntests / 3) * 2) as f64).min(1.0);
        let mut filters = statistical_filters(cfg, depth, count, method, corrected, strand_p, sor);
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
    let (may_support, may_contradict, relevant) =
        unscored_relevance(unscored, event, required_span);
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
    let artifact_info = artifact_info(summary, sor, &filters, || {
        let alt_evidence: Vec<_> = support.iter().map(|o| &o.evidence).collect();
        let pool: Vec<_> = eligible
            .iter()
            .filter(|o| o.event.as_ref() != Some(event))
            .map(|o| &o.evidence)
            .collect();
        artifact::assess(chunk.id, output_pos0, &vcf.alternate, &alt_evidence, &pool).info()
    });
    let (mean_indel_q, mean_alignment_q, mean_mapping_q) = support_means(support);
    let reference = String::from_utf8(vcf.reference).context("non-ASCII indel REF")?;
    let alternate = String::from_utf8(vcf.alternate).context("non-ASCII indel ALT")?;
    Ok(Some(IndelCandidate {
        pos: output_pos0 + 1,
        reference,
        alternate,
        raw_pos: pos + 1,
        kind: if insertion { "INS" } else { "DEL" },
        hrun: homopolymer_run(chunk.seq, output_pos0 as usize + 1),
        genotype: site_test::genotype(cfg, count, depth),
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
        mean_indel_q,
        mean_alignment_q,
        cigar_only,
        mean_mapping_q,
        unscored: relevant,
        filters,
        artifact_info,
        link: None,
    }))
}

/// Candidate alleles for the indels anchored at one pileup column.
pub(crate) fn process_indel_site(
    pileup: &Pileup,
    ctx: &ChunkContext,
    summary: &mut CallSummary,
) -> Result<Vec<IndelCandidate>> {
    let chunk = ctx.chunk;
    let pos = pileup.pos() as u64;
    // Nearly every anchor has no indel. Nothing can be called, abstained or
    // audited there, so skip the per-read work entirely.
    if !pileup.alignments().any(|a| a.indel() != Indel::None) {
        return Ok(Vec::new());
    }
    let anchor = gather_molecules(pileup, ctx, pos, summary);
    if pos < chunk.end {
        record_abstained_events(&anchor.unscored, &anchor.molecules, chunk.id, pos, summary);
    }
    if anchor.molecules.is_empty() {
        return Ok(Vec::new());
    }
    if pos < chunk.end {
        summary.indel_usable_observations += anchor.molecules.len() as u64;
    }
    let AnchorMolecules {
        molecules,
        unscored,
    } = anchor;
    let observations: Vec<_> = molecules.into_values().collect();
    let mut events: BTreeMap<indel::Event, Vec<&IndelMolecule>> = BTreeMap::new();
    for observation in &observations {
        if let Some(event) = &observation.event {
            events.entry(event.clone()).or_default().push(observation);
        }
    }
    let mut output = Vec::new();
    for (event, support) in events {
        if let Some(candidate) = build_candidate(
            ctx,
            pos,
            &observations,
            &unscored,
            &event,
            &support,
            summary,
        )? {
            output.push(candidate);
        }
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;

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
}
