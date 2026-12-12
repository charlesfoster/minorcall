//! Per-read observations and alignment-error cache for SNV calling.

use crate::artifact;
use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::config::ReadKind;
use crate::error_model::{ErrorModel, SiteContext};
use crate::indel;
use crate::linkage;
use crate::pileup::ColumnPileup;
use crate::read_identity::{molecule_key, KeyMap, SiteMolecules};
use crate::reference::{base_index, is_acgt};
use crate::sensitivity;
use crate::site_test::{
    self, artifact_info, candidate_test, filter_fields, lperr_from_ln, statistical_filters,
    tally_artifact_filters,
};
use crate::stats::phred_error;
use crate::summary::CallSummary;
use anyhow::{bail, Result};
use rust_htslib::bam::record::{Aux, Record};
use std::collections::{btree_map, hash_map, BTreeMap};
use std::ffi::CString;

#[derive(Clone, Copy)]
pub(crate) struct Observation {
    pub(crate) base: u8,
    pub(crate) bq: u8,
    pub(crate) mq: u8,
    pub(crate) alignment_error: f64,
    pub(crate) reverse: bool,
    /// Sequencing cycle (distance from the 5' end of the read as sequenced).
    pub(crate) cycle: u16,
    /// Read 2 of a pair.
    pub(crate) second: bool,
    /// Both mates of the pair cover the base and agree, one on each strand: the molecule was seen
    /// on both strands, so its strand says nothing about a one-strand artefact.
    pub(crate) both_strands: bool,
    /// The larger of the mates' distances from their read ends: an allele near the end of both
    /// mates of an agreeing pair is at the end of the fragment, which both copy.
    pub(crate) pair_end_distance: u16,
    pub(crate) evidence: artifact::ReadEvidence,
}

impl Observation {
    /// Mapping and alignment error, which are not part of the base-call model.
    pub(crate) fn other_error(&self) -> f64 {
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - mapping) * (1.0 - self.alignment_error)
    }

    /// Probability that this read shows an alternate through the given base-call
    /// error `base` or through mapping or alignment error.
    pub(crate) fn error_probability_with(&self, base: f64) -> f64 {
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - base) * (1.0 - mapping) * (1.0 - self.alignment_error)
    }

    pub(crate) fn error_probability(&self) -> f64 {
        let base = phred_error(self.bq);
        let mapping = if self.mq == 0 {
            0.5
        } else {
            phred_error(self.mq)
        };
        1.0 - (1.0 - base) * (1.0 - mapping) * (1.0 - self.alignment_error)
    }
    pub(crate) fn alignment_phred(&self) -> f64 {
        if self.alignment_error <= 0.0 {
            99.0
        } else if self.alignment_error >= 1.0 {
            0.0
        } else {
            (-10.0 * self.alignment_error.log10()).min(99.0)
        }
    }
}

/// Marks a base with no usable alignment-quality estimate.
const NO_ALIGNMENT_ERROR: u16 = u16::MAX;

/// Compact alignment-error representation per active read.
pub(crate) enum AlignmentErrors {
    None,
    Baq(Box<[u16]>),
}

/// What the pileup loop needs to remember about one read: its alignment-error
/// representation, molecule identity, and fragment/hard-clip geometry.
pub(crate) struct CachedAlignment {
    pub(crate) errors: AlignmentErrors,
    pub(crate) molecule: u32,
    pub(crate) geometry: artifact::ReadGeometry,
}

impl CachedAlignment {
    /// Alignment error at read offset `qpos`, `None` if it is missing.
    pub(crate) fn error_at(&self, qpos: usize) -> Option<f64> {
        match &self.errors {
            AlignmentErrors::None => Some(0.0),
            AlignmentErrors::Baq(codes) => {
                let code = *codes.get(qpos)?;
                if code == NO_ALIGNMENT_ERROR {
                    return None;
                }
                let pb = phred_error((code >> 8) as u8);
                let pj = phred_error(code as u8);
                Some(if pb >= 1.0 {
                    0.0
                } else {
                    ((pj - pb) / (1.0 - pb)).clamp(0.0, 1.0)
                })
            }
        }
    }
}

#[derive(Default)]
pub(crate) struct AlignmentCache {
    by_read: KeyMap<CachedAlignment>,
    by_end: BTreeMap<u64, Vec<u128>>,
    molecules: KeyMap<u32>,
    scratch: Vec<u8>,
}
impl AlignmentCache {
    pub(crate) fn expire(&mut self, pos: u64) {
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
    /// The cached alignment of `r`, estimated on first sight. `misaligned` says
    /// whether the read may be misaligned and needs the base-alignment model (see
    /// [`alignment_errors`]).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn get(
        &mut self,
        uid: u64,
        r: &Record,
        end_pos: u64,
        lead_hard_clip: u32,
        trail_hard_clip: u32,
        primers: &[(u64, u64)],
        reference: &CString,
        reference_len: usize,
        misaligned: Option<impl FnOnce(&Record, u64) -> bool>,
    ) -> Result<&CachedAlignment> {
        let key = u128::from(uid);
        match self.by_read.entry(key) {
            hash_map::Entry::Occupied(entry) => Ok(entry.into_mut()),
            hash_map::Entry::Vacant(slot) => {
                let errors = if misaligned.is_some_and(|needs| needs(r, end_pos)) {
                    AlignmentErrors::Baq(alignment_errors(r, reference, reference_len)?)
                } else {
                    AlignmentErrors::None
                };
                let geometry = artifact::ReadGeometry::from_record_with_span(
                    r,
                    end_pos as i64,
                    lead_hard_clip,
                    trail_hard_clip,
                    primers,
                );
                let next_id = self.molecules.len() as u32;
                let molecule = *self
                    .molecules
                    .entry(molecule_key(&mut self.scratch, r))
                    .or_insert(next_id);
                match self.by_end.entry(end_pos) {
                    btree_map::Entry::Occupied(mut o) => o.get_mut().push(key),
                    btree_map::Entry::Vacant(v) => {
                        v.insert(vec![key]);
                    }
                }
                Ok(slot.insert(CachedAlignment {
                    errors,
                    molecule,
                    geometry,
                }))
            }
        }
    }
}

/// A copy of `record` without the soft-clipped query bases that hang off either
/// end of the contig, with the number of bases removed from each end.
///
/// The extended BAQ model aligns soft-clipped ends too. A clip that overhangs
/// the contig (a read running into a UTR the reference record lacks) has no
/// reference to align to, so the model cannot place the read and gives every
/// aligned base a quality of zero. Returns `None` when nothing overhangs.
fn trim_overhang(record: &Record, reference_len: usize) -> Option<(Record, usize, usize)> {
    use rust_htslib::bam::record::{Cigar, CigarString};
    let cigar = record.cigar();
    let ops: Vec<Cigar> = cigar
        .iter()
        .copied()
        .filter(|op| !matches!(op, Cigar::HardClip(_)))
        .collect();
    if ops.len() < 2 || record.pos() < 0 {
        return None;
    }
    let clip = |op: &Cigar| match *op {
        Cigar::SoftClip(n) => n as usize,
        _ => 0,
    };
    let (lead, trail) = (clip(&ops[0]), clip(&ops[ops.len() - 1]));
    let room_before = record.pos() as usize;
    let room_after = reference_len.saturating_sub(cigar.end_pos() as usize);
    let lead_trim = lead - lead.min(room_before);
    let trail_trim = trail - trail.min(room_after);
    if lead_trim == 0 && trail_trim == 0 {
        return None;
    }
    let mut trimmed_ops = ops.clone();
    let last = trimmed_ops.len() - 1;
    if lead_trim > 0 {
        trimmed_ops[0] = Cigar::SoftClip((lead - lead_trim) as u32);
    }
    if trail_trim > 0 {
        trimmed_ops[last] = Cigar::SoftClip((trail - trail_trim) as u32);
    }
    trimmed_ops.retain(|op| !matches!(op, Cigar::SoftClip(0)));
    let sequence = record.seq().as_bytes();
    let qualities = record.qual();
    let keep = lead_trim..sequence.len().checked_sub(trail_trim)?;
    let mut trimmed = Record::new();
    trimmed.set(
        record.qname(),
        Some(&CigarString(trimmed_ops)),
        &sequence[keep.clone()],
        &qualities[keep],
    );
    trimmed.set_tid(record.tid());
    trimmed.set_pos(record.pos());
    trimmed.set_flags(record.flags());
    trimmed.set_mapq(record.mapq());
    Some((trimmed, lead_trim, trail_trim))
}

/// Per-base alignment error from htslib's extended base-alignment quality. It
/// is asked for only where reads may be misaligned: a read whose own alignment
/// has an indel, or one that lies beside an indel other reads show at some
/// frequency. Applied to every read, the model also marks the first and last
/// few bases of each read as doubtful, and in amplicon data, where every read
/// over a position can begin or end within a few bases of it, that hid real
/// variants beside primer sites (docs/validation.md).
pub(crate) fn alignment_errors(
    r: &Record,
    reference: &CString,
    reference_len: usize,
) -> Result<Box<[u16]>> {
    let missing = || Ok(vec![NO_ALIGNMENT_ERROR; r.seq_len()].into_boxed_slice());
    // Clipped bases beyond the contig ends cannot be aligned and would
    // zero the quality of the whole read, so leave them out.
    let trimmed = trim_overhang(r, reference_len);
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
            // Extended (2) and recomputed (4): without the second bit a BQ tag already in the
            // file, from another BAQ model, is used as it is.
            6,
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

/// Number of distinct values; sorts and removes duplicates in place.
pub(crate) fn distinct_count(keys: &mut Vec<u128>) -> usize {
    keys.sort_unstable();
    keys.dedup();
    keys.len()
}

/// A sorted output line: position, REF, ALT, and the full record text.
pub(crate) type RecordLine = (u64, String, String, String);

/// Long-read SNV deferred for batched distant haplotype linkage at chunk end.
pub(crate) struct PendingLongSnv {
    query: linkage::SnvLinkQuery,
    ref_base: u8,
    ref_count: usize,
    other_depth: usize,
    filters: Vec<&'static str>,
    info_prefix: String,
    allele_fraction: String,
}

/// What a chunk leaves to the end of the run: its long-read SNVs below the linkage floor, whose
/// partners are other alleles below the floor anywhere on the contig, and the position of every
/// linkage query it made.
#[derive(Default)]
pub(crate) struct DeferredLinkage {
    pub(crate) pending: Vec<PendingLongSnv>,
    pub(crate) positions: Vec<u64>,
}

/// Per-chunk SNV state: the alignment cache and the buffers reused at every site.
#[derive(Default)]
pub(crate) struct SnvCaller {
    cache: AlignmentCache,
    sites: SiteMolecules,
    observations: Vec<Observation>,
    /// The two bases of each molecule whose mates disagree on opposite strands.
    disagreeing: Vec<[u8; 2]>,
    probs: Vec<f64>,
    /// Molecules that delete the current base: they have no base to count, but they
    /// are part of the population the alternate fraction should be read against.
    spanning_del: Vec<u128>,
    /// Long reads: molecules skipped at this base because it lies beside an alignment indel.
    indel_masked: Vec<u128>,
    pending_long_link: Vec<PendingLongSnv>,
}

/// Long reads: filter a substitution `SPANNING_DEL` when at least this share of
/// covering molecules delete the base (or are masked beside an alignment indel)
/// while its alternate fraction over all molecules stays below [`LONG_SPANNING_DEL_MAX_AF`].
pub(crate) const LONG_SPANNING_DEL_MIN_SHARE: f64 = 0.50;
pub(crate) const LONG_SPANNING_DEL_MAX_AF: f64 = 0.05;
/// Short reads: filter a substitution `SPANNING_DEL` when a spanning deletion covers at least this
/// share of molecules while the alternate fraction over all molecules stays below
/// [`SHORT_SPANNING_DEL_MAX_AF`] (misaligned remnants inside a fixed deletion).
pub(crate) const SHORT_SPANNING_DEL_MIN_SHARE: f64 = 0.75;
pub(crate) const SHORT_SPANNING_DEL_MAX_AF: f64 = 0.05;

/// What every alternate allele at one site is read against.
struct SiteCounts<'a> {
    id: &'a str,
    pos: u64,
    ref_base: u8,
    depth: usize,
    ref_count: usize,
    dom_base: u8,
    dom_count: usize,
    spanning: usize,
    indel_masked: usize,
    site: &'a SiteContext,
}

impl SnvCaller {
    pub(crate) fn expire(&mut self, pos: u64) {
        self.cache.expire(pos);
    }

    /// Tally the usable molecules at `pos` and write a record for each alternate
    /// allele that is observed.
    pub(crate) fn call_site(
        &mut self,
        pileup: &ColumnPileup,
        ctx: &ChunkContext,
        reference_c: &CString,
        model: &ErrorModel,
        summary: &mut CallSummary,
        records: &mut Vec<RecordLine>,
    ) -> Result<()> {
        let chunk = ctx.chunk;
        let pos = pileup.pos();
        let ref_base = chunk.seq[pos as usize];
        summary.visited_sites += 1;
        self.collect_observations(pileup, ctx, reference_c, summary)?;
        let observations = &self.observations;
        if observations.is_empty() {
            return Ok(());
        }
        let depth = observations.len();
        summary.usable_observations += depth as u64;
        *summary.depth_counts.entry(depth as u32).or_default() += 1;
        let site = model.site(chunk.seq, chunk.tid, pos);
        let mut per_base = [0usize; 4];
        for o in observations {
            per_base[base_index(o.base)] += 1;
        }
        let ref_count = per_base[base_index(ref_base)];
        let bases = [b'A', b'C', b'G', b'T'];
        let (dom_idx, &dom_count) = per_base
            .iter()
            .enumerate()
            .max_by_key(|&(_, &n)| n)
            .expect("non-empty observations");
        let dom_base = bases[dom_idx];
        let spanning = distinct_count(&mut self.spanning_del);
        let indel_masked = distinct_count(&mut self.indel_masked);
        let counts = SiteCounts {
            id: chunk.id,
            pos,
            ref_base,
            depth,
            ref_count,
            dom_base,
            dom_count,
            spanning,
            indel_masked,
            site: &site,
        };
        if depth >= ctx.cfg.min_depth && pos.is_multiple_of(sensitivity::LIMIT_SAMPLE_STRIDE) {
            self.sample_limits(ctx, model, &counts, summary);
        }
        // Each ALT gets its own biallelic record so a low-support noise
        // allele cannot filter a valid allele at the same position.
        // OD keeps total DP explicit when other alleles are present.
        for alt in [b'A', b'C', b'G', b'T']
            .into_iter()
            .filter(|&a| a != ref_base)
        {
            if let Some(line) = self.call_allele(pileup, ctx, model, &counts, alt, summary) {
                records.push(line);
            }
        }
        Ok(())
    }

    /// How few alternate molecules would pass the error test at this site for each of the three
    /// other bases, with this site's own expected errors and the sample's site-to-site variation,
    /// as the smallest allele fraction with enough power: a sample of what the report's detection
    /// limit is made from.
    fn sample_limits(
        &mut self,
        ctx: &ChunkContext,
        model: &ErrorModel,
        s: &SiteCounts,
        summary: &mut CallSummary,
    ) {
        let cfg = ctx.cfg;
        let threshold = cfg.alpha / ctx.ntests as f64;
        for alt in [b'A', b'C', b'G', b'T']
            .into_iter()
            .filter(|&a| a != s.ref_base)
        {
            let scaled =
                model.probabilities(s.site, &self.observations, base_index(alt), &mut self.probs);
            let total: f64 = self.probs.iter().sum();
            let needed = sensitivity::molecules_needed(
                total - scaled,
                scaled,
                threshold,
                Some(model.site_mixing()),
                self.probs.len() as f64,
            )
            .max(cfg.min_alt_count as u32);
            let fraction = sensitivity::detectable_fraction(s.depth as u32, needed);
            *summary
                .site_limits
                .entry(sensitivity::limit_bin(fraction))
                .or_default() += 1;
        }
    }

    /// Fill `observations` with one entry per molecule at the pileup column, and
    /// `spanning_del` with the molecules that delete it.
    fn collect_observations(
        &mut self,
        pileup: &ColumnPileup,
        ctx: &ChunkContext,
        reference_c: &CString,
        summary: &mut CallSummary,
    ) -> Result<()> {
        let (chunk, cfg) = (ctx.chunk, ctx.cfg);
        let id = chunk.id;
        let pos = pileup.pos();
        self.sites.begin();
        self.spanning_del.clear();
        self.indel_masked.clear();
        let primers = ctx.primers.of_contig(id);
        let in_primer = |rec: &Record, end_pos: u64| {
            bam_io::in_primer_end_rec(
                primers,
                rec,
                (rec.pos().max(0) as u64, end_pos),
                pos,
                cfg.reads == ReadKind::Long,
            )
        };
        for aln in pileup.entries() {
            let rec = aln.record;
            let Some(qpos) = aln.qpos else {
                if aln.is_del
                    && !bam_io::is_unusable(rec, cfg.min_mapq, cfg.exclude_duplicates)
                    && !in_primer(rec, aln.end_pos)
                {
                    self.spanning_del.push(aln.molecule);
                }
                continue;
            };
            if bam_io::is_discarded(rec, cfg.exclude_duplicates) {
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
            if in_primer(rec, aln.end_pos) {
                summary.primer_bases += 1;
                summary.skipped_quality_observations += 1;
                continue;
            }
            if aln.junction_masked {
                summary.junction_bases += 1;
                summary.skipped_quality_observations += 1;
                continue;
            }
            if aln.indel_masked {
                self.indel_masked.push(aln.molecule);
                continue;
            }
            // Short reads: a read with an indel, or beside an indel other reads show, may be
            // misaligned. A read whose every indel is its site's dominant one is aligned as the
            // sample's majority is; realigned against the reference, the real differences beside
            // that indel would look doubtful (fixed SNVs next to a fixed indel of a divergent
            // strain), so it is left alone unless it also lies beside a minor indel.
            let beside = (cfg.reads == ReadKind::Short).then_some(|r: &Record, end: u64| {
                let start = r.pos().max(0) as u64;
                let indels = r.raw_cigar().iter().filter(|op| matches!(*op & 0xf, 1 | 2)).count();
                if indels == 0 {
                    return ctx.indel_model.beside_indel(chunk.tid, start, end);
                }
                let mut dominant = 0;
                indel::cigar_events(r, chunk.seq, usize::MAX, &mut 0, |e| {
                    if indel::left_aligned(&e, chunk.seq)
                        .is_some_and(|e| ctx.indel_model.dominant_indel(chunk.tid, &e))
                    {
                        dominant += 1;
                    }
                });
                dominant < indels || ctx.indel_model.beside_minor_indel(chunk.tid, start, end)
            });
            let alignment = self.cache.get(
                aln.uid,
                rec,
                aln.end_pos,
                aln.lead_hard_clip,
                aln.trail_hard_clip,
                primers,
                reference_c,
                chunk.seq.len(),
                beside,
            )?;
            let Some(alignment_error) = alignment.error_at(qpos) else {
                summary.missing_alignment_qualities += 1;
                summary.skipped_quality_observations += 1;
                continue;
            };
            let molecule = alignment.molecule;
            let evidence = alignment.geometry.at(qpos);
            self.sites.add(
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
                    both_strands: false,
                    pair_end_distance: evidence.end_distance,
                    evidence,
                },
                &mut summary.discordant_overlaps,
            );
        }
        self.sites.collect(&mut self.observations, &mut self.disagreeing);
        Ok(())
    }

    /// The record for one alternate allele, `None` when it is not observed or is
    /// filtered and filtered records are not wanted.
    fn call_allele(
        &mut self,
        pileup: &ColumnPileup,
        ctx: &ChunkContext,
        model: &ErrorModel,
        s: &SiteCounts,
        alt: u8,
        summary: &mut CallSummary,
    ) -> Option<RecordLine> {
        let cfg = ctx.cfg;
        let (id, pos, ref_base, depth, ref_count) = (s.id, s.pos, s.ref_base, s.depth, s.ref_count);
        let observations = &self.observations;
        let (mut count, mut forward, mut reverse) = (0usize, 0usize, 0usize);
        let (mut sum_bq, mut sum_mq, mut sum_aq) = (0f64, 0f64, 0f64);
        for o in observations.iter().filter(|o| o.base == alt) {
            count += 1;
            forward += usize::from(o.both_strands || !o.reverse);
            reverse += usize::from(o.both_strands || o.reverse);
            sum_bq += o.bq as f64;
            sum_mq += o.mq as f64;
            sum_aq += o.alignment_phred();
        }
        if count == 0 {
            return None;
        }
        summary.candidate_alleles += 1;
        let alt_index = base_index(alt);
        let has_dominant_other =
            s.dom_base != ref_base && s.dom_base != alt && s.dom_count * 2 > depth;
        let dom_site = has_dominant_other
            .then(|| model.site_with_base(ctx.chunk.seq, ctx.chunk.tid, pos, base_index(s.dom_base)));
        let dominant = dom_site.as_ref().map(|ds| {
            let w = s.dom_count as f64 / (ref_count + s.dom_count) as f64;
            (ds, w)
        });
        let site_scaled = model.probabilities_with_dominant(
            s.site,
            dominant,
            observations,
            alt_index,
            &mut self.probs,
        );
        let (p, method, ln_p) = candidate_test(&self.probs, count);
        let total: f64 = self.probs.iter().sum();
        let molecules = self.probs.len();
        // Below the linkage floor an allele may pass by linkage only when the sequencing-error null
        // alone, without the learned site-level excess (which the sample's own strain can make
        // up), rejects it.
        let beyond_error = || {
            let (p_spread, _) =
                model.widen_scored_without_excess(p, ln_p, count, total, site_scaled, molecules);
            method != "CHERNOFF_UPPER" && (p_spread * ctx.ntests as f64).min(1.0) <= cfg.alpha
        };
        let (p, ln_p) = model.widen_scored(p, ln_p, count, total, site_scaled, molecules);
        summary.snv_pvalues.push(p);
        let lperr = lperr_from_ln(ln_p, p);
        let corrected = (p * ctx.ntests as f64).min(1.0);
        // A molecule seen on both strands counts once on each: a one-strand artefact makes the
        // mates disagree, and that molecule is dropped.
        // Molecules seen on one strand go to the strand test; those whose mates agree on opposite
        // strands, and those whose mates disagree, to the mate-pair test.
        let mut strands = artifact::StrandTable::default();
        // Every molecule on the strands it was read on, for the linkage exemption's balance.
        let mut all_strands = artifact::StrandTable::default();
        let mut pairs = artifact::MatePairs::default();
        for o in observations.iter().filter(|o| {
            o.base == alt || o.base == ref_base || (has_dominant_other && o.base == s.dom_base)
        }) {
            pairs.add(o.evidence.stratum, o.both_strands, o.base == alt);
            if o.both_strands {
                all_strands.add(o.evidence.stratum, false, o.base == alt);
                all_strands.add(o.evidence.stratum, true, o.base == alt);
            } else {
                strands.add(o.evidence.stratum, o.reverse, o.base == alt);
                all_strands.add(o.evidence.stratum, o.reverse, o.base == alt);
            }
        }
        pairs.disagree = self.disagreeing.iter().filter(|b| b.contains(&alt)).count();
        let (mate_agree, mate_disagree) = (pairs.agree(), pairs.disagree);
        let strand = strands.test();
        let (strand_p, sor) = (strand.p, strand.sor);
        let other_depth = depth - ref_count - count;
        // The test above sets the allele against the reference molecules. An allele held by most
        // of a site's molecules leaves too few reference reads to say what split to expect (a
        // handful of reference errors is often one-stranded): long reads judge it against all
        // molecules below, and short reads bypass it when the alt split fits the site's overall
        // strand balance.
        let test_p = if count > depth - count
            && (cfg.reads == ReadKind::Long || strand.site_balance >= 0.1)
        {
            1.0
        } else {
            strand_p
        };
        let mut filters = statistical_filters(cfg, depth, count, method, corrected, test_p, sor);
        if pairs.artefact() {
            if !filters.contains(&"STRAND_BIAS") {
                filters.push("STRAND_BIAS");
            }
        } else if pairs.confirms() {
            filters.retain(|f| *f != "STRAND_BIAS");
        }
        if cfg.reads == ReadKind::Long && !filters.contains(&"STRAND_BIAS") {
            let long_strand = if other_depth > 0 {
                let mut all_strands = artifact::StrandTable::default();
                for o in observations {
                    all_strands.add(o.evidence.stratum, o.reverse, o.base == alt);
                }
                all_strands.test()
            } else {
                strand
            };
            let long_other_p = if count > depth - count {
                1.0
            } else {
                long_strand.p
            };
            if site_test::long_strand_bias(
                &long_strand,
                long_other_p,
                cfg.artifact.sor_max,
                &cfg.tuning,
            ) {
                filters.push("STRAND_BIAS");
            }
        }
        let mut read_end = false;
        let mut fragment_end = false;
        let artifact_info = artifact_info(summary, sor, &filters, || {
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
            let assessment = artifact::assess(id, pos, &[alt], &alt_evidence, &pool);
            read_end = assessment.read_end_bias();
            // Mostly agreeing pairs with the allele near both mates' ends: a fragment end, which a
            // haplotype's read geometry does not explain.
            let at_end = observations
                .iter()
                .filter(|o| o.base == alt && o.both_strands && assessment.near_end(o.pair_end_distance))
                .count();
            fragment_end = read_end && 2 * at_end >= alt_evidence.len();
            assessment.info()
        });
        if read_end {
            filters.push("READ_END");
        }
        // A haplotype's own read geometry is not an artefact: an allele whose
        // molecules carry another minor allele nearby is exempt.
        let mut exemption = String::new();
        // A haplotype seen in agreeing mates is on both strands even when its molecules seen on one
        // strand lean to one side (the test above leaves the pairs out). Not for an error-test
        // lift: an amplicon template error is read in overlapping mates too.
        let eligible =
            |balance| linkage::exemption_eligible(cfg, &filters, count, (forward, reverse), depth, balance);
        let pairs_count = !filters.contains(&"ERROR_TEST");
        let min_partners = if !fragment_end
            && (eligible(strand.balance)
                || (pairs_count && eligible(1.0) && eligible(all_strands.test().balance)))
        {
            1
        } else if cfg.reads == ReadKind::Short
            && !fragment_end
            && linkage::below_floor_linkage_eligible(
                cfg,
                &filters,
                count,
                (forward, reverse),
                depth,
                strand.balance,
            )
            && beyond_error()
        {
            linkage::BELOW_FLOOR_PARTNERS
        } else {
            0
        };
        if min_partners > 0 {
            let need_both_strands = filters.contains(&"ERROR_TEST");
            if let Some(link) =
                linkage::snv_linkage(pileup, ctx, pos, alt, need_both_strands, min_partners)
            {
                exemption = format!(";LINKX={};LINKXF={}", link.info(), filters.join("&"));
                filters.clear();
            }
        }
        let spanning = s.spanning;
        let excluded = spanning + s.indel_masked;
        let all = (depth + excluded) as f64;
        let af_all = count as f64 / all;
        if cfg.reads == ReadKind::Long {
            let spanning_del = excluded > 0
                && excluded as f64 / all >= LONG_SPANNING_DEL_MIN_SHARE
                && af_all < LONG_SPANNING_DEL_MAX_AF;
            if spanning_del
                || ctx.indel_model.compensating_indel(
                    ctx.chunk.tid,
                    ctx.chunk.seq,
                    pos as usize,
                    alt,
                    af_all,
                )
            {
                filters.push("SPANNING_DEL");
            }
        } else if spanning > 0
            && spanning as f64 / all >= SHORT_SPANNING_DEL_MIN_SHARE
            && af_all < SHORT_SPANNING_DEL_MAX_AF
        {
            filters.push("SPANNING_DEL");
        }
        let allele_fraction = format!("{:.8}", count as f64 / depth as f64);
        let span_info = if spanning > 0 {
            format!(
                ";SD={spanning};AFALL={:.8}",
                count as f64 / (depth + spanning) as f64
            )
        } else {
            String::new()
        };
        let info_prefix = format!(
            "DP={depth};AD={ref_count},{count};OD={other_depth};AF={allele_fraction};PERR={p:.8e};PCORR={corrected:.8e};LPERR={lperr:.4};PMETHOD={method};SBP={strand_p:.8e};SAF={forward};SAR={reverse};MPA={mate_agree};MPD={mate_disagree};MBQ={:.2};MMQ={:.2};MAQ={:.2};{artifact_info}{span_info}",
            sum_bq / count as f64,
            sum_mq / count as f64,
            sum_aq / count as f64,
        );
        let min_partners =
            if linkage::long_snv_linkage_eligible(cfg, &filters, count, forward, depth, strand.balance) {
                1
            } else if cfg.reads == ReadKind::Long
                && linkage::below_floor_linkage_eligible(
                    cfg,
                    &filters,
                    count,
                    (forward, count - forward),
                    depth,
                    strand.balance,
                )
                && beyond_error()
            {
                linkage::BELOW_FLOOR_PARTNERS
            } else {
                0
            };
        if min_partners > 0 {
            self.pending_long_link.push(PendingLongSnv {
                query: linkage::SnvLinkQuery {
                    pos,
                    alt,
                    count,
                    depth,
                    min_partners,
                },
                ref_base,
                ref_count,
                other_depth,
                filters,
                info_prefix,
                allele_fraction,
            });
            return None;
        }
        Self::finish_record(
            cfg,
            id,
            pos,
            ref_base,
            alt,
            depth,
            ref_count,
            count,
            other_depth,
            &allele_fraction,
            &info_prefix,
            &exemption,
            filters,
            summary,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn finish_record(
        cfg: &crate::config::CallerConfig,
        id: &str,
        pos: u64,
        ref_base: u8,
        alt: u8,
        depth: usize,
        ref_count: usize,
        count: usize,
        other_depth: usize,
        allele_fraction: &str,
        info_prefix: &str,
        exemption: &str,
        mut filters: Vec<&'static str>,
        summary: &mut CallSummary,
    ) -> Option<RecordLine> {
        summary
            .af_bands
            .observe(false, &mut filters, count, depth, cfg.min_af);
        tally_artifact_filters(summary, &filters);
        if filters.is_empty() {
            summary.pass_alleles += 1;
        }
        filters.sort_unstable();
        let (filter, as_filter) = filter_fields(&filters);
        if !(cfg.emit_filtered || filter == "PASS") {
            return None;
        }
        let info = format!("{info_prefix}{exemption};AS_FILTER={as_filter}");
        let (keys, lead) = site_test::format_keys(site_test::genotype(cfg, count, depth));
        Some((
            pos + 1,
            (ref_base as char).to_string(),
            (alt as char).to_string(),
            format!(
                "{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\t{keys}\t{lead}{depth}:{ref_count},{count}:{other_depth}:{allele_fraction}",
                pos + 1,
                ref_base as char,
                alt as char
            ),
        ))
    }

    /// Resolve the chunk's long-read SNV haplotype linkage tests at or above the linkage floor in
    /// one batched BAM pass and emit their final records. Those below the floor are returned: a
    /// strain below 1% has no common substitution to link to, only its other alleles, which the
    /// chunk's boundaries would cut off.
    pub(crate) fn finish_chunk(
        &mut self,
        bam: &mut rust_htslib::bam::IndexedReader,
        ctx: &ChunkContext,
        summary: &mut CallSummary,
        records: &mut Vec<RecordLine>,
    ) -> Result<DeferredLinkage> {
        let pending = std::mem::take(&mut self.pending_long_link);
        let positions = pending.iter().map(|p| p.query.pos).collect();
        let (deferred, now): (Vec<_>, Vec<_>) = pending
            .into_iter()
            .partition(|p| p.query.min_partners >= linkage::BELOW_FLOOR_PARTNERS);
        Self::resolve_linkage(bam, ctx, now, &[], summary, records)?;
        Ok(DeferredLinkage {
            pending: deferred,
            positions,
        })
    }

    /// Resolve a contig's long-read SNVs below the linkage floor (in position order) with every
    /// linkage query position of the contig (`partners`, sorted) among the partner sites, so the
    /// result does not depend on how the contig was cut into chunks. Since every query is a partner
    /// site, how the queries are grouped does not matter either: each group spans at most
    /// [`linkage::HAP_MAX_REACH`], which bounds the sites one pass tallies.
    pub(crate) fn resolve_deferred(
        bam: &mut rust_htslib::bam::IndexedReader,
        ctx: &ChunkContext,
        pending: Vec<PendingLongSnv>,
        partners: &[u64],
        summary: &mut CallSummary,
    ) -> Result<Vec<RecordLine>> {
        let mut records = Vec::new();
        let mut group = Vec::new();
        for p in pending {
            if group.first().is_some_and(|first: &PendingLongSnv| {
                p.query.pos > first.query.pos + linkage::HAP_MAX_REACH as u64
            }) {
                Self::resolve_linkage(bam, ctx, std::mem::take(&mut group), partners, summary, &mut records)?;
            }
            group.push(p);
        }
        Self::resolve_linkage(bam, ctx, group, partners, summary, &mut records)?;
        Ok(records)
    }

    fn resolve_linkage(
        bam: &mut rust_htslib::bam::IndexedReader,
        ctx: &ChunkContext,
        pending: Vec<PendingLongSnv>,
        partners: &[u64],
        summary: &mut CallSummary,
        records: &mut Vec<RecordLine>,
    ) -> Result<()> {
        if pending.is_empty() {
            return Ok(());
        }
        let queries: Vec<linkage::SnvLinkQuery> = pending
            .iter()
            .map(|p| linkage::SnvLinkQuery {
                pos: p.query.pos,
                alt: p.query.alt,
                count: p.query.count,
                depth: p.query.depth,
                min_partners: p.query.min_partners,
            })
            .collect();
        let links = linkage::snv_haplotype_linkage_batch(bam, ctx, &queries, partners)?;
        for (mut p, link) in pending.into_iter().zip(links) {
            let exemption = if let Some(link) = link {
                p.filters.sort_unstable();
                let lifted = p.filters.join("&");
                p.filters.clear();
                format!(";LINKX={};LINKXF={lifted}", link.info())
            } else {
                String::new()
            };
            if let Some(line) = Self::finish_record(
                ctx.cfg,
                ctx.chunk.id,
                p.query.pos,
                p.ref_base,
                p.query.alt,
                p.query.depth,
                p.ref_count,
                p.query.count,
                p.other_depth,
                &p.allele_fraction,
                &p.info_prefix,
                &exemption,
                p.filters,
                summary,
            ) {
                records.push(line);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    use std::ffi::CString;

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
        let errors = alignment_errors(&r, &c_reference, reference.len()).unwrap();
        let cache = CachedAlignment {
            errors: AlignmentErrors::Baq(errors),
            molecule: 0,
            geometry: artifact::ReadGeometry::from_record_with_span(&r, 50, 0, 0, &[]),
        };
        for qpos in 0..sequence.len() {
            let e = cache.error_at(qpos).unwrap();
            assert!(e < 0.01, "alignment error {e} at read offset {qpos}");
        }
    }
}
