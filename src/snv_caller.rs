//! Per-read observations and alignment-error cache for SNV calling.

use crate::artifact;
use crate::bam_io;
use crate::chunk::ChunkContext;
use crate::config::ReadKind;
use crate::error_model::{ErrorModel, SiteContext};
use crate::linkage;
use crate::read_identity::{molecule_key, read_key, KeyMap, SiteMolecules};
use crate::reference::{base_index, is_acgt};
use crate::sensitivity;
use crate::site_test::{
    self, artifact_info, candidate_test, filter_fields, lperr_from_ln, statistical_filters,
    tally_artifact_filters,
};
use crate::stats::phred_error;
use crate::summary::CallSummary;
use anyhow::{bail, Result};
use rust_htslib::bam::pileup::Pileup;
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
/// Marks a long-read base skipped because it lies beside an alignment indel.
const INDEL_MASKED_ERROR: u16 = u16::MAX - 1;

/// What the pileup loop needs to remember about one read: the per-base
/// alignment-error estimate, held as two quality bytes per base (16 times
/// smaller than one `f64` plus a tag), and the molecule the read belongs to.
pub(crate) struct CachedAlignment {
    pub(crate) errors: Box<[u16]>,
    pub(crate) molecule: u32,
}

impl CachedAlignment {
    /// Alignment error at read offset `qpos`, `None` if it is missing.
    pub(crate) fn error_at(&self, qpos: usize) -> Option<f64> {
        let code = *self.errors.get(qpos)?;
        if code == NO_ALIGNMENT_ERROR || code == INDEL_MASKED_ERROR {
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

    pub(crate) fn is_indel_masked(&self, qpos: usize) -> bool {
        self.errors.get(qpos).copied() == Some(INDEL_MASKED_ERROR)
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
    /// whether the read may be misaligned (see [`alignment_errors`]).
    pub(crate) fn get(
        &mut self,
        r: &Record,
        reference: &CString,
        reference_len: usize,
        misaligned: Option<impl FnOnce(u64) -> bool>,
    ) -> Result<&CachedAlignment> {
        let key = read_key(&mut self.scratch, r);
        match self.by_read.entry(key) {
            hash_map::Entry::Occupied(entry) => Ok(entry.into_mut()),
            hash_map::Entry::Vacant(slot) => {
                let end = r.cigar().end_pos().max(r.pos()) as u64;
                let has_indel = r.raw_cigar().iter().any(|op| matches!(op & 0xf, 1 | 2));
                let is_long = misaligned.is_none();
                let mut errors = if misaligned.is_some_and(|beside| has_indel || beside(end)) {
                    alignment_errors(r, reference, reference_len)?
                } else {
                    // No sign of an indel in or around the read, or long reads, where
                    // every read has indels and the model does not apply: the bases
                    // are taken where the aligner put them.
                    r.qual()
                        .iter()
                        .map(|&q| u16::from(q) << 8 | u16::from(q))
                        .collect()
                };
                if is_long && has_indel {
                    bam_io::mask_indel_neighbors(
                        r,
                        &mut errors,
                        INDEL_MASKED_ERROR,
                        bam_io::LONG_SNV_INDEL_MARGIN,
                    );
                }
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

/// Number of distinct values; sorts and removes duplicates in place.
pub(crate) fn distinct_count(keys: &mut Vec<u128>) -> usize {
    keys.sort_unstable();
    keys.dedup();
    keys.len()
}

/// A sorted output line: position, REF, ALT, and the full record text.
pub(crate) type RecordLine = (u64, String, String, String);

/// Per-chunk SNV state: the alignment cache and the buffers reused at every site.
#[derive(Default)]
pub(crate) struct SnvCaller {
    cache: AlignmentCache,
    sites: SiteMolecules,
    observations: Vec<Observation>,
    probs: Vec<f64>,
    /// Molecules that delete the current base: they have no base to count, but they
    /// are part of the population the alternate fraction should be read against.
    spanning_del: Vec<u128>,
    /// Long reads: molecules skipped at this base because it lies beside an alignment indel.
    indel_masked: Vec<u128>,
    del_scratch: Vec<u8>,
}

/// Long reads: filter a substitution `SPANNING_DEL` when at least this share of
/// covering molecules delete the base (or are masked beside an alignment indel)
/// while its alternate fraction over all molecules stays below [`LONG_SPANNING_DEL_MAX_AF`].
pub(crate) const LONG_SPANNING_DEL_MIN_SHARE: f64 = 0.50;
pub(crate) const LONG_SPANNING_DEL_MAX_AF: f64 = 0.05;

/// What every alternate allele at one site is read against.
struct SiteCounts<'a> {
    id: &'a str,
    pos: u64,
    ref_base: u8,
    depth: usize,
    ref_count: usize,
    forward: usize,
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
        pileup: &Pileup,
        ctx: &ChunkContext,
        reference_c: &CString,
        model: &ErrorModel,
        summary: &mut CallSummary,
        records: &mut Vec<RecordLine>,
    ) -> Result<()> {
        let chunk = ctx.chunk;
        let pos = pileup.pos() as u64;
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
        let ref_count = observations.iter().filter(|o| o.base == ref_base).count();
        let forward = observations.iter().filter(|o| !o.reverse).count();
        let spanning = distinct_count(&mut self.spanning_del);
        let indel_masked = distinct_count(&mut self.indel_masked);
        let counts = SiteCounts {
            id: chunk.id,
            pos,
            ref_base,
            depth,
            ref_count,
            forward,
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
            let phi = if total > 0.0 {
                model.dispersion() * (scaled / total).powi(2)
            } else {
                0.0
            };
            let needed =
                sensitivity::molecules_needed(total, threshold, phi).max(cfg.min_alt_count as u32);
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
        pileup: &Pileup,
        ctx: &ChunkContext,
        reference_c: &CString,
        summary: &mut CallSummary,
    ) -> Result<()> {
        let (chunk, cfg) = (ctx.chunk, ctx.cfg);
        let id = chunk.id;
        let pos = pileup.pos() as u64;
        self.sites.begin();
        self.spanning_del.clear();
        self.indel_masked.clear();
        let primers = ctx.primers.of_contig(id);
        let primer = ctx.primers.interval(id, pos);
        let from_primer = |rec: &Record| primer.is_some_and(|p| bam_io::from_primer(rec, p));
        for aln in pileup.alignments() {
            let Some(qpos) = aln.qpos() else {
                if aln.is_del() {
                    let rec = aln.record();
                    if !bam_io::is_unusable(&rec, cfg.min_mapq, cfg.exclude_duplicates)
                        && !from_primer(&rec)
                    {
                        self.spanning_del
                            .push(molecule_key(&mut self.del_scratch, &rec));
                    }
                }
                continue;
            };
            let rec = aln.record();
            if bam_io::is_discarded(&rec, cfg.exclude_duplicates) {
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
            if from_primer(&rec) {
                summary.primer_bases += 1;
                summary.skipped_quality_observations += 1;
                continue;
            }
            if cfg.reads == ReadKind::Long && bam_io::beside_junction(&rec, qpos) {
                summary.junction_bases += 1;
                summary.skipped_quality_observations += 1;
                continue;
            }
            let beside = (cfg.reads == ReadKind::Short).then_some(|end| {
                ctx.indel_model
                    .beside_indel(chunk.tid, rec.pos().max(0) as u64, end)
            });
            let alignment = self.cache.get(&rec, reference_c, chunk.seq.len(), beside)?;
            if alignment.is_indel_masked(qpos) {
                self.indel_masked
                    .push(molecule_key(&mut self.del_scratch, &rec));
                continue;
            }
            let Some(alignment_error) = alignment.error_at(qpos) else {
                summary.missing_alignment_qualities += 1;
                summary.skipped_quality_observations += 1;
                continue;
            };
            let molecule = alignment.molecule;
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
                    evidence: artifact::ReadEvidence::from_record(&rec, qpos, primers),
                },
                &mut summary.discordant_overlaps,
            );
        }
        self.sites.collect(&mut self.observations);
        Ok(())
    }

    /// The record for one alternate allele, `None` when it is not observed or is
    /// filtered and filtered records are not wanted.
    fn call_allele(
        &mut self,
        pileup: &Pileup,
        ctx: &ChunkContext,
        model: &ErrorModel,
        s: &SiteCounts,
        alt: u8,
        summary: &mut CallSummary,
    ) -> Option<RecordLine> {
        let cfg = ctx.cfg;
        let (id, pos, ref_base, depth, ref_count) = (s.id, s.pos, s.ref_base, s.depth, s.ref_count);
        let observations = &self.observations;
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
            return None;
        }
        summary.candidate_alleles += 1;
        let reverse = count - forward;
        let alt_index = base_index(alt);
        let site_scaled = model.probabilities(s.site, observations, alt_index, &mut self.probs);
        let (p, method, ln_p) = candidate_test(&self.probs, count);
        let total: f64 = self.probs.iter().sum();
        let (p, ln_p) = model.widen_scored(p, ln_p, count, total, site_scaled);
        let lperr = lperr_from_ln(ln_p, p);
        let corrected = (p * ctx.ntests as f64).min(1.0);
        let mut strands = artifact::StrandTable::default();
        for o in observations
            .iter()
            .filter(|o| o.base == alt || o.base == ref_base)
        {
            strands.add(o.evidence.stratum, o.reverse, o.base == alt);
        }
        let strand = strands.test();
        let (strand_p, sor) = (strand.p, strand.sor);
        let mut filters = statistical_filters(cfg, depth, count, method, corrected, strand_p, sor);
        if cfg.reads == ReadKind::Long && !filters.contains(&"STRAND_BIAS") {
            let site_forward = s.forward as f64 / depth as f64;
            let expected = count as f64 * site_forward;
            let large = (forward as f64) < crate::indel_caller::LONG_STRAND_MIN_SHARE * expected
                || (reverse as f64)
                    < crate::indel_caller::LONG_STRAND_MIN_SHARE * (count as f64 - expected);
            if (count < crate::indel_caller::LONG_STRAND_MAX_COUNT || large)
                && crate::stats::binomial_two_sided(forward, count, site_forward)
                    < crate::indel_caller::LONG_STRAND_ALPHA
            {
                filters.push("STRAND_BIAS");
            }
        }
        let mut read_end = false;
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
            assessment.info()
        });
        if read_end {
            filters.push("READ_END");
        }
        // A haplotype's own read geometry is not an artefact: an allele whose
        // molecules carry another minor allele nearby is exempt.
        let mut exemption = String::new();
        if linkage::exemption_eligible(cfg, &filters, count, depth, strand.balance) {
            if let Some(link) = linkage::snv_linkage(pileup, ctx, pos, alt) {
                exemption = format!(";LINKX={};LINKXF={}", link.info(), filters.join("&"));
                filters.clear();
            }
        }
        let spanning = s.spanning;
        let excluded = spanning + s.indel_masked;
        if cfg.reads == ReadKind::Long && excluded > 0 {
            let all = (depth + excluded) as f64;
            if excluded as f64 / all >= LONG_SPANNING_DEL_MIN_SHARE
                && (count as f64 / all) < LONG_SPANNING_DEL_MAX_AF
            {
                filters.push("SPANNING_DEL");
            }
        }
        summary
            .af_bands
            .observe(false, &mut filters, count, depth, cfg.min_af);
        tally_artifact_filters(summary, &filters);
        if filters.is_empty() {
            summary.pass_alleles += 1;
        }
        filters.sort_unstable();
        let (filter, as_filter) = filter_fields(&filters);
        let other_depth = depth - ref_count - count;
        let allele_fraction = format!("{:.8}", count as f64 / depth as f64);
        let span_info = if spanning > 0 {
            format!(
                ";SD={spanning};AFALL={:.8}",
                count as f64 / (depth + spanning) as f64
            )
        } else {
            String::new()
        };
        let info = format!(
            "DP={depth};AD={ref_count},{count};OD={other_depth};AF={allele_fraction};PERR={p:.8e};PCORR={corrected:.8e};LPERR={lperr:.4};PMETHOD={method};SBP={strand_p:.8e};SAF={forward};SAR={reverse};MBQ={:.2};MMQ={:.2};MAQ={:.2};{artifact_info}{span_info}{exemption};AS_FILTER={as_filter}",
            sum_bq / count as f64,
            sum_mq / count as f64,
            sum_aq / count as f64,
        );
        if !(cfg.emit_filtered || filter == "PASS") {
            return None;
        }
        let (keys, lead) = site_test::format_keys(site_test::genotype(cfg, count, depth));
        Some((
            pos + 1,
            (ref_base as char).to_string(),
            (alt as char).to_string(),
            format!("{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\t{keys}\t{lead}{depth}:{ref_count},{count}:{other_depth}:{allele_fraction}",
                pos + 1, ref_base as char, alt as char),
        ))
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
            errors,
            molecule: 0,
        };
        for qpos in 0..sequence.len() {
            let e = cache.error_at(qpos).unwrap();
            assert!(e < 0.01, "alignment error {e} at read offset {qpos}");
        }
    }
}
