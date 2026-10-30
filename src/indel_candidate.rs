//! Indel alleles found at pileup anchors, merged across anchors and written as records.

use crate::chunk::ChunkContext;
use crate::linkage::{linkage_eligible, linkage_evidence};
use crate::site_test::{self, filter_fields, tally_artifact_filters};
use crate::snv_caller::RecordLine;
use crate::summary::CallSummary;
use anyhow::Result;
use rust_htslib::bam;
use std::collections::{btree_map, BTreeMap};

/// A tested indel allele with everything its record reports.
pub(crate) struct IndelCandidate {
    pub(crate) pos: u64,
    pub(crate) reference: String,
    pub(crate) alternate: String,
    pub(crate) raw_pos: u64,
    pub(crate) kind: &'static str,
    /// Homopolymer run after the anchor: its base and length.
    pub(crate) hrun: (u8, usize),
    /// Haploid genotype, only when `--genotype-min-af` was given.
    pub(crate) genotype: Option<&'static str>,
    pub(crate) depth: usize,
    pub(crate) ref_depth: usize,
    pub(crate) count: usize,
    pub(crate) other_depth: usize,
    pub(crate) forward: usize,
    pub(crate) reverse: usize,
    pub(crate) p: f64,
    pub(crate) corrected: f64,
    pub(crate) lperr: f64,
    pub(crate) method: &'static str,
    pub(crate) strand_p: f64,
    pub(crate) mean_indel_q: f64,
    /// None when no supporting molecule has an alignment quality.
    pub(crate) mean_alignment_q: Option<f64>,
    pub(crate) cigar_only: bool,
    pub(crate) mean_mapping_q: f64,
    /// Unscored molecules that could have supported or contradicted this allele.
    pub(crate) unscored: usize,
    pub(crate) filters: Vec<&'static str>,
    pub(crate) artifact_info: String,
    /// Set when the linkage rescue passed this allele.
    pub(crate) link: Option<String>,
}

/// Allele fraction below which a one-base indel in a homopolymer run is reported as slippage-like.
pub(crate) const SLIPPAGE_MAX_AF: f64 = 0.03;
/// Shortest homopolymer run beside which a one-base indel is reported as slippage-like.
pub(crate) const SLIPPAGE_MIN_RUN: usize = 3;

impl IndelCandidate {
    /// A one-base insertion or deletion of the base of the homopolymer run it sits against, in a run
    /// of at least [`SLIPPAGE_MIN_RUN`] bases at a low allele fraction: the usual signature of
    /// polymerase or reverse-transcriptase slippage, which is common and reproduces at a site.
    pub(crate) fn looks_like_slippage(&self) -> bool {
        let (reference, alternate) = (self.reference.as_bytes(), self.alternate.as_bytes());
        let event_base = match (reference.len(), alternate.len()) {
            (1, 2) => alternate[1],
            (2, 1) => reference[1],
            _ => return false,
        };
        event_base.to_ascii_uppercase() == self.hrun.0
            && self.hrun.1 >= SLIPPAGE_MIN_RUN
            && (self.count as f64 / self.depth as f64) < SLIPPAGE_MAX_AF
    }

    pub(crate) fn render(&self, id: &str) -> RecordLine {
        let (filter, as_filter) = filter_fields(&self.filters);
        let af = format!("{:.8}", self.count as f64 / self.depth as f64);
        let miaq = self
            .mean_alignment_q
            .map_or_else(|| ".".to_owned(), |q| format!("{q:.2}"));
        let info = format!(
            "DP={};AD={},{};OD={};AF={af};PERR={:.8e};PCORR={:.8e};LPERR={:.4};PMETHOD={};SBP={:.8e};SAF={};SAR={};MMQ={:.2};MIQ={:.2};MIAQ={};RAWPOS={};VARIANT_TYPE={};HRUN={};HRUNB={};UNSCORED={};{};AS_FILTER={}",
            self.depth, self.ref_depth, self.count, self.other_depth,
            self.p, self.corrected, self.lperr, self.method, self.strand_p,
            self.forward, self.reverse, self.mean_mapping_q,
            self.mean_indel_q, miaq, self.raw_pos, self.kind, self.hrun.1, self.hrun.0 as char, self.unscored,
            self.artifact_info,
            as_filter
        );
        let info = match &self.link {
            Some(link) => format!("{info};LINK={link}"),
            None => info,
        };
        let (keys, lead) = site_test::format_keys(self.genotype);
        let line = format!(
            "{id}\t{}\t.\t{}\t{}\t.\t{filter}\t{info}\t{keys}\t{lead}{}:{},{}:{}:{af}",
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

/// Merge the alleles found at different raw anchors, apply the allele-fraction
/// floor and the linkage rescue, and add a record for each reportable allele.
pub(crate) fn finish_indels(
    bam: &mut bam::IndexedReader,
    ctx: &ChunkContext,
    candidates: Vec<IndelCandidate>,
    summary: &mut CallSummary,
    records: &mut Vec<RecordLine>,
) -> Result<()> {
    let (chunk, cfg) = (ctx.chunk, ctx.cfg);
    let mut by_allele: BTreeMap<(u64, String, String), IndelCandidate> = BTreeMap::new();
    for candidate in candidates {
        let key = (
            candidate.pos,
            candidate.reference.clone(),
            candidate.alternate.clone(),
        );
        match by_allele.entry(key) {
            btree_map::Entry::Vacant(v) => {
                v.insert(candidate);
            }
            btree_map::Entry::Occupied(mut o) => {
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
                chunk.seq,
                &candidate,
                cfg,
                (ctx.ntests / 3) * 2,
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
        tally_artifact_filters(summary, &candidate.filters);
        if candidate.filters.contains(&"INDEL_QUALITY_INCOMPLETE") {
            summary.incomplete_indel_alleles += 1;
        }
        if candidate.filters.is_empty() {
            summary.indel_pass_alleles += 1;
            if candidate.looks_like_slippage() {
                summary.slippage_like_indels += 1;
            }
        }
        if cfg.emit_filtered || candidate.filters.is_empty() {
            records.push(candidate.render(chunk.id));
        }
    }
    Ok(())
}
