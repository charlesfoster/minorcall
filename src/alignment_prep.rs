//! Streaming BAM annotation with native base and indel alignment qualities.

use crate::alignment_quality;
use crate::bam_io::{self, BamIo};
use crate::{read_fasta, Reference};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::record::{Aux, Record};
use rust_htslib::{bam, bam::Read};
use serde::Serialize;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, Serialize)]
pub struct AlignmentPrepConfig {
    /// Replace existing lb/ai/ad tags with native estimates.
    pub redo: bool,
    /// Include a base-alignment-quality lb tag in addition to ai/ad.
    pub include_lb: bool,
    /// Longest CIGAR insertion or deletion scored for ai/ad; longer events get
    /// Q0 at their anchor.
    pub max_event: usize,
}

impl Default for AlignmentPrepConfig {
    fn default() -> Self {
        Self {
            redo: false,
            include_lb: true,
            max_event: alignment_quality::DEFAULT_MAX_EVENT,
        }
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct AlignmentPrepSummary {
    pub method: &'static str,
    pub config: Option<AlignmentPrepConfig>,
    pub records_written: u64,
    pub lb_added: u64,
    pub ai_added: u64,
    pub ad_added: u64,
    /// Records with an indel longer than `max_event`; their anchors hold Q0.
    pub unsupported_indel_records: u64,
    pub unsupported_events: u64,
    pub skipped_missing_base_qualities: u64,
    pub skipped_unresolved_alignments: u64,
    pub output_bam: PathBuf,
    pub output_index: PathBuf,
    pub temporary_output_removed: bool,
}

fn valid_tag(r: &Record, tag: &[u8]) -> bool {
    matches!(r.aux(tag), Ok(Aux::String(s)) if s.len() == r.seq_len()
        && s.as_bytes().iter().all(|b| (33..=126).contains(b)))
}

/// Whether a record needs native alignment-quality generation for requested
/// tags. Events longer than `max_event` are not scored, so they never count as
/// missing.
pub fn missing_tags(r: &Record, include_lb: bool, max_event: usize) -> bool {
    if r.is_unmapped() || r.seq_len() == 0 {
        return false;
    }
    (include_lb && !valid_tag(r, b"lb")) || alignment_quality::has_missing_event_tags(r, max_event)
}

/// Scan an input BAM for requested missing tags without changing it.
pub fn bam_has_missing_tags(bam_path: &Path, include_lb: bool, max_event: usize) -> Result<bool> {
    bam_has_missing_tags_with(bam_path, include_lb, max_event, &BamIo::default())
}

/// [`bam_has_missing_tags`] decompressing on `io.threads` threads.
pub fn bam_has_missing_tags_with(
    bam_path: &Path,
    include_lb: bool,
    max_event: usize,
    io: &BamIo,
) -> Result<bool> {
    let mut reader = io
        .reader(bam_path)
        .with_context(|| format!("opening {} to inspect alignment tags", bam_path.display()))?;
    for record in reader.records() {
        if missing_tags(&record?, include_lb, max_event) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `@CO` comment marking a BAM that has been through native annotation.
pub const HEADER_COMMENT: &[u8] = b"minorcall_alignment_quality=native_pair_hmm_v1; lb/ai/ad; LoFreq-inspired independent Rust implementation";

/// Adds native lb/ai/ad tags to records one at a time and tallies the
/// preparation summary. Used by [`annotate_bam`] and, as an extra step of the
/// BI/BD rewriting pass, by the caller's automatic preparation.
pub struct Annotator<'a> {
    reference: &'a Reference,
    /// Contig names by reference id.
    names: Vec<String>,
    /// The output needs a CSI index because a contig is too long for BAI.
    csi: bool,
    config: AlignmentPrepConfig,
    summary: AlignmentPrepSummary,
}

impl<'a> Annotator<'a> {
    /// Check that the BAM and FASTA agree on contigs and lengths.
    pub fn new(
        reference: &'a Reference,
        header: bam::HeaderView,
        config: &AlignmentPrepConfig,
    ) -> Result<Self> {
        let mut names = Vec::new();
        for tid in 0..header.target_count() {
            let id = std::str::from_utf8(header.tid2name(tid))?;
            let Some(seq) = reference.get(id) else {
                bail!("BAM contig {id} absent from FASTA");
            };
            if header.target_len(tid) != Some(seq.len() as u64) {
                bail!("BAM and FASTA lengths differ for {id}");
            }
            names.push(id.to_owned());
        }
        Ok(Self {
            reference,
            names,
            csi: matches!(index_type_for(&header), bam::index::Type::Csi(_)),
            config: *config,
            summary: AlignmentPrepSummary {
                method: "native_pair_hmm_v1",
                config: Some(*config),
                ..Default::default()
            },
        })
    }

    pub fn annotate(&mut self, record: &mut Record) -> Result<()> {
        let summary = &mut self.summary;
        let config = &self.config;
        let before = [
            valid_tag(record, b"lb"),
            valid_tag(record, b"ai"),
            valid_tag(record, b"ad"),
        ];
        if !record.is_unmapped() && record.tid() >= 0 {
            let id = &self.names[record.tid() as usize];
            let outcome = alignment_quality::annotate_record(
                record,
                &self.reference[id],
                config.redo,
                config.include_lb,
                config.max_event,
            )?;
            summary.unsupported_events += outcome.unsupported_events;
            summary.skipped_missing_base_qualities +=
                u64::from(outcome.skipped_missing_base_qualities);
            summary.skipped_unresolved_alignments +=
                u64::from(outcome.skipped_unresolved_alignment);
        }
        let after = [
            valid_tag(record, b"lb"),
            valid_tag(record, b"ai"),
            valid_tag(record, b"ad"),
        ];
        summary.lb_added += u64::from(after[0] && (!before[0] || config.redo));
        summary.ai_added += u64::from(after[1] && (!before[1] || config.redo));
        summary.ad_added += u64::from(after[2] && (!before[2] || config.redo));
        if alignment_quality::longest_event(record) > config.max_event {
            summary.unsupported_indel_records += 1;
        }
        summary.records_written += 1;
        Ok(())
    }

    /// An annotator for another thread, with an empty summary.
    pub fn fork(&self) -> Annotator<'a> {
        Annotator {
            reference: self.reference,
            names: self.names.clone(),
            csi: self.csi,
            config: self.config,
            summary: AlignmentPrepSummary {
                method: self.summary.method,
                config: self.summary.config,
                ..Default::default()
            },
        }
    }

    /// Add the counts of a forked annotator to this one.
    pub fn absorb(&mut self, other: Annotator<'_>) {
        let (a, b) = (&mut self.summary, other.summary);
        a.records_written += b.records_written;
        a.lb_added += b.lb_added;
        a.ai_added += b.ai_added;
        a.ad_added += b.ad_added;
        a.unsupported_indel_records += b.unsupported_indel_records;
        a.unsupported_events += b.unsupported_events;
        a.skipped_missing_base_qualities += b.skipped_missing_base_qualities;
        a.skipped_unresolved_alignments += b.skipped_unresolved_alignments;
    }

    /// The summary, with the output BAM and its index recorded.
    pub fn finish(mut self, output_path: &Path) -> AlignmentPrepSummary {
        let extension = if self.csi { ".csi" } else { ".bai" };
        self.summary.output_bam = output_path.to_path_buf();
        self.summary.output_index = PathBuf::from(format!("{}{extension}", output_path.display()));
        self.summary
    }
}

/// Index type for an output BAM with this header: CSI when a contig is too
/// long for BAI.
pub fn index_type_for(header: &bam::HeaderView) -> bam::index::Type {
    if (0..header.target_count()).any(|tid| header.target_len(tid).unwrap_or(0) >= 1 << 29) {
        bam::index::Type::Csi(14)
    } else {
        bam::index::Type::Bai
    }
}

/// Add native lb/ai/ad tags to an indexed, coordinate-sorted BAM and create a
/// new index. Existing valid tags are preserved unless `redo` is requested.
/// The reference FASTA need not have a .fai index.
pub fn annotate_bam(
    reference_path: &Path,
    bam_path: &Path,
    output_path: &Path,
    config: &AlignmentPrepConfig,
) -> Result<AlignmentPrepSummary> {
    annotate_bam_with(
        reference_path,
        bam_path,
        output_path,
        config,
        &BamIo::default(),
    )
}

/// [`annotate_bam`] with BGZF threads and optional fast compression.
pub fn annotate_bam_with(
    reference_path: &Path,
    bam_path: &Path,
    output_path: &Path,
    config: &AlignmentPrepConfig,
    io: &BamIo,
) -> Result<AlignmentPrepSummary> {
    if bam_path == output_path {
        bail!("input and output BAM paths must differ");
    }
    let (_, reference) = read_fasta(reference_path)?;
    let indexed = bam::IndexedReader::from_path(bam_path)
        .context("alignment annotation requires an indexed BAM")?;
    let header = indexed.header().to_owned();
    let header_text = String::from_utf8_lossy(header.as_bytes());
    if !header_text
        .lines()
        .any(|line| line.starts_with("@HD") && line.split('\t').any(|item| item == "SO:coordinate"))
    {
        bail!("alignment annotation requires @HD SO:coordinate");
    }
    let mut annotator = Annotator::new(&reference, header.clone(), config)?;
    let mut out_header = bam::Header::from_template(&header);
    out_header.push_comment(HEADER_COMMENT);
    let mut writer = io.writer(output_path, &out_header)?;
    let mut reader = io.reader(bam_path)?;
    let template = &annotator;
    let parts = bam_io::rewrite(
        &mut reader,
        &mut writer,
        io.threads,
        || Ok(template.fork()),
        |worker, record| worker.annotate(record),
        |worker| worker,
    )?;
    drop(writer);
    for part in parts {
        annotator.absorb(part);
    }
    io.index(output_path, index_type_for(&header))?;
    Ok(annotator.finish(output_path))
}
