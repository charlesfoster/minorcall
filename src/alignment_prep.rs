//! Streaming BAM annotation with native base and indel alignment qualities.

use crate::alignment_quality;
use crate::read_fasta;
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
    let mut reader = bam::Reader::from_path(bam_path)
        .with_context(|| format!("opening {} to inspect alignment tags", bam_path.display()))?;
    for record in reader.records() {
        if missing_tags(&record?, include_lb, max_event) {
            return Ok(true);
        }
    }
    Ok(false)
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
    for tid in 0..header.target_count() {
        let id = std::str::from_utf8(header.tid2name(tid))?;
        let Some(seq) = reference.get(id) else {
            bail!("BAM contig {id} absent from FASTA");
        };
        if header.target_len(tid) != Some(seq.len() as u64) {
            bail!("BAM and FASTA lengths differ for {id}");
        }
    }
    let mut out_header = bam::Header::from_template(&header);
    out_header.push_comment(b"minorcall_alignment_quality=native_pair_hmm_v1; lb/ai/ad; LoFreq-inspired independent Rust implementation");
    let mut writer = bam::Writer::from_path(output_path, &out_header, bam::Format::Bam)
        .with_context(|| format!("creating {}", output_path.display()))?;
    let mut reader = bam::Reader::from_path(bam_path)?;
    let mut summary = AlignmentPrepSummary {
        method: "native_pair_hmm_v1",
        config: Some(*config),
        output_bam: output_path.to_path_buf(),
        ..Default::default()
    };
    for record in reader.records() {
        let mut record = record?;
        let before = [
            valid_tag(&record, b"lb"),
            valid_tag(&record, b"ai"),
            valid_tag(&record, b"ad"),
        ];
        if !record.is_unmapped() && record.tid() >= 0 {
            let id = std::str::from_utf8(header.tid2name(record.tid() as u32))?;
            let outcome = alignment_quality::annotate_record(
                &mut record,
                &reference[id],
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
            valid_tag(&record, b"lb"),
            valid_tag(&record, b"ai"),
            valid_tag(&record, b"ad"),
        ];
        summary.lb_added += u64::from(after[0] && (!before[0] || config.redo));
        summary.ai_added += u64::from(after[1] && (!before[1] || config.redo));
        summary.ad_added += u64::from(after[2] && (!before[2] || config.redo));
        if alignment_quality::longest_event(&record) > config.max_event {
            summary.unsupported_indel_records += 1;
        }
        writer.write(&record)?;
        summary.records_written += 1;
    }
    drop(writer);
    let long_contig =
        (0..header.target_count()).any(|tid| header.target_len(tid).unwrap_or(0) >= 1 << 29);
    let index_type = if long_contig {
        bam::index::Type::Csi(14)
    } else {
        bam::index::Type::Bai
    };
    bam::index::build(output_path, None, index_type, 1).context("indexing annotated BAM")?;
    summary.output_index = PathBuf::from(format!(
        "{}{}",
        output_path.display(),
        if long_contig { ".csi" } else { ".bai" }
    ));
    Ok(summary)
}
