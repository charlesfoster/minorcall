//! Input preparation: temporary working files and the automatic BI/BD and ai/ad passes.

use crate::bam_io::{self, BamIo};
use crate::config::{CallerConfig, Progress, ProgressEvent, Stage};
use crate::reference::Reference;
use crate::summary::CallSummary;
use crate::{alignment_prep, calibration};
use anyhow::{bail, Context, Result};
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{self, Read};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub(crate) struct TemporaryWorkspace(PathBuf);

impl TemporaryWorkspace {
    pub(crate) fn create() -> Result<Self> {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .context("system clock before UNIX epoch")?
            .as_nanos();
        for attempt in 0..100u32 {
            let path = std::env::temp_dir().join(format!(
                "minorcall-work-{}-{now}-{attempt}",
                std::process::id()
            ));
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e).context("creating temporary calibration workspace"),
            }
        }
        bail!("could not allocate a unique temporary workspace");
    }

    pub(crate) fn stage_reference(
        &self,
        order: &[String],
        reference: &Reference,
    ) -> Result<PathBuf> {
        let path = self.0.join("reference.fa");
        let mut fasta = BufWriter::new(File::create(&path)?);
        let mut index = BufWriter::new(File::create(self.0.join("reference.fa.fai"))?);
        let mut offset = 0u64;
        for id in order {
            let seq = &reference[id];
            if seq.is_empty() {
                bail!("zero-length contig {id} cannot be indexed for calibration");
            }
            let header = format!(">{id}\n");
            fasta.write_all(header.as_bytes())?;
            offset += header.len() as u64;
            writeln!(
                index,
                "{id}\t{}\t{offset}\t{}\t{}",
                seq.len(),
                seq.len(),
                seq.len() + 1
            )?;
            fasta.write_all(seq)?;
            fasta.write_all(b"\n")?;
            offset += seq.len() as u64 + 1;
        }
        fasta.flush()?;
        index.flush()?;
        Ok(path)
    }
}

impl Drop for TemporaryWorkspace {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn missing_indel_tags(
    bam_path: &Path,
    min_mapq: u8,
    exclude_duplicates: bool,
    io: &BamIo,
) -> Result<bool> {
    let mut reader = io
        .reader(bam_path)
        .with_context(|| format!("opening {} to inspect BI/BD", bam_path.display()))?;
    for record in reader.records() {
        let record = record?;
        if bam_io::is_unusable(&record, min_mapq, exclude_duplicates) {
            continue;
        }
        for tag in [b"BI", b"BD"] {
            match record.aux(tag) {
                Ok(Aux::String(s))
                    if s.len() == record.seq_len()
                        && s.as_bytes().iter().all(|b| (33..=126).contains(b)) => {}
                Err(rust_htslib::errors::Error::BamAuxTagNotFound) => return Ok(true),
                _ => bail!(
                    "malformed {} indel quality on read {}",
                    String::from_utf8_lossy(tag),
                    String::from_utf8_lossy(record.qname())
                ),
            }
        }
    }
    Ok(false)
}

/// The BAM to call from, and the working copies that must outlive the run.
pub(crate) struct PreparedInputs {
    pub(crate) bam_path: PathBuf,
    _workspace: Option<TemporaryWorkspace>,
}

fn report_stage(progress: Progress, stage: Stage) {
    if let Some(report) = progress {
        report(ProgressEvent::stage(stage));
    }
}

/// Add the BI/BD indel qualities and ai/ad alignment qualities the caller needs
/// when the BAM lacks them, writing working copies to a temporary workspace.
pub(crate) fn prepare_inputs(
    reference_path: &Path,
    bam_path: &Path,
    order: &[String],
    reference: &Reference,
    cfg: &CallerConfig,
    progress: Progress,
    summary: &mut CallSummary,
) -> Result<PreparedInputs> {
    // Whole-file passes decompress on the worker threads; working copies are
    // deleted after the run, so they are written with fast compression.
    let scan_io = BamIo {
        threads: cfg.threads,
        fast_compression: false,
    };
    let temp_io = BamIo {
        threads: cfg.threads,
        fast_compression: true,
    };
    let need_indel_quality = cfg.call_indels
        && (cfg.recalibrate_indelqual
            || missing_indel_tags(bam_path, cfg.min_mapq, cfg.exclude_duplicates, &scan_io)?);
    // BI/BD tags do not affect which alignment tags are missing, so this can be
    // decided on the input even when BI/BD are about to be added.
    let need_alignment_quality = cfg.call_indels
        && alignment_prep::bam_has_missing_tags_with(
            bam_path,
            false,
            cfg.max_aligned_event,
            &scan_io,
        )?;
    let calibration_config = calibration::CalibrationConfig {
        min_mapq: cfg.min_mapq,
        max_depth: cfg.max_depth as u32,
        max_phred: cfg.indel_calibration_max_phred,
        context: true,
        overwrite: cfg.recalibrate_indelqual,
        ..Default::default()
    };
    let prep_config = alignment_prep::AlignmentPrepConfig {
        redo: false,
        include_lb: false,
        max_event: cfg.max_aligned_event,
    };
    if need_indel_quality {
        report_stage(progress, Stage::CalibratingIndelQualities);
        let workspace = TemporaryWorkspace::create()?;
        let staged_reference = workspace.stage_reference(order, reference)?;
        let effective = if need_alignment_quality {
            // One rewriting pass adds BI/BD and the alignment-quality tags,
            // so only a single working BAM is written.
            let aligned_bam = workspace.0.join("aligned.bam");
            let header = bam::Reader::from_path(bam_path)
                .with_context(|| format!("opening {}", bam_path.display()))?
                .header()
                .clone();
            let mut annotator = alignment_prep::Annotator::new(reference, header, &prep_config)?;
            let start_aligning = || report_stage(progress, Stage::AligningReads);
            let mut calibration = calibration::calibrate_bam_with(
                &staged_reference,
                bam_path,
                &aligned_bam,
                &calibration_config,
                &temp_io,
                Some(calibration::FusedPass {
                    on_rewrite: &start_aligning,
                    annotator: &mut annotator,
                }),
            )?;
            calibration.temporary_output_removed = true;
            summary.auto_indel_calibration = Some(calibration);
            let mut preparation = annotator.finish(&aligned_bam);
            preparation.temporary_output_removed = true;
            summary.auto_alignment_preparation = Some(preparation);
            aligned_bam
        } else {
            let calibrated_bam = workspace.0.join("calibrated.bam");
            let mut calibration = calibration::calibrate_bam_with(
                &staged_reference,
                bam_path,
                &calibrated_bam,
                &calibration_config,
                &temp_io,
                None,
            )?;
            calibration.temporary_output_removed = true;
            summary.auto_indel_calibration = Some(calibration);
            calibrated_bam
        };
        Ok(PreparedInputs {
            bam_path: effective,
            _workspace: Some(workspace),
        })
    } else if need_alignment_quality {
        report_stage(progress, Stage::AligningReads);
        let workspace = TemporaryWorkspace::create()?;
        let aligned_bam = workspace.0.join("aligned.bam");
        let mut preparation = alignment_prep::annotate_bam_with(
            reference_path,
            bam_path,
            &aligned_bam,
            &prep_config,
            &temp_io,
        )?;
        preparation.temporary_output_removed = true;
        summary.auto_alignment_preparation = Some(preparation);
        Ok(PreparedInputs {
            bam_path: aligned_bam,
            _workspace: Some(workspace),
        })
    } else {
        Ok(PreparedInputs {
            bam_path: bam_path.to_path_buf(),
            _workspace: None,
        })
    }
}
