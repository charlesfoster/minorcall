//! Checks made before any work, so the usual mistakes are reported in plain words rather than as
//! the failure of whatever step happened to touch the input first.

use crate::config::{OutputFormat, ReadKind};
use anyhow::{bail, Result};
use rust_htslib::bam::{self, Read};
use std::path::Path;

/// The reference, the BAM and its index, the output directory and the output format.
pub fn check_call_inputs(
    reference: &Path,
    bam_path: &Path,
    output: &Path,
    format: OutputFormat,
) -> Result<()> {
    if !reference.is_file() {
        bail!("reference FASTA not found: {}", reference.display());
    }
    check_bam(bam_path, "BAM")?;
    check_output(output, format)
}

/// A BAM that exists, reads as one and has an index.
pub fn check_bam(bam_path: &Path, what: &str) -> Result<()> {
    if !bam_path.is_file() {
        bail!("{what} not found: {}", bam_path.display());
    }
    if bam::IndexedReader::from_path(bam_path).is_err() {
        if bam::Reader::from_path(bam_path).is_err() {
            bail!(
                "{} could not be read as a BAM (is it a BAM file, and is it complete?)",
                bam_path.display()
            );
        }
        bail!(
            "{0} has no index (.bai or .csi) or is not coordinate-sorted; create one with `samtools sort` and `samtools index {0}`",
            bam_path.display()
        );
    }
    Ok(())
}

/// The output directory exists and the file name agrees with the requested format.
pub fn check_output(output: &Path, format: OutputFormat) -> Result<()> {
    if output == Path::new("-") {
        return Ok(());
    }
    if let Some(dir) = output.parent().filter(|d| !d.as_os_str().is_empty()) {
        if !dir.is_dir() {
            bail!("output directory {} does not exist", dir.display());
        }
    }
    let name = output.to_string_lossy();
    let (written, ok) = match format {
        OutputFormat::Vcf => (
            "plain VCF",
            !(name.ends_with(".gz") || name.ends_with(".bgz") || name.ends_with(".bcf")),
        ),
        OutputFormat::VcfGz => (
            "BGZF VCF",
            !(name.ends_with(".bcf") || name.ends_with(".vcf")),
        ),
        OutputFormat::Bcf => (
            "BCF",
            !(name.ends_with(".vcf") || name.ends_with(".gz") || name.ends_with(".bgz")),
        ),
    };
    if !ok {
        bail!(
            "{name} would be written as {written}, which its extension does not suggest; use .vcf, .vcf.gz or .bcf, or set --output-format to match"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_names_must_agree_with_the_format() {
        let ok = |name: &str, format| check_output(Path::new(name), format).is_ok();
        assert!(ok("-", OutputFormat::Bcf));
        assert!(ok("calls.vcf", OutputFormat::Vcf));
        assert!(ok("calls.vcf.gz", OutputFormat::VcfGz));
        assert!(ok("calls.bcf", OutputFormat::Bcf));
        assert!(!ok("calls.vcf.gz", OutputFormat::Bcf));
        assert!(!ok("calls.gz", OutputFormat::Vcf));
        assert!(!ok("calls.vcf", OutputFormat::VcfGz));
        assert!(!ok("missing_directory/calls.vcf", OutputFormat::Vcf));
    }
}

/// Primary alignments looked at to tell the kind of reads.
const READ_KIND_SAMPLE: usize = 20_000;

/// Long reads when the reads are unpaired and most alignments carry an insertion
/// or deletion. A short accurate read rarely has one (up to four in ten for a
/// strain far from the reference); a nanopore read nearly always does, and that
/// (not its length) is what breaks the short-read alignment-quality model. A
/// short amplicon of the newer, more accurate nanopore chemistry may carry an
/// indel in under half of its reads, so unpaired reads aligned with a nanopore
/// preset of minimap2 (`map-ont`, `lr:hq`, named in the BAM header) are long too.
pub fn detect_read_kind(bam_path: &Path) -> Result<ReadKind> {
    let mut reader = bam::Reader::from_path(bam_path)?;
    let nanopore_preset = aligned_with_nanopore_preset(&bam::Header::from_template(reader.header()));
    let (mut seen, mut with_indel) = (0usize, 0usize);
    let mut record = bam::Record::new();
    while seen < READ_KIND_SAMPLE {
        match reader.read(&mut record) {
            Some(Ok(())) => {}
            Some(Err(e)) => return Err(e.into()),
            None => break,
        }
        if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
            continue;
        }
        if record.is_paired() {
            return Ok(ReadKind::Short);
        }
        seen += 1;
        with_indel += record
            .raw_cigar()
            .iter()
            .any(|op| matches!(op & 0xf, 1 | 2)) as usize;
    }
    Ok(if seen > 0 && (with_indel * 2 > seen || nanopore_preset) {
        ReadKind::Long
    } else {
        ReadKind::Short
    })
}

/// Whether a `@PG` line of the header gives a nanopore preset of minimap2 on its command line.
fn aligned_with_nanopore_preset(header: &bam::Header) -> bool {
    header.to_hashmap().get("PG").is_some_and(|programs| {
        programs.iter().any(|program| {
            program.get("CL").is_some_and(|command| {
                command.contains("map-ont") || command.contains("lr:hq")
            })
        })
    })
}

/// Signs that the reads are amplicons, and of whether their primers were clipped.
#[derive(Clone, Copy, Debug)]
pub struct PrimerSigns {
    /// Share of alignment ends that fall where at least one end in twenty of
    /// their 2 kb window falls: amplicon ends pile up, shotgun ends do not.
    pub piled: f64,
    /// Share of those piled ends that carry a clip of primer length, as short
    /// reads do once their primers have been soft-clipped. Long reads usually
    /// carry a longer clip (adapter and barcode) whether or not the primer is
    /// in it, so for them this says nothing.
    pub clipped: f64,
}

impl PrimerSigns {
    /// Amplicon ends that are not, mostly, clipped by a primer's length: the
    /// primers may still be in the reads.
    pub fn primers_in_reads(&self) -> bool {
        self.piled >= 0.5 && self.clipped < 0.5
    }
}

const SIGN_WINDOW: u64 = 2_000;
const SIGN_WINDOWS: u64 = 4;
const SIGN_CONTIGS: usize = 4;
const SIGN_READS: usize = 3_000;
const SIGN_MIN_READS: usize = 200;
/// Ends within this many bases of each other are the same end.
const SIGN_REACH: usize = 3;
const SIGN_PILE_SHARE: f64 = 0.05;
/// Clip lengths that a clipped primer leaves.
const PRIMER_CLIP: std::ops::RangeInclusive<u32> = 15..=40;

/// Look at alignment ends in a few windows of the longest contigs. `None` when
/// too few reads were seen to say.
pub fn primer_signs(bam_path: &Path) -> Result<Option<PrimerSigns>> {
    let mut reader = bam::IndexedReader::from_path(bam_path)?;
    let mut contigs: Vec<(u32, u64)> = (0..reader.header().target_count())
        .map(|tid| (tid, reader.header().target_len(tid).unwrap_or(0)))
        .collect();
    contigs.sort_by_key(|&(_, len)| std::cmp::Reverse(len));
    contigs.truncate(SIGN_CONTIGS);
    let (mut ends, mut piled, mut clipped) = (0usize, 0usize, 0usize);
    let mut record = bam::Record::new();
    for (tid, len) in contigs {
        let windows = (len / SIGN_WINDOW).clamp(1, SIGN_WINDOWS);
        for w in 0..windows {
            let lo = (len / windows) * w;
            let hi = (lo + SIGN_WINDOW).min(len);
            reader.fetch((tid, lo as i64, hi as i64))?;
            // (position in the window, has a primer-length clip), for left and right ends.
            let mut sides: [Vec<(usize, bool)>; 2] = [Vec::new(), Vec::new()];
            let mut seen = 0;
            while seen < SIGN_READS {
                match reader.read(&mut record) {
                    Some(Ok(())) => {}
                    Some(Err(e)) => return Err(e.into()),
                    None => break,
                }
                if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
                    continue;
                }
                seen += 1;
                let cigar = record.raw_cigar();
                let clip = |op: Option<&u32>| {
                    op.filter(|op| matches!(*op & 0xf, 4 | 5))
                        .is_some_and(|op| PRIMER_CLIP.contains(&(op >> 4)))
                };
                let start = record.pos().max(0) as u64;
                let aligned: u64 = cigar
                    .iter()
                    .filter(|op| matches!(*op & 0xf, 0 | 2 | 3 | 7 | 8))
                    .map(|op| u64::from(op >> 4))
                    .sum();
                let end = start + aligned;
                if (lo..hi).contains(&start) {
                    sides[0].push(((start - lo) as usize, clip(cigar.first())));
                }
                if end > lo && end <= hi {
                    sides[1].push(((end - 1 - lo) as usize, clip(cigar.last())));
                }
            }
            for side in &sides {
                if side.len() < SIGN_MIN_READS {
                    continue;
                }
                let mut at = vec![0usize; (hi - lo) as usize];
                for &(p, _) in side {
                    at[p] += 1;
                }
                let need = SIGN_PILE_SHARE * side.len() as f64;
                for &(p, has_clip) in side {
                    let near: usize = at
                        [p.saturating_sub(SIGN_REACH)..(p + SIGN_REACH + 1).min(at.len())]
                        .iter()
                        .sum();
                    ends += 1;
                    if near as f64 >= need {
                        piled += 1;
                        clipped += has_clip as usize;
                    }
                }
            }
        }
    }
    Ok((ends >= SIGN_MIN_READS).then(|| PrimerSigns {
        piled: piled as f64 / ends as f64,
        clipped: clipped as f64 / piled.max(1) as f64,
    }))
}
