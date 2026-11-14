//! Checks made before any work, so the usual mistakes are reported in plain words rather than as
//! the failure of whatever step happened to touch the input first.

use crate::config::OutputFormat;
use anyhow::{bail, Result};
use rust_htslib::bam;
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
        OutputFormat::Vcf => ("plain VCF", !(name.ends_with(".gz") || name.ends_with(".bgz") || name.ends_with(".bcf"))),
        OutputFormat::VcfGz => ("BGZF VCF", !(name.ends_with(".bcf") || name.ends_with(".vcf"))),
        OutputFormat::Bcf => ("BCF", !(name.ends_with(".vcf") || name.ends_with(".gz") || name.ends_with(".bgz"))),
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
