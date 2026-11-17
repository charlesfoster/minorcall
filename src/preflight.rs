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

/// Sequencing platform, as given or as told from the BAM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Platform {
    Illumina,
    Nanopore,
    /// PacBio HiFi: runs the Nanopore models, which were never checked on HiFi data.
    HiFi,
    /// Told only from read length or indel rate, which say short or long but not the platform.
    Unknown,
}

/// What the reads were taken to be, and why.
#[derive(Clone, Debug)]
pub struct ReadDetection {
    pub reads: ReadKind,
    pub platform: Platform,
    /// The rule that decided, in words.
    pub evidence: String,
    /// Insertions and deletions per aligned kb, counting only indel alleles carried by under half
    /// of the sampled reads spanning their position.
    pub indels_per_kb: f64,
    pub median_aligned_length: i64,
    pub sampled_reads: usize,
}

impl ReadDetection {
    /// One line for reports: platform, the evidence and the measured indel rate.
    pub fn describe(&self) -> String {
        let what = match (self.platform, self.reads) {
            (Platform::Illumina, _) => "Illumina (short reads)",
            (Platform::Nanopore, _) => "Oxford Nanopore (long reads)",
            (Platform::HiFi, _) => {
                "PacBio HiFi (long reads, run with the Nanopore models; unvalidated)"
            }
            (Platform::Unknown, ReadKind::Short) => "short reads (Illumina models)",
            (Platform::Unknown, ReadKind::Long) => "long reads (Nanopore models)",
        };
        format!(
            "{what}, from {}; {:.2} indels per aligned kb outside common indels, median aligned length {} bp ({} reads sampled)",
            self.evidence, self.indels_per_kb, self.median_aligned_length, self.sampled_reads
        )
    }
}

/// Tell the kind of reads. The first rule that applies decides: `forced` (`--platform`); paired
/// reads are short; the read-group platform (`PL:ONT`, `PL:PACBIO`, `PL:ILLUMINA`, when every
/// read group that has one agrees); a minimap2 preset on a `@PG` command line (`map-ont`, `lr:hq`
/// for Nanopore, `map-hifi`, `map-pb` for PacBio); a median aligned length over
/// [`LONG_READ_MIN_MEDIAN`] bases is long; else long when the indel rate reaches
/// [`LONG_READ_INDELS_PER_BASE`] and the [`RECURRING_POSITIONS`] most frequent indel positions
/// hold under half of it. Nanopore reads carry 5 to 35 indel errors per aligned kb, short accurate
/// reads 0.1 to 0.3. The rate counts only indel alleles carried by under half of the sampled reads
/// spanning them, so a reference far from the sample, whose fixed indels every read shows, does
/// not raise it. The rate and read length are measured in every case, for the report.
pub fn detect_platform(bam_path: &Path, forced: Option<Platform>) -> Result<ReadDetection> {
    let mut reader = bam::Reader::from_path(bam_path)?;
    let header = bam::Header::from_template(reader.header()).to_hashmap();
    let mut paired = false;
    let mut aligned = 0usize;
    let mut spans: Vec<(i32, i64, i64)> = Vec::new();
    let mut alleles: std::collections::HashMap<(i32, i64, bool, u32), usize> = Default::default();
    let mut record = bam::Record::new();
    while spans.len() < READ_KIND_SAMPLE {
        match reader.read(&mut record) {
            Some(Ok(())) => {}
            Some(Err(e)) => return Err(e.into()),
            None => break,
        }
        if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
            continue;
        }
        paired |= record.is_paired();
        let start = record.pos();
        let mut position = start;
        for op in record.raw_cigar() {
            let length = op >> 4;
            match op & 0xf {
                1 => {
                    *alleles
                        .entry((record.tid(), position, false, length))
                        .or_default() += 1;
                }
                2 => {
                    *alleles
                        .entry((record.tid(), position, true, length))
                        .or_default() += 1;
                    aligned += length as usize;
                    position += i64::from(length);
                }
                0 | 7 | 8 => {
                    aligned += length as usize;
                    position += i64::from(length);
                }
                3 => position += i64::from(length),
                _ => {}
            }
        }
        spans.push((record.tid(), start, position));
    }
    let mut lengths: Vec<i64> = spans.iter().map(|&(_, a, b)| b - a).collect();
    lengths.sort_unstable();
    let median_aligned_length = lengths.get(lengths.len() / 2).copied().unwrap_or(0);
    // Reads spanning a position: those starting at or before it less those ending at or before it.
    let mut starts: Vec<(i32, i64)> = spans.iter().map(|&(t, a, _)| (t, a)).collect();
    let mut ends: Vec<(i32, i64)> = spans.iter().map(|&(t, _, b)| (t, b)).collect();
    starts.sort_unstable();
    ends.sort_unstable();
    let spanning = |tid: i32, p: i64| {
        starts.partition_point(|&x| x <= (tid, p)) - ends.partition_point(|&x| x <= (tid, p))
    };
    let mut at_position: std::collections::HashMap<(i32, i64, bool), usize> = Default::default();
    for (&(tid, p, deletion, _), &n) in &alleles {
        if 2 * n < spanning(tid, p) {
            *at_position.entry((tid, p, deletion)).or_default() += n;
        }
    }
    let errors: usize = at_position.values().sum();
    let rate = errors as f64 / aligned.max(1) as f64;
    // Errors are spread over the reference, real minor indels recur at a few positions.
    let mut counts: Vec<usize> = at_position.into_values().collect();
    counts.sort_unstable_by(|a, b| b.cmp(a));
    let spread = 2 * counts.iter().take(RECURRING_POSITIONS).sum::<usize>() < errors;
    let error_rate = rate >= LONG_READ_INDELS_PER_BASE && spread;
    let rg_platforms: std::collections::BTreeSet<String> = header
        .get("RG")
        .into_iter()
        .flatten()
        .filter_map(|group| group.get("PL"))
        .map(|pl| pl.to_ascii_uppercase())
        .collect();
    let read_group = match rg_platforms.iter().next() {
        Some(pl) if rg_platforms.len() == 1 => match pl.as_str() {
            "ONT" => Some(Platform::Nanopore),
            "PACBIO" => Some(Platform::HiFi),
            "ILLUMINA" => Some(Platform::Illumina),
            _ => None,
        },
        _ => None,
    };
    let preset = header.get("PG").and_then(|programs| {
        programs.iter().find_map(|program| {
            let command = program.get("CL")?;
            [
                ("map-ont", Platform::Nanopore),
                ("lr:hq", Platform::Nanopore),
                ("map-hifi", Platform::HiFi),
                ("map-pb", Platform::HiFi),
            ]
            .into_iter()
            .find(|(name, _)| command.contains(name))
        })
    });
    let rate_per_kb = 1000.0 * rate;
    let (platform, evidence) = if let Some(platform) = forced {
        (platform, "--platform".to_owned())
    } else if paired {
        (Platform::Illumina, "paired reads".to_owned())
    } else if let Some(platform) = read_group {
        let pl = rg_platforms.iter().next().map_or("", String::as_str);
        (platform, format!("read-group PL:{pl}"))
    } else if let Some((name, platform)) = preset {
        (
            platform,
            format!("minimap2 preset {name} in the BAM header"),
        )
    } else if median_aligned_length > LONG_READ_MIN_MEDIAN {
        (
            Platform::Unknown,
            format!("median aligned length over {LONG_READ_MIN_MEDIAN} bp"),
        )
    } else if error_rate {
        (
            Platform::Unknown,
            format!(
                "indel rate at or over {} per kb, spread over the reference",
                1000.0 * LONG_READ_INDELS_PER_BASE
            ),
        )
    } else {
        (
            Platform::Unknown,
            format!(
                "indel rate under {} per kb or at a few positions",
                1000.0 * LONG_READ_INDELS_PER_BASE
            ),
        )
    };
    let reads = match platform {
        Platform::Illumina => ReadKind::Short,
        Platform::Nanopore | Platform::HiFi => ReadKind::Long,
        Platform::Unknown if median_aligned_length > LONG_READ_MIN_MEDIAN || error_rate => {
            ReadKind::Long
        }
        Platform::Unknown => ReadKind::Short,
    };
    Ok(ReadDetection {
        reads,
        platform,
        evidence,
        indels_per_kb: rate_per_kb,
        median_aligned_length,
        sampled_reads: spans.len(),
    })
}

/// Insertions plus deletions per aligned base from which unpaired reads are taken as long reads.
const LONG_READ_INDELS_PER_BASE: f64 = 0.002;
/// Median aligned length above which reads are long reads.
const LONG_READ_MIN_MEDIAN: i64 = 1_000;
/// How many of the most frequent indel positions are counted as recurring real indels: when they
/// hold half of the counted indels, the rate says nothing about the platform.
const RECURRING_POSITIONS: usize = 20;

/// Median reference span of the first primary alignments of `bam_path`.
pub fn median_aligned_length(bam_path: &Path) -> Result<i64> {
    let mut reader = bam::Reader::from_path(bam_path)?;
    let mut spans: Vec<i64> = Vec::new();
    let mut record = bam::Record::new();
    while spans.len() < READ_KIND_SAMPLE {
        match reader.read(&mut record) {
            Some(Ok(())) => {}
            Some(Err(e)) => return Err(e.into()),
            None => break,
        }
        if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
            continue;
        }
        spans.push(
            record
                .raw_cigar()
                .iter()
                .filter(|op| matches!(*op & 0xf, 0 | 2 | 3 | 7 | 8))
                .map(|op| i64::from(op >> 4))
                .sum(),
        );
    }
    spans.sort_unstable();
    Ok(spans.get(spans.len() / 2).copied().unwrap_or(0))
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
