//! Checks made before any work, so the usual mistakes are reported in plain words rather than as
//! the failure of whatever step happened to touch the input first.

use crate::config::{OutputFormat, ReadKind};
use anyhow::{bail, Result};
use rust_htslib::bam::{self, Read};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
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
    // htslib opens a CRAM without its reference and reads no records, so the call is empty.
    if std::fs::File::open(bam_path)
        .and_then(|mut f| {
            let mut magic = [0u8; 4];
            std::io::Read::read_exact(&mut f, &mut magic).map(|()| magic)
        })
        .is_ok_and(|magic| &magic == b"CRAM")
    {
        bail!(
            "{0} is a CRAM, not a BAM; convert it first with `samtools view -b -T ref.fa -o out.bam {0}`, then `samtools index`",
            bam_path.display()
        );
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
            "{name} would be written as {written}, which its extension does not suggest; use .vcf, .vcf.gz, .vcf.bgz or .bcf, or set --output-format to match"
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

    #[test]
    fn unnamed_noisy_long_reads_take_nanopore_settings() {
        let detection = |platform, reads, indel_noise| ReadDetection {
            reads,
            platform,
            evidence: String::new(),
            indels_per_kb: 0.0,
            median_aligned_length: 0,
            sampled_reads: 0,
            provenance: provenance(&[], &[], &BTreeSet::new()),
            qualities: BaseQualities::Informative,
            chemistry: Chemistry::Unspecified,
            platform_given: false,
            indel_noise,
        };
        let censor = |d: ReadDetection| d.tuning().snv_dispersion_censor_multiplier;
        assert_eq!(censor(detection(Platform::Unknown, ReadKind::Long, true)), 8.0);
        assert_eq!(censor(detection(Platform::Unknown, ReadKind::Long, false)), 2.0);
        assert_eq!(censor(detection(Platform::Nanopore, ReadKind::Long, false)), 8.0);
        assert_eq!(censor(detection(Platform::HiFi, ReadKind::Long, true)), 2.0);
    }

    #[test]
    fn hifi_description_distinguishes_clean_ccs_and_legacy_pacbio() {
        let detection = |indels_per_kb, evidence: &str| ReadDetection {
            reads: ReadKind::Long,
            platform: Platform::HiFi,
            evidence: evidence.to_owned(),
            indels_per_kb,
            median_aligned_length: 15_000,
            sampled_reads: 1_000,
            provenance: provenance(&[], &[], &BTreeSet::new()),
            qualities: BaseQualities::Informative,
            chemistry: Chemistry::Unspecified,
            platform_given: false,
            indel_noise: false,
        };
        let clean = detection(0.3, "read-group PL:PACBIO");
        assert!(!clean.hifi_legacy_indels());
        assert!(clean.describe().contains("PacBio HiFi (long-read models)"));

        let legacy_rate = detection(8.5, "read-group PL:PACBIO");
        assert!(legacy_rate.hifi_legacy_indels());
        assert!(legacy_rate
            .describe()
            .contains("elevated indel rate suggests non-HiFi/legacy CCS or CLR"));

        let legacy_preset = detection(0.8, "minimap2 preset map-pb in the BAM header");
        assert!(legacy_preset.hifi_legacy_indels());
    }

    #[test]
    fn provenance_keeps_full_basecall_models_and_detects_distinct_enzyme_configs() {
        let rg =
            |model: &str| HashMap::from([("DS".to_owned(), format!("basecall_model={model}"))]);
        for model in [
            "dna_r9.4.1_450bps_hac.cfg",
            "dna_r10.4.1_e8.2_400bps_sup@v5.0.0",
        ] {
            let p = provenance(&[rg(model)], &[], &BTreeSet::new());
            let json = serde_json::to_value(&p).unwrap();
            assert_eq!(json["basecall_model"]["value"], model);
            assert_eq!(json["basecall_model"]["source"], "@RG DS");
        }
        let a = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0";
        let b = "dna_r10.4.1_e8.2.1_400bps_sup@v5.0.0";
        let p = provenance(&[rg(a), rg(b)], &[], &BTreeSet::new());
        let json = serde_json::to_value(&p).unwrap();
        assert_eq!(p.model_accuracy.value, "sup");
        assert_eq!(p.model_version.value, "v5.0.0");
        assert_eq!(
            json["basecall_model"]["value"],
            format!("conflicting ({b} vs {a})")
        );
        // A shorthand selects an accuracy tier but does not identify the actual model.
        let p = provenance(&[rg("sup@v5.0.0")], &[], &BTreeSet::new());
        assert_eq!(
            serde_json::to_value(&p).unwrap()["basecall_model"]["value"],
            "unknown"
        );
    }

    #[test]
    fn reconstruct_window_widens_only_to_what_enough_reads_reach() {
        // 12,000 fragments of 1 kb and 600 whole 9 kb amplicons: the 500th longest read spans 9 kb.
        let mut spans = vec![1_000; 12_000];
        spans.extend(vec![9_000; 600]);
        let window = ReconstructWindow { span: 9_000, reads: 12_600, spanning: 500 };
        assert_eq!(widest_spanned(4_000, spans), window);
        // 400 whole amplicons are too few: the median rule stands.
        let mut spans = vec![1_000; 10_000];
        spans.extend(vec![9_000; 400]);
        assert_eq!(widest_spanned(4_000, spans).span, 4_000);
        // A small library takes its longest twentieth.
        assert_eq!(widest_spanned(2_000, vec![9_000; 300]).span, 9_000);
    }
}

/// Primary alignments looked at to tell the kind of reads.
const READ_KIND_SAMPLE: usize = 20_000;

/// Sequencing platform, as given or as told from the BAM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Platform {
    Illumina,
    /// Oxford Nanopore (long reads).
    Nanopore,
    /// PacBio HiFi: long-read models.
    HiFi,
    /// PacBio continuous long reads (CLR) and other PacBio reads with frequent indel errors.
    Clr,
    /// Told only from read length or indel rate, which say short or long but not the platform.
    Unknown,
}

/// Nanopore pore and flow cell chemistry, as given with `--platform ont-r9`/`ont-r10` or read from
/// the header and read names. Other platforms have none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Chemistry {
    /// R9.4.1 and earlier: frequent homopolymer indel errors.
    R9,
    /// R10.4.1 and later.
    R10,
    /// Not given and not in the header or read names.
    Unspecified,
}

impl Chemistry {
    /// From a provenance chemistry value such as `R9.4.1` or `R10.4.1`.
    pub fn from_provenance(value: &str) -> Self {
        let v = value.trim().to_ascii_uppercase();
        if v.starts_with("R10") {
            Self::R10
        } else if v.starts_with("R9") {
            Self::R9
        } else {
            Self::Unspecified
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::R9 => "R9",
            Self::R10 => "R10",
            Self::Unspecified => "unspecified",
        }
    }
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
    /// Chemistry, basecaller and aligner, as far as the header and read names say. Recorded only:
    /// no call depends on it.
    pub provenance: Provenance,
    pub qualities: BaseQualities,
    /// Nanopore chemistry: given (`--platform ont-r9`/`ont-r10`) or read from the provenance.
    pub chemistry: Chemistry,
    /// Whether `--platform` named the platform (otherwise it was told from the BAM).
    pub platform_given: bool,
    /// Whether the indel rate reaches [`LONG_READ_INDELS_PER_BASE`] spread over the reference,
    /// as Nanopore reads do.
    pub indel_noise: bool,
}

/// Whether the base qualities of the sampled reads tell good bases from bad.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum BaseQualities {
    Informative,
    /// Nearly every base carries this one value (public archives often replace Nanopore and SRA
    /// Lite qualities with a constant). `call` rebuilds the qualities from the alignment
    /// (`requal`); `haplotype` and `reconstruct` apply no base-quality threshold, which would keep
    /// or drop every base alike.
    Constant { value: u8 },
    /// Nearly every read has no qualities (`*` in SAM).
    Missing,
}

/// Share of sampled bases one value must reach for the qualities to count as constant or missing.
const UNINFORMATIVE_SHARE: f64 = 0.99;
/// Reads whose qualities are tallied (the start of the read-kind sample).
const QUALITY_SAMPLE: usize = 2_000;

impl BaseQualities {
    fn from_histogram(histogram: &[u64; 256]) -> Self {
        let total: u64 = histogram.iter().sum();
        if total == 0 {
            return Self::Informative;
        }
        let share = |n: u64| n as f64 / total as f64;
        if share(histogram[255]) >= UNINFORMATIVE_SHARE {
            return Self::Missing;
        }
        let (value, &n) = histogram[..255]
            .iter()
            .enumerate()
            .max_by_key(|&(_, &n)| n)
            .expect("255 values");
        if share(n) >= UNINFORMATIVE_SHARE {
            Self::Constant { value: value as u8 }
        } else {
            Self::Informative
        }
    }

    /// The base-quality threshold for commands that use the qualities as they are: none when they
    /// carry no information.
    pub fn effective_min_baseq(self, requested: u8) -> u8 {
        match self {
            Self::Constant { .. } => 0,
            _ => requested,
        }
    }

    /// One report line, or `None` when the qualities are informative.
    pub fn describe(self) -> Option<String> {
        match self {
            Self::Informative => None,
            Self::Constant { value } => Some(format!(
                "base qualities are constant (Q{value} on {:.0}% or more of sampled bases) and carry no information",
                100.0 * UNINFORMATIVE_SHARE
            )),
            Self::Missing => Some("the reads carry no base qualities".to_owned()),
        }
    }
}

impl ReadDetection {
    /// Whether a PacBio detection shows an elevated indel rate or `map-pb` preset pointing to legacy CCS/CLR rather than HiFi.
    pub fn hifi_legacy_indels(&self) -> bool {
        self.platform == Platform::HiFi
            && (self.indels_per_kb >= 5.0 || self.evidence.contains("map-pb"))
    }

    /// The settings for these reads (see [`crate::platform`]).
    pub fn tuning(&self) -> crate::platform::PlatformTuning {
        crate::platform::PlatformTuning::new(self.reads, self.tuning_platform(), self.chemistry)
    }

    /// The platform whose settings apply: long reads that no option or header names take the
    /// Nanopore settings when their indel rate is Nanopore-like, and PacBio reads with a legacy
    /// CCS indel rate take the CLR settings.
    fn tuning_platform(&self) -> Platform {
        if self.platform == Platform::Unknown && self.reads == ReadKind::Long && self.indel_noise {
            Platform::Nanopore
        } else if self.hifi_legacy_indels() {
            Platform::Clr
        } else {
            self.platform
        }
    }

    /// What the run had to guess, for the report and the audit: the platform when only read
    /// length or indel rate told it, and the Nanopore chemistry when neither the options, the
    /// header nor the read names give it. Each says what to pass to settle it.
    pub fn notices(&self) -> Vec<String> {
        let mut out = Vec::new();
        if self.platform == Platform::Unknown {
            let kind = match (self.reads, self.tuning_platform()) {
                (ReadKind::Short, _) => "short",
                (ReadKind::Long, Platform::Nanopore) => "Nanopore-like long reads (Nanopore settings)",
                (ReadKind::Long, _) => "long",
            };
            out.push(format!(
                "the platform is not in the BAM header: the reads were taken to be {kind} from {}; pass --platform (illumina, ont-r9, ont-r10, hifi or clr) to settle it",
                self.evidence
            ));
        } else if self.platform == Platform::Nanopore && self.chemistry == Chemistry::Unspecified {
            out.push(
                "the Nanopore chemistry is not in the header or read names; pass --platform ont-r9 or ont-r10 to record known chemistry (decision thresholds are currently shared)"
                    .to_owned(),
            );
        }
        out
    }

    /// One line for reports: platform, the evidence and the measured indel rate.
    pub fn describe(&self) -> String {
        let what = match (self.platform, self.reads) {
            (Platform::Illumina, _) => "Illumina (short reads)",
            (Platform::Nanopore, _) => "Oxford Nanopore (long reads)",
            (Platform::HiFi, _) if self.hifi_legacy_indels() => {
                "PacBio long reads (long-read models; elevated indel rate suggests non-HiFi/legacy CCS or CLR)"
            }
            (Platform::HiFi, _) => "PacBio HiFi (long-read models)",
            (Platform::Clr, _) => "PacBio CLR (long-read models)",
            (Platform::Unknown, ReadKind::Short) => "short reads (Illumina models)",
            (Platform::Unknown, ReadKind::Long) => "long reads (long-read models)",
        };
        let mut line = format!(
            "{what}, from {}; {:.2} indels per aligned kb outside common indels, median aligned length {} bp ({} reads sampled)",
            self.evidence, self.indels_per_kb, self.median_aligned_length, self.sampled_reads
        );
        if let Some(qualities) = self.qualities.describe() {
            line += "; ";
            line += &qualities;
        }
        line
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
pub fn detect_platform(
    bam_path: &Path,
    forced: Option<Platform>,
    forced_chemistry: Option<Chemistry>,
) -> Result<ReadDetection> {
    let mut reader = bam::Reader::from_path(bam_path)?;
    let header = bam::Header::from_template(reader.header()).to_hashmap();
    let mut paired = false;
    let mut aligned = 0usize;
    let mut spans: Vec<(i32, i64, i64)> = Vec::new();
    let mut alleles: HashMap<(i32, i64, bool, u32), usize> = Default::default();
    let mut name_models: BTreeSet<String> = Default::default();
    let mut quality_histogram = [0u64; 256];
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
        if name_models.len() < MAX_NAME_MODELS {
            name_models.extend(model_in_read_name(record.qname()));
        }
        if spans.len() < QUALITY_SAMPLE {
            for &q in record.qual() {
                quality_histogram[q as usize] += 1;
            }
        }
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
    let mut at_position: HashMap<(i32, i64, bool), usize> = Default::default();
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
    let header_records = |kind: &str| -> Vec<HashMap<String, String>> {
        header
            .get(kind)
            .into_iter()
            .flatten()
            .map(|record| {
                record
                    .iter()
                    .map(|(tag, value)| (tag.clone(), value.clone()))
                    .collect()
            })
            .collect()
    };
    let rg_platforms: BTreeSet<String> = header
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
        Platform::Nanopore | Platform::HiFi | Platform::Clr => ReadKind::Long,
        Platform::Unknown if median_aligned_length > LONG_READ_MIN_MEDIAN || error_rate => {
            ReadKind::Long
        }
        Platform::Unknown => ReadKind::Short,
    };
    let provenance = provenance(&header_records("RG"), &header_records("PG"), &name_models);
    let chemistry = forced_chemistry.unwrap_or_else(|| {
        if platform == Platform::Nanopore {
            Chemistry::from_provenance(&provenance.chemistry.value)
        } else {
            Chemistry::Unspecified
        }
    });
    Ok(ReadDetection {
        reads,
        platform,
        evidence,
        indels_per_kb: rate_per_kb,
        median_aligned_length,
        sampled_reads: spans.len(),
        provenance,
        qualities: BaseQualities::from_histogram(&quality_histogram),
        chemistry,
        platform_given: forced.is_some(),
        indel_noise: error_rate,
    })
}

/// One provenance field: what the evidence says and where it came from.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Attribute {
    /// The value, `unknown`, or `conflicting (A vs B)` when the sources disagree.
    pub value: String,
    pub source: String,
}

/// Chemistry and software behind the reads, from `@RG` (`PM`, `DS`), `@PG` and read names. It is
/// reported and written to the audit, and changes no call.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Provenance {
    /// Pore and flow cell chemistry, such as `R9.4.1` or `R10.4.1`.
    pub chemistry: Attribute,
    /// Translocation speed of the pore kit (`260 bps`, `400 bps`), from the model name.
    pub pore_speed: Attribute,
    /// Basecaller and version (`dorado 0.7.2`).
    pub basecaller: Attribute,
    /// Full basecalling model identifier when stated, retaining enzyme/configuration details.
    /// Accuracy-only selectors such as `sup` do not identify a model.
    pub basecall_model: Attribute,
    /// Model accuracy tier: `fast`, `hac` or `sup`.
    pub model_accuracy: Attribute,
    /// Basecalling model version (`v4.3.0`).
    pub model_version: Attribute,
    /// Aligner, version and preset (`minimap2 2.31-r1302 map-ont`).
    pub aligner: Attribute,
}

impl Provenance {
    /// Report lines: each field with its source in brackets, `unknown` or `conflicting (A vs B)`.
    pub fn describe_lines(&self) -> Vec<String> {
        let field = |name: &str, a: &Attribute| {
            if a.value == UNKNOWN {
                format!("{name} unknown")
            } else {
                format!("{name} {} [{}]", a.value, a.source)
            }
        };
        vec![
            [
                field("chemistry", &self.chemistry),
                field("pore speed", &self.pore_speed),
                field("basecaller", &self.basecaller),
            ]
            .join("; "),
            field("basecall model", &self.basecall_model),
            [
                field("model accuracy", &self.model_accuracy),
                field("model version", &self.model_version),
                field("aligner", &self.aligner),
            ]
            .join("; "),
        ]
    }
}

const UNKNOWN: &str = "unknown";
/// Distinct basecall-model strings kept from read names.
const MAX_NAME_MODELS: usize = 16;

/// Values with the sources that gave them: one value as it is, none as `unknown`, several as
/// `conflicting (A vs B)`.
fn resolve(found: Vec<(String, String)>) -> Attribute {
    let mut by_value: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for (value, source) in found {
        by_value.entry(value).or_default().insert(source);
    }
    let join = |sources: &BTreeSet<String>| sources.iter().cloned().collect::<Vec<_>>().join(", ");
    match by_value.len() {
        0 => Attribute {
            value: UNKNOWN.to_owned(),
            source: "not in the header or read names".to_owned(),
        },
        1 => {
            let (value, sources) = by_value.into_iter().next().expect("one value");
            Attribute {
                value,
                source: join(&sources),
            }
        }
        _ => Attribute {
            value: format!(
                "conflicting ({})",
                by_value.keys().cloned().collect::<Vec<_>>().join(" vs ")
            ),
            source: by_value
                .iter()
                .map(|(value, sources)| format!("{value}: {}", join(sources)))
                .collect::<Vec<_>>()
                .join("; "),
        },
    }
}

/// What a basecalling model name says: `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, a guppy config
/// `dna_r9.4.1_450bps_hac.cfg`, or a dorado shorthand `sup@v4.3.0` or `hac,5mCG`.
#[derive(Default, Debug, PartialEq, Eq)]
struct ModelParts {
    name: Option<String>,
    chemistry: Option<String>,
    speed: Option<String>,
    accuracy: Option<&'static str>,
    version: Option<String>,
}

fn parse_model(text: &str) -> ModelParts {
    let first = text.split(',').next().unwrap_or("");
    let file = first.rsplit('/').next().unwrap_or("");
    let (name, version) = match file.split_once('@') {
        Some((name, rest)) => (name, rest.split('_').next()),
        None => (file, None),
    };
    let numeric = |t: &str| {
        t.starts_with(|c: char| c.is_ascii_digit())
            && t.chars().all(|c| c.is_ascii_digit() || c == '.')
    };
    let mut parts = ModelParts {
        version: version
            .filter(|v| {
                v.strip_prefix('v')
                    .is_some_and(|n| n.starts_with(|c: char| c.is_ascii_digit()))
            })
            .map(str::to_owned),
        ..Default::default()
    };
    for token in name.trim_end_matches(".cfg").split('_') {
        let token = token.to_ascii_lowercase();
        if parts.chemistry.is_none() {
            if let Some(rest) = token.strip_prefix('r').filter(|r| numeric(r)) {
                parts.chemistry = Some(format!("R{rest}"));
            } else if token.strip_prefix("rna").is_some_and(numeric) {
                parts.chemistry = Some(token.to_ascii_uppercase());
            }
        }
        if parts.speed.is_none() {
            if let Some(n) = token.strip_suffix("bps").filter(|n| numeric(n)) {
                parts.speed = Some(format!("{n} bps"));
            }
        }
        if parts.accuracy.is_none() {
            parts.accuracy = ["fast", "hac", "sup"].into_iter().find(|a| *a == token);
        }
    }
    if parts.chemistry.is_some() && parts.speed.is_some() && parts.accuracy.is_some() {
        parts.name = Some(file.to_owned());
    }
    parts
}

/// A model name in a command-line word: a name with a `bps` speed, or exactly `fast`, `hac` or
/// `sup`, with an optional `@version` and `,modification` list.
fn model_in_word(word: &str) -> Option<ModelParts> {
    let word = if word.starts_with('-') {
        word.split_once('=')?.1
    } else {
        word
    };
    let parts = parse_model(word);
    let bare = word
        .split([',', '@'])
        .next()
        .is_some_and(|w| ["fast", "hac", "sup"].contains(&w));
    (parts.speed.is_some() || bare).then_some(parts)
}

/// The model named in a read name such as `...basecall_model_version_id=dna_r10.4.1_e8.2_400bps_sup@v4.2.0`.
fn model_in_read_name(name: &[u8]) -> Option<String> {
    if !name.contains(&b'=') {
        return None;
    }
    let name = String::from_utf8_lossy(name);
    ["basecall_model_version_id=", "model_version_id="]
        .into_iter()
        .find_map(|key| {
            let value = &name[name.find(key)? + key.len()..];
            let end = value
                .find(|c: char| c.is_whitespace() || matches!(c, '|' | ';'))
                .unwrap_or(value.len());
            (end > 0).then(|| value[..end].to_owned())
        })
}

/// The basecaller a program line names, in the form it is reported.
fn basecaller_name(program: &HashMap<String, String>) -> Option<&'static str> {
    const BASECALLERS: [(&str, &str); 5] = [
        ("dorado", "dorado"),
        ("guppy", "guppy"),
        ("minknow", "MinKNOW"),
        ("bonito", "bonito"),
        ("buttery", "buttery-eel"),
    ];
    BASECALLERS.into_iter().find_map(|(key, name)| {
        ["PN", "ID"]
            .iter()
            .any(|tag| {
                program
                    .get(*tag)
                    .is_some_and(|v| v.to_ascii_lowercase().contains(key))
            })
            .then_some(name)
    })
}

/// The preset a minimap2-style command line names (`-x`, `-ax`, `--preset`).
fn aligner_preset(command: &str) -> Option<&str> {
    let words: Vec<&str> = command.split_whitespace().collect();
    words.iter().enumerate().find_map(|(i, w)| match *w {
        "-x" | "-ax" | "--preset" => words.get(i + 1).copied(),
        _ => w
            .strip_prefix("--preset=")
            .or_else(|| w.strip_prefix("-ax"))
            .or_else(|| w.strip_prefix("-x")),
    })
}

/// Chemistry, basecaller and aligner from the `@RG` and `@PG` header records and from basecall
/// models found in read names. Each field is `unknown` without evidence and `conflicting (A vs B)`
/// when sources differ.
fn provenance(
    read_groups: &[HashMap<String, String>],
    programs: &[HashMap<String, String>],
    read_name_models: &BTreeSet<String>,
) -> Provenance {
    const ALIGNERS: [&str; 10] = [
        "minimap2",
        "winnowmap",
        "pbmm2",
        "ngmlr",
        "lra",
        "graphmap2",
        "bwa-mem2",
        "bwa",
        "bowtie2",
        "strobealign",
    ];
    let mut chemistry = Vec::new();
    let mut speed = Vec::new();
    let mut accuracy = Vec::new();
    let mut version = Vec::new();
    let mut basecaller = Vec::new();
    let mut model_name = Vec::new();
    let mut aligner = Vec::new();
    let mut add_model = |parts: ModelParts, source: String| {
        for (list, value) in [
            (&mut model_name, parts.name),
            (&mut chemistry, parts.chemistry),
            (&mut speed, parts.speed),
            (&mut accuracy, parts.accuracy.map(str::to_owned)),
            (&mut version, parts.version),
        ] {
            if let Some(value) = value {
                list.push((value, source.clone()));
            }
        }
    };
    for group in read_groups {
        // `DS:runid=ID basecall_model=NAME` as dorado and guppy write it.
        for word in group
            .get("DS")
            .map_or("", String::as_str)
            .split_whitespace()
        {
            if let Some(model) = word
                .strip_prefix("basecall_model=")
                .or_else(|| word.strip_prefix("basecall_model_version_id="))
                .or_else(|| word.strip_prefix("model_version_id="))
            {
                add_model(parse_model(model), "@RG DS".to_owned());
            }
        }
        if let Some(parts) = group
            .get("PM")
            .and_then(|pm| model_in_word(pm))
            .filter(|p| p.speed.is_some())
        {
            add_model(parts, "@RG PM".to_owned());
        }
    }
    for model in read_name_models {
        add_model(parse_model(model), "read names".to_owned());
    }
    for program in programs {
        let id = program.get("ID").map_or("", String::as_str);
        let name = program.get("PN").map_or(id, String::as_str);
        let command = program.get("CL").map_or("", String::as_str);
        let source = format!("@PG {id}");
        if let Some(caller) = basecaller_name(program) {
            let number = program.get("VN").map(|v| v.split('+').next().unwrap_or(v));
            basecaller.push((
                number.map_or_else(|| caller.to_owned(), |n| format!("{caller} {n}")),
                source.clone(),
            ));
            for parts in command.split_whitespace().filter_map(model_in_word) {
                add_model(parts, format!("{source} CL"));
            }
        }
        let lower = name.to_ascii_lowercase();
        if ALIGNERS.contains(&lower.as_str()) {
            let preset = aligner_preset(command).unwrap_or("(preset not stated)");
            let number = program.get("VN").map_or(String::new(), |v| format!(" {v}"));
            aligner.push((format!("{lower}{number} {preset}"), source));
        }
    }
    Provenance {
        chemistry: resolve(chemistry),
        pore_speed: resolve(speed),
        basecaller: resolve(basecaller),
        basecall_model: resolve(model_name),
        model_accuracy: resolve(accuracy),
        model_version: resolve(version),
        aligner: resolve(aligner),
    }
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
    let mut spans = primary_spans(bam_path, READ_KIND_SAMPLE)?;
    spans.sort_unstable();
    Ok(spans.get(spans.len() / 2).copied().unwrap_or(0))
}

/// Reference spans of the first `limit` primary alignments of `bam_path`.
fn primary_spans(bam_path: &Path, limit: usize) -> Result<Vec<i64>> {
    let mut reader = bam::Reader::from_path(bam_path)?;
    let mut spans: Vec<i64> = Vec::new();
    let mut record = bam::Record::new();
    while spans.len() < limit {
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
    Ok(spans)
}

/// Default `--max-span` for long-read phasing (`4x median aligned read length`, clamped to 2000-5000).
pub fn long_read_window(bam_path: &Path) -> Result<i64> {
    Ok((4 * median_aligned_length(bam_path)?).clamp(2000, 5000))
}

/// Reads that must reach across a long-read `reconstruct` window before it widens past
/// [`long_read_window`]: enough to see a 1% haplotype several times on reads that span it.
const SPANNING_READS: usize = 500;
/// Primary alignments read at most to choose the `reconstruct` window.
const WINDOW_SAMPLE: usize = 2_000_000;

/// The default long-read `reconstruct` window and what set it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReconstructWindow {
    pub span: i64,
    /// Primary alignments read.
    pub reads: usize,
    /// How many of them reach across `span`; 0 when the median rule set it.
    pub spanning: usize,
}

/// Default `--max-span` for long-read `reconstruct`: [`long_read_window`], widened to the length
/// the 500 longest alignments reach (the longest twentieth when there are fewer than 10,000).
/// Amplicons sequenced whole are then phased over their whole length even when most reads are
/// fragments of them, while libraries without such reads keep the median rule.
pub fn reconstruct_window(bam_path: &Path) -> Result<ReconstructWindow> {
    let base = long_read_window(bam_path)?;
    let spans = primary_spans(bam_path, WINDOW_SAMPLE)?;
    Ok(widest_spanned(base, spans))
}

fn widest_spanned(base: i64, mut spans: Vec<i64>) -> ReconstructWindow {
    let reads = spans.len();
    spans.sort_unstable_by(|a, b| b.cmp(a));
    let rank = SPANNING_READS.min((reads / 20).max(1));
    match spans.get(rank - 1) {
        Some(&reach) if reach > base => ReconstructWindow { span: reach, reads, spanning: rank },
        _ => ReconstructWindow { span: base, reads, spanning: 0 },
    }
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
