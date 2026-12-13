//! Concordance of technical replicates.
//!
//! The input is two or more VCFs from `minorcall call` on technical replicates
//! of one sample: independent library preparations or sequencing runs of the
//! same extract. An allele is kept when it PASSes in at least `min_replicates`
//! of them.
//!
//! What this removes and what it does not, as measured on CleanPlex amplicon
//! mixtures (docs/validation.md): sporadic amplification errors, which differ
//! between replicates, go from roughly 700 per run to about 25. Systematic
//! errors (stutter at long homopolymers, primer-site artefacts) reproduce in every
//! replicate and are not removed. Allele-fraction agreement between replicates is
//! reported (`REPHET`) but never filtered on: at low template copy number the
//! sampling of templates alone makes true variants disagree more than read
//! sampling predicts, and shared errors agree as well as true variants do.
//!
//! Biological replicates (different hosts, time points or isolates) differ in
//! their true variants, so requiring concordance would delete real differences.
//! This command is for technical replicates only.

use anyhow::{bail, Context, Result};
use rust_htslib::bcf::{header::HeaderRecord, Read};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::stats::fisher_two_sided;
use crate::vcf_io::{self, VcfSink};

/// Header settings that must agree for the replicates to be comparable.
/// Test counts and the filter policy legitimately differ between samples.
const IGNORED_SETTINGS: [&str; 3] = [
    "minorcall_bonferroni_tests",
    "minorcall_indel_bonferroni_tests",
    "minorcall_filter_policy",
];

pub struct ReplicateConfig {
    /// Replicates in which an allele must PASS; `None` means all of them.
    pub min_replicates: Option<usize>,
    /// Replicate names for the sample columns; empty means the file names.
    pub names: Vec<String>,
    /// Also write alleles that PASS somewhere but too rarely, filtered REPLICATE_SUPPORT.
    pub emit_unsupported: bool,
}

#[derive(Clone, Debug)]
struct RepAllele {
    pass: bool,
    filter: String,
    ref_count: u64,
    alt_count: u64,
    depth: u64,
    pcorr: f64,
}

struct RepFile {
    name: String,
    settings: BTreeMap<String, String>,
    contigs: Vec<(String, u64)>,
    filter_policy: String,
    alleles: HashMap<Key, RepAllele>,
}

type Key = (String, i64, String, String);

#[derive(Debug, Default)]
pub struct ReplicateSummary {
    pub names: Vec<String>,
    pub min_replicates: usize,
    /// Alleles passing in each replicate.
    pub pass_per_replicate: Vec<u64>,
    /// Alleles passing in at least one replicate.
    pub union_pass: u64,
    /// Alleles kept (passing in at least `min_replicates`).
    pub kept: u64,
    /// Alleles passing in exactly one replicate.
    pub single_replicate: u64,
    /// Settings whose value differs between the inputs.
    pub setting_differences: Vec<String>,
    /// Inputs written with the default filter, which keep no filtered candidates.
    pub pass_only_inputs: Vec<String>,
    pub records_written: u64,
}

fn sanitize_name(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for c in raw.chars() {
        if c.is_whitespace() || c.is_control() {
            if !out.ends_with('_') {
                out.push('_');
            }
        } else {
            out.push(c);
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "SAMPLE".to_owned()
    } else {
        trimmed.to_owned()
    }
}

fn file_stem(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    for suffix in [".vcf.gz", ".vcf.bgz", ".vcf", ".bcf"] {
        if let Some(stem) = name.strip_suffix(suffix) {
            return stem.to_owned();
        }
    }
    name
}

fn read_file(path: &Path, name: String) -> Result<RepFile> {
    let mut reader = vcf_io::open_reader(path)?;
    let mut settings = BTreeMap::new();
    let mut contigs = Vec::new();
    for record in reader.header().header_records() {
        match record {
            HeaderRecord::Generic { key, value } if key.starts_with("minorcall_") => {
                settings.insert(key, value);
            }
            HeaderRecord::Contig { values, .. } => {
                let id = values.get("ID").cloned().unwrap_or_default();
                let length = values
                    .get("length")
                    .and_then(|v| v.parse().ok())
                    .unwrap_or(0);
                contigs.push((id, length));
            }
            _ => {}
        }
    }
    if !settings.contains_key("minorcall_alpha") {
        bail!(
            "{} does not look like `minorcall call` output (no ##minorcall_alpha header line)",
            path.display()
        );
    }
    let filter_policy = settings
        .get("minorcall_filter_policy")
        .cloned()
        .unwrap_or_default();
    let mut alleles = HashMap::new();
    let mut record = reader.empty_record();
    while let Some(result) = reader.read(&mut record) {
        result.with_context(|| format!("reading {}", path.display()))?;
        let Some(contig) = vcf_io::contig_of(&record)? else {
            continue;
        };
        let pos = record.pos();
        let all: Vec<String> = record
            .alleles()
            .iter()
            .map(|a| String::from_utf8_lossy(a).into_owned())
            .collect();
        if all.len() < 2 {
            continue;
        }
        let tags: Vec<_> = record
            .filters()
            .map(|id| String::from_utf8_lossy(&record.header().id_to_name(id)).into_owned())
            .collect();
        let record_filter = if tags.is_empty() {
            ".".to_owned()
        } else {
            tags.join(";")
        };
        let allele_filters = vcf_io::as_filters(&mut record);
        let ad: Vec<i32> = record
            .format(b"AD")
            .integer()
            .ok()
            .and_then(|b| b.first().map(|s| s.to_vec()))
            .unwrap_or_default();
        let dp: i32 = record
            .format(b"DP")
            .integer()
            .ok()
            .and_then(|b| b.first().and_then(|s| s.first().copied()))
            .unwrap_or(0);
        let pcorr: Vec<f32> = record
            .info(b"PCORR")
            .float()
            .ok()
            .flatten()
            .map(|v| v.to_vec())
            .unwrap_or_default();
        for (i, alt) in all.iter().enumerate().skip(1) {
            let filter = if record_filter != "PASS" {
                record_filter.clone()
            } else if let Some(tags) = &allele_filters {
                tags.get(i - 1).map_or_else(
                    || ".".to_owned(),
                    |tag| String::from_utf8_lossy(tag).replace('&', ";"),
                )
            } else {
                record_filter.clone()
            };
            let (Some(&ref_count), Some(&alt_count)) = (ad.first(), ad.get(i)) else {
                continue;
            };
            alleles.insert(
                (contig.clone(), pos, all[0].clone(), alt.clone()),
                RepAllele {
                    pass: filter == "PASS",
                    filter,
                    ref_count: ref_count.max(0) as u64,
                    alt_count: alt_count.max(0) as u64,
                    depth: dp.max(0) as u64,
                    pcorr: pcorr.get(i - 1).map_or(1.0, |&p| f64::from(p)),
                },
            );
        }
    }
    Ok(RepFile {
        name,
        settings,
        contigs,
        filter_policy,
        alleles,
    })
}

/// Smallest pairwise two-sided Fisher p-value of the allele-fraction difference,
/// times the number of pairs, capped at one. Informational only.
fn heterogeneity(counts: &[(u64, u64)]) -> Option<f64> {
    if counts.len() < 2 {
        return None;
    }
    let mut best = 1.0f64;
    let mut pairs = 0u32;
    for i in 0..counts.len() {
        for j in (i + 1)..counts.len() {
            pairs += 1;
            let (a, b) = (counts[i], counts[j]);
            let p = fisher_two_sided(a.0 as usize, a.1 as usize, b.0 as usize, b.1 as usize);
            best = best.min(p);
        }
    }
    Some((best * f64::from(pairs)).min(1.0))
}

pub fn combine(
    inputs: &[PathBuf],
    output: &Path,
    cfg: &ReplicateConfig,
) -> Result<ReplicateSummary> {
    if inputs.len() < 2 {
        bail!("at least two replicate VCFs are required");
    }
    let canonical: Vec<PathBuf> = inputs
        .iter()
        .map(|p| std::fs::canonicalize(p).unwrap_or_else(|_| p.clone()))
        .collect();
    let distinct: BTreeSet<&PathBuf> = canonical.iter().collect();
    if distinct.len() != inputs.len() {
        bail!("the same file was given more than once; replicates must be separate runs");
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let mut seen_ids = BTreeSet::new();
        for p in inputs {
            let meta = std::fs::metadata(p).with_context(|| format!("opening {}", p.display()))?;
            if !seen_ids.insert((meta.dev(), meta.ino())) {
                bail!("the same file was given more than once; replicates must be separate runs");
            }
        }
    }
    if !cfg.names.is_empty() && cfg.names.len() != inputs.len() {
        bail!(
            "{} names were given for {} input files",
            cfg.names.len(),
            inputs.len()
        );
    }
    let mut names: Vec<String> = if cfg.names.is_empty() {
        let stems: Vec<String> = inputs.iter().map(|p| sanitize_name(&file_stem(p))).collect();
        if stems.iter().collect::<BTreeSet<_>>().len() == stems.len() {
            stems
        } else {
            // Same file name in different folders (one folder per replicate is common):
            // use the fewest trailing path components that tell the files apart.
            let parts: Vec<Vec<String>> = canonical
                .iter()
                .zip(&stems)
                .map(|(p, stem)| {
                    let mut v: Vec<String> = p
                        .parent()
                        .map(|d| {
                            d.components()
                                .map(|c| sanitize_name(&c.as_os_str().to_string_lossy()))
                                .collect()
                        })
                        .unwrap_or_default();
                    v.push(stem.clone());
                    v
                })
                .collect();
            let deepest = parts.iter().map(Vec::len).max().unwrap_or(1);
            (1..=deepest)
                .map(|k| -> Vec<String> {
                    parts
                        .iter()
                        .map(|v| v[v.len().saturating_sub(k)..].join("_"))
                        .collect()
                })
                .find(|c| c.iter().collect::<BTreeSet<_>>().len() == c.len())
                .unwrap_or(stems)
        }
    } else {
        for name in &cfg.names {
            if name.is_empty() || name.chars().any(|c| c.is_whitespace() || c.is_control()) {
                bail!(
                    "replicate sample name {:?} must be non-empty and contain no whitespace or control characters",
                    name
                );
            }
        }
        cfg.names.clone()
    };
    let reserved: BTreeSet<String> = names.iter().cloned().collect();
    let mut seen = BTreeSet::new();
    for (i, name) in names.iter_mut().enumerate() {
        if !seen.insert(name.clone()) {
            let mut suffix = i + 1;
            let unique = loop {
                let candidate = format!("{name}_{suffix}");
                if !reserved.contains(&candidate) && !seen.contains(&candidate) {
                    break candidate;
                }
                suffix += 1;
            };
            *name = unique.clone();
            seen.insert(unique);
        }
    }
    let n = inputs.len();
    let min_replicates = cfg.min_replicates.unwrap_or(n);
    if min_replicates == 0 || min_replicates > n {
        bail!("--min-replicates must be between 1 and the number of replicates ({n})");
    }
    let files: Vec<RepFile> = inputs
        .iter()
        .zip(&names)
        .map(|(p, name)| read_file(p, name.clone()))
        .collect::<Result<_>>()?;
    for f in &files[1..] {
        if f.contigs != files[0].contigs {
            bail!(
                "{} and {} were called on different references (contig names or lengths differ)",
                files[0].name,
                f.name
            );
        }
    }
    let mut summary = ReplicateSummary {
        names: names.clone(),
        min_replicates,
        ..Default::default()
    };
    let mut keys: BTreeSet<&str> = BTreeSet::new();
    for f in &files {
        keys.extend(f.settings.keys().map(String::as_str));
    }
    for key in keys {
        if IGNORED_SETTINGS.contains(&key) {
            continue;
        }
        let values: Vec<Option<&String>> = files.iter().map(|f| f.settings.get(key)).collect();
        if values.iter().any(|v| *v != values[0]) {
            let shown: Vec<String> = files
                .iter()
                .zip(&values)
                .map(|(f, v)| format!("{}={}", f.name, v.map_or("absent", |s| s.as_str())))
                .collect();
            summary
                .setting_differences
                .push(format!("{key}: {}", shown.join(", ")));
        }
    }
    summary.pass_only_inputs = files
        .iter()
        .filter(|f| f.filter_policy == "pass_only")
        .map(|f| f.name.clone())
        .collect();
    summary.pass_per_replicate = files
        .iter()
        .map(|f| f.alleles.values().filter(|a| a.pass).count() as u64)
        .collect();

    // Every allele that PASSes in at least one replicate, in genome order.
    let contig_order: HashMap<&str, usize> = files[0]
        .contigs
        .iter()
        .enumerate()
        .map(|(i, (name, _))| (name.as_str(), i))
        .collect();
    let mut union: BTreeSet<(usize, i64, String, String, String)> = BTreeSet::new();
    for f in &files {
        for (key, allele) in &f.alleles {
            if allele.pass {
                let order = contig_order
                    .get(key.0.as_str())
                    .copied()
                    .unwrap_or(usize::MAX);
                union.insert((order, key.1, key.2.clone(), key.3.clone(), key.0.clone()));
            }
        }
    }
    summary.union_pass = union.len() as u64;

    let max_vcf_int = i64::from(i32::MAX) as u64;
    for (_, pos, reference, alt, contig) in &union {
        let key: Key = (contig.clone(), *pos, reference.clone(), alt.clone());
        let present: Vec<Option<&RepAllele>> = files.iter().map(|f| f.alleles.get(&key)).collect();
        let nrep = present.iter().flatten().filter(|a| a.pass).count();
        let kept = nrep >= min_replicates;
        if !kept && !cfg.emit_unsupported {
            continue;
        }
        let ref_sum = present
            .iter()
            .flatten()
            .try_fold(0u64, |acc, x| acc.checked_add(x.ref_count));
        let alt_sum = present
            .iter()
            .flatten()
            .try_fold(0u64, |acc, x| acc.checked_add(x.alt_count));
        let depth = present
            .iter()
            .flatten()
            .try_fold(0u64, |acc, x| acc.checked_add(x.depth));
        let ok = |v: Option<u64>| v.is_some_and(|x| x <= max_vcf_int);
        if !ok(depth) || !ok(ref_sum) || !ok(alt_sum) {
            bail!(
                "pooled counts at {contig}:{} exceed the VCF/BCF 32-bit signed integer limit ({max_vcf_int})",
                pos + 1
            );
        }
    }

    let mut out = VcfSink::create(output)?;
    write_header(&mut out, &files, &names, min_replicates)?;
    for (_, pos, reference, alt, contig) in &union {
        let key: Key = (contig.clone(), *pos, reference.clone(), alt.clone());
        let present: Vec<Option<&RepAllele>> = files.iter().map(|f| f.alleles.get(&key)).collect();
        let nrep = present.iter().flatten().filter(|a| a.pass).count();
        if nrep == 1 {
            summary.single_replicate += 1;
        }
        let kept = nrep >= min_replicates;
        if kept {
            summary.kept += 1;
        } else if !cfg.emit_unsupported {
            continue;
        }
        let nseen = present.iter().flatten().count();
        let (alt_sum, ref_sum): (u64, u64) = present
            .iter()
            .flatten()
            .fold((0, 0), |(a, r), x| (a + x.alt_count, r + x.ref_count));
        let depth: u64 = present.iter().flatten().map(|x| x.depth).sum();
        let pcorr = present
            .iter()
            .flatten()
            .filter(|a| a.pass)
            .map(|a| a.pcorr)
            .fold(0.0f64, f64::max);
        // Fractions are of the usable depth, as in the caller's AF: molecules with another allele
        // are in DP but in neither AD count.
        let counts: Vec<(u64, u64)> = present
            .iter()
            .flatten()
            .map(|a| (a.depth.saturating_sub(a.alt_count), a.alt_count))
            .collect();
        let het = heterogeneity(&counts).map_or_else(String::new, |p| format!(";REPHET={p:.4e}"));
        let af = if depth > 0 {
            alt_sum as f64 / depth as f64
        } else {
            0.0
        };
        let samples: Vec<String> = present
            .iter()
            .map(|a| match a {
                Some(a) => format!(
                    "{}:{},{}:{:.8}:{}",
                    a.depth,
                    a.ref_count,
                    a.alt_count,
                    if a.depth > 0 {
                        a.alt_count as f64 / a.depth as f64
                    } else {
                        0.0
                    },
                    a.filter
                ),
                None => ".:.:.:.".to_owned(),
            })
            .collect();
        writeln!(
            out,
            "{contig}\t{}\t.\t{reference}\t{alt}\t.\t{}\tNREP={nrep};NSEEN={nseen};DP={depth};AD={ref_sum},{alt_sum};AF={af:.8};PCORR={pcorr:.8e}{het}\tDP:AD:AF:FT\t{}",
            pos + 1,
            if kept { "PASS" } else { "REPLICATE_SUPPORT" },
            samples.join("\t")
        )?;
        summary.records_written += 1;
    }
    out.finish()?;
    Ok(summary)
}

fn write_header(
    out: &mut VcfSink,
    files: &[RepFile],
    names: &[String],
    min_replicates: usize,
) -> Result<()> {
    writeln!(out, "##fileformat=VCFv4.5")?;
    writeln!(
        out,
        "##source=minorcall-{} replicates",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(out, "##minorcall_replicates={}", files.len())?;
    writeln!(out, "##minorcall_min_replicates={min_replicates}")?;
    writeln!(out, "##minorcall_replicate_names={}", names.join(","))?;
    writeln!(out, "##minorcall_replicate_type=technical_assumed")?;
    let first = &files[0];
    for key in [
        "minorcall_alpha",
        "minorcall_min_af",
        "minorcall_min_depth",
        "minorcall_min_alt_count",
    ] {
        if let Some(v) = first.settings.get(key) {
            writeln!(out, "##{key}={v}")?;
        }
    }
    for (id, number, typ, description) in [
        ("NREP", "1", "Integer", "Replicates in which the allele PASSes"),
        ("NSEEN", "1", "Integer", "Replicates with any record for the allele; counts filtered candidates only for inputs made with --keep-filtered"),
        ("DP", "1", "Integer", "Usable molecule depth summed over replicates with a record"),
        ("AD", "R", "Integer", "Reference then alternate molecule depths summed over replicates with a record"),
        ("AF", "A", "Float", "Alternate molecules over the pooled DP of the replicates with a record"),
        ("PCORR", "A", "Float", "Largest Bonferroni-corrected error-test probability among the PASS replicates (the weakest evidence)"),
        ("REPHET", "1", "Float", "Smallest pairwise Fisher p-value of the allele-fraction difference between replicates, times the number of pairs. Informational; not used to filter, because template sampling makes true variants disagree"),
    ] {
        writeln!(out, "##INFO=<ID={id},Number={number},Type={typ},Description=\"{description}\">")?;
    }
    for (id, number, typ, description) in [
        (
            "DP",
            "1",
            "Integer",
            "Usable molecule depth in this replicate",
        ),
        (
            "AD",
            "R",
            "Integer",
            "Reference then alternate molecule depths in this replicate",
        ),
        ("AF", "A", "Float", "Alternate fraction in this replicate"),
        (
            "FT",
            "1",
            "String",
            "Filter of this replicate's call; . means no record",
        ),
    ] {
        writeln!(
            out,
            "##FORMAT=<ID={id},Number={number},Type={typ},Description=\"{description}\">"
        )?;
    }
    writeln!(
        out,
        "##FILTER=<ID=REPLICATE_SUPPORT,Description=\"PASS in fewer replicates than --min-replicates\">"
    )?;
    for (name, length) in &first.contigs {
        writeln!(out, "##contig=<ID={name},length={length}>")?;
    }
    writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
        names.join("\t")
    )?;
    Ok(())
}

/// Plain-text summary for the terminal.
pub fn render_summary(s: &ReplicateSummary, style: &crate::report::Style) -> String {
    let mut out = format!(
        "  Replicates: {} ({}); an allele must PASS in at least {} of them\n",
        s.names.len(),
        s.names.join(", "),
        s.min_replicates
    );
    for (name, n) in s.names.iter().zip(&s.pass_per_replicate) {
        out.push_str(&format!("    {name}: {n} PASS alleles\n"));
    }
    out.push_str(&format!(
        "  Kept {} of {} alleles that PASS in any replicate ({} in one replicate only)\n",
        s.kept, s.union_pass, s.single_replicate
    ));
    if s.min_replicates == s.names.len() && s.names.len() >= 3 {
        out.push_str(&format!(
            "  {} Requiring all {} replicates also drops variants one replicate lost by chance; --min-replicates {} keeps them\n",
            style.info(),
            s.names.len(),
            s.names.len() - 1
        ));
    }
    if !s.pass_only_inputs.is_empty() {
        out.push_str(&format!(
            "  {} {} written without --keep-filtered: NSEEN counts PASS records only\n",
            style.info(),
            s.pass_only_inputs.join(", ")
        ));
    }
    if !s.setting_differences.is_empty() {
        out.push_str(&format!(
            "  {} Calling settings differ between the inputs:\n",
            style.warn()
        ));
        for d in &s.setting_differences {
            out.push_str(&format!("    {d}\n"));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("minorcall_rep_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn write_rep_vcf(path: &Path, sample: &str, dp: u64, r: u64, a: u64) {
        let body = format!(
            "##fileformat=VCFv4.5\n\
             ##minorcall_alpha=0.05\n\
             ##minorcall_min_af=0\n\
             ##minorcall_min_depth=10\n\
             ##minorcall_min_alt_count=2\n\
             ##INFO=<ID=PCORR,Number=A,Type=Float,Description=\"PCORR\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
             ##contig=<ID=ctg,length=100>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
             ctg\t10\t.\tA\tC\t.\tPASS\tPCORR=1e-6\tDP:AD\t{dp}:{r},{a}\n"
        );
        std::fs::write(path, body).unwrap();
    }

    #[test]
    fn hard_link_duplicate_replicate_is_rejected() {
        let dir = temp_dir("hard_link");
        let a = dir.join("rep1.vcf");
        let b = dir.join("rep1_link.vcf");
        let out = dir.join("out.vcf");
        write_rep_vcf(&a, "s1", 100, 90, 10);
        std::fs::hard_link(&a, &b).unwrap();
        let cfg = ReplicateConfig {
            min_replicates: None,
            names: Vec::new(),
            emit_unsupported: false,
        };
        let err = combine(&[a, b], &out, &cfg).unwrap_err();
        assert!(err.to_string().contains("more than once"), "{err}");
        assert!(!out.exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn untested_records_do_not_count_as_passing_replicates() {
        let dir = temp_dir("untested");
        let input = dir.join("rep.vcf");
        write_rep_vcf(&input, "sample", 30, 15, 15);
        let data = std::fs::read_to_string(&input).unwrap();
        for tag in [None, Some("."), Some("PASS")] {
            let data = data.replace("\tPASS\t", "\t.\t").replace(
                "##FORMAT=<ID=DP,", "##INFO=<ID=AS_FILTER,Number=A,Type=String,Description=\"Filter\">\n##FORMAT=<ID=DP,");
            let data = tag.map_or_else(
                || data.clone(),
                |tag| data.replace("\tPCORR=", &format!("\tAS_FILTER={tag};PCORR=")),
            );
            std::fs::write(&input, data).unwrap();
            let parsed = read_file(&input, "sample".into()).unwrap();
            assert_eq!(parsed.alleles.len(), 1);
            assert!(!parsed.alleles.values().next().unwrap().pass);
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn sample_name_dedup_and_whitespace_rejection() {
        let dir = temp_dir("names");
        let v1 = dir.join("r1.vcf");
        let v2 = dir.join("r2.vcf");
        let v3 = dir.join("r3.vcf");
        write_rep_vcf(&v1, "s1", 100, 90, 10);
        write_rep_vcf(&v2, "s2", 100, 90, 10);
        write_rep_vcf(&v3, "s3", 100, 90, 10);

        let out_tab = dir.join("tab.vcf");
        let bad = ReplicateConfig {
            min_replicates: None,
            names: vec!["a\tb".to_owned(), "c".to_owned()],
            emit_unsupported: false,
        };
        assert!(combine(&[v1.clone(), v2.clone()], &out_tab, &bad).is_err());

        let out_dup = dir.join("dup.vcf");
        let dup = ReplicateConfig {
            min_replicates: None,
            names: vec!["a_3".to_owned(), "a".to_owned(), "a".to_owned()],
            emit_unsupported: false,
        };
        let summary = combine(&[v1, v2, v3], &out_dup, &dup).unwrap();
        assert_eq!(summary.names, vec!["a_3", "a", "a_4"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn extreme_pooled_depth_and_ad_reject_cleanly_before_writing() {
        let dir = temp_dir("overflow");
        let v1 = dir.join("r1.vcf");
        let v2 = dir.join("r2.vcf");
        write_rep_vcf(&v1, "s1", 1_500_000_000, 1_499_999_000, 1_000);
        write_rep_vcf(&v2, "s2", 1_500_000_000, 1_499_999_000, 1_000);

        let cfg = ReplicateConfig {
            min_replicates: None,
            names: Vec::new(),
            emit_unsupported: false,
        };
        let out_vcf = dir.join("out.vcf");
        let err_vcf = combine(&[v1.clone(), v2.clone()], &out_vcf, &cfg).unwrap_err();
        assert!(err_vcf.to_string().contains("integer limit"), "{err_vcf}");
        assert!(!out_vcf.exists());

        let out_bcf = dir.join("out.bcf");
        let err_bcf = combine(&[v1.clone(), v2.clone()], &out_bcf, &cfg).unwrap_err();
        assert!(err_bcf.to_string().contains("integer limit"), "{err_bcf}");
        assert!(!out_bcf.exists());

        // AD sum alone exceeding i32::MAX (with DP kept below via distinct alleles in original callers)
        let ad1 = dir.join("ad1.vcf");
        let ad2 = dir.join("ad2.vcf");
        write_rep_vcf(&ad1, "s1", 1_500_000_000, 1_500_000_000, 0);
        write_rep_vcf(&ad2, "s2", 1_500_000_000, 1_500_000_000, 0);
        let out_ad = dir.join("out_ad.vcf");
        assert!(combine(&[ad1, ad2], &out_ad, &cfg).is_err());
        assert!(!out_ad.exists());

        let _ = std::fs::remove_dir_all(&dir);
    }
}
