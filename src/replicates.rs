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
        let record_filter: Vec<String> = record
            .filters()
            .map(|id| String::from_utf8_lossy(&record.header().id_to_name(id)).into_owned())
            .filter(|n| n != "PASS")
            .collect();
        let allele_filters: Option<Vec<String>> =
            record.info(b"AS_FILTER").string().ok().flatten().map(|v| {
                v.iter()
                    .map(|s| String::from_utf8_lossy(s).into_owned())
                    .collect()
            });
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
            let filter = match &allele_filters {
                Some(f) if f.len() == all.len() - 1 => {
                    let one = f[i - 1].replace('&', ";");
                    if one == "PASS" || one == "." {
                        String::new()
                    } else {
                        one
                    }
                }
                _ => record_filter.join(";"),
            };
            let (Some(&ref_count), Some(&alt_count)) = (ad.first(), ad.get(i)) else {
                continue;
            };
            alleles.insert(
                (contig.clone(), pos, all[0].clone(), alt.clone()),
                RepAllele {
                    pass: filter.is_empty(),
                    filter: if filter.is_empty() {
                        "PASS".to_owned()
                    } else {
                        filter
                    },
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
    if !cfg.names.is_empty() && cfg.names.len() != inputs.len() {
        bail!(
            "{} names were given for {} input files",
            cfg.names.len(),
            inputs.len()
        );
    }
    let mut names: Vec<String> = if cfg.names.is_empty() {
        let stems: Vec<String> = inputs.iter().map(|p| file_stem(p)).collect();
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
                                .map(|c| c.as_os_str().to_string_lossy().into_owned())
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
        cfg.names.clone()
    };
    let mut seen = BTreeSet::new();
    for (i, name) in names.iter_mut().enumerate() {
        if !seen.insert(name.clone()) {
            *name = format!("{name}_{}", i + 1);
            seen.insert(name.clone());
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
pub fn render_summary(s: &ReplicateSummary) -> String {
    let mut out = String::new();
    out.push_str(&format!(
        "  Replicates: {} ({}); an allele must PASS in at least {} of them\n",
        s.names.len(),
        s.names.join(", "),
        s.min_replicates
    ));
    for (name, n) in s.names.iter().zip(&s.pass_per_replicate) {
        out.push_str(&format!("    {name}: {n} PASS alleles\n"));
    }
    out.push_str(&format!(
        "  Kept {} of {} alleles that PASS in any replicate ({} in one replicate only)\n",
        s.kept, s.union_pass, s.single_replicate
    ));
    out.push_str(
        "  ! For technical replicates only (same sample, independent preparations or runs).\n",
    );
    out.push_str(
        "    Biological replicates differ in their real variants; concordance would delete them.\n",
    );
    out.push_str(
        "  ! This removes errors that differ between replicates. Systematic errors (homopolymer\n",
    );
    out.push_str("    stutter, primer-site artefacts) reproduce in every replicate and remain.\n");
    if s.min_replicates == s.names.len() && s.names.len() >= 3 {
        out.push_str(&format!(
            "  i Requiring all {} replicates also discards variants lost by chance or dropout in one;\n    --min-replicates {} keeps those.\n",
            s.names.len(),
            s.names.len() - 1
        ));
    }
    if !s.pass_only_inputs.is_empty() {
        out.push_str(&format!(
            "  i {} written without --keep-filtered: filtered candidates are absent, so NSEEN counts PASS records only.\n",
            s.pass_only_inputs.join(", ")
        ));
    }
    if !s.setting_differences.is_empty() {
        out.push_str("  ! Calling settings differ between the inputs, so the replicates are not strictly comparable:\n");
        for d in &s.setting_differences {
            out.push_str(&format!("    {d}\n"));
        }
    }
    out
}
