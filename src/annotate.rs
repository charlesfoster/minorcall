//! Amino-acid consequences of VCF alleles from a GFF3 annotation.
//!
//! Each allele is applied to the coding sequence of every transcript that
//! overlaps it, both versions are translated, and the proteins are compared.
//! Substitutions, in-frame insertions and deletions, frameshifts, stop and
//! start changes all come out of the same comparison, and a CDS made of several
//! segments (including the overlapping segments of a ribosomal frameshift such
//! as SARS-CoV-2 ORF1ab) is handled by building the coding sequence exactly as
//! listed in the GFF.
//!
//! Each allele is annotated on its own against the reference. When another PASS
//! allele changes the same codon the true protein depends on whether the two are
//! on the same molecule; the entry then lists the partners (`shared_codon`) and
//! `minorcall haplotype` shows how they are phased.
//!
//! Accepts NCBI-style GFF3 (CDS with no transcript feature, segments of one CDS
//! sharing an ID) and Ensembl-style GFF3 (CDS segments sharing a Parent
//! transcript). `write_csq_gff` writes a gene/mRNA/CDS GFF that `bcftools csq`
//! accepts, as an independent check.

use crate::bam_io;
use crate::vcf_io;
use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

use crate::vcf_io::VcfSink;
use rust_htslib::{bam, bam::Read};

fn genetic_code(table: u8) -> Option<&'static [u8; 64]> {
    // Codon index is base1 * 16 + base2 * 4 + base3 with T=0, C=1, A=2, G=3 (NCBI tables).
    Some(match table {
        1 | 11 => b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        2 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        3 => b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        4 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        5 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        6 => b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        9 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        10 => b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        12 => b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        13 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        14 => b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        15 => b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        16 => b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        21 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        22 => b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        23 => b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        24 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        25 => b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        26 => b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        33 => b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        _ => return None,
    })
}

fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

/// NCBI initiation codons (the Starts row, as distinct from the internal amino acid).
fn is_start(codon: &[u8], table: u8) -> bool {
    match codon {
        b"ATG" => true,
        b"TTG" => matches!(table, 1 | 4 | 5 | 11 | 13 | 24 | 25 | 33),
        b"CTG" => matches!(table, 1 | 4 | 11 | 12 | 24 | 26 | 33),
        b"GTG" => matches!(table, 2 | 3 | 4 | 5 | 9 | 11 | 13 | 21 | 23 | 24 | 25 | 33),
        b"ATA" => matches!(table, 2 | 3 | 4 | 5 | 11 | 13),
        b"ATC" => matches!(table, 2 | 4 | 5 | 11),
        b"ATT" => matches!(table, 2 | 4 | 5 | 11 | 23),
        b"TTA" => table == 4,
        _ => false,
    }
}

fn translate_codon(codon: &[u8], table: u8, at_start: bool) -> u8 {
    if at_start && is_start(codon, table) {
        return b'M';
    }
    match (
        base_index(codon[0]),
        base_index(codon[1]),
        base_index(codon[2]),
    ) {
        (Some(a), Some(b), Some(c)) => {
            genetic_code(table).expect("validated transl_table")[a * 16 + b * 4 + c]
        }
        _ => b'X',
    }
}

fn translate(cds: &[u8], phase: usize, table: u8, complete_start: bool) -> Vec<u8> {
    cds.get(phase..)
        .unwrap_or_default()
        .chunks_exact(3)
        .enumerate()
        .map(|(i, codon)| translate_codon(codon, table, i == 0 && complete_start))
        .collect()
}

#[derive(Debug, Clone)]
struct Peptide {
    name: String,
    /// Zero-based amino-acid range [start, end) in the protein.
    start: usize,
    end: usize,
}

#[derive(Debug, Clone)]
struct Transcript {
    contig: String,
    gene: String,
    protein: String,
    strand: u8,
    /// Genomic [start, end) segments in transcription order.
    segments: Vec<(i64, i64)>,
    phase: usize,
    transl_table: u8,
    complete_start: bool,
    cds: Vec<u8>,
    protein_seq: Vec<u8>,
    peptides: Vec<Peptide>,
}

impl Transcript {
    /// Coding-sequence index (or indices, where segments overlap) of a genomic base.
    fn indices(&self, pos0: i64) -> Vec<usize> {
        let mut offset = 0usize;
        let mut found = Vec::new();
        for &(s, e) in &self.segments {
            if s <= pos0 && pos0 < e {
                found.push(
                    offset
                        + if self.strand == b'-' {
                            (e - 1 - pos0) as usize
                        } else {
                            (pos0 - s) as usize
                        },
                );
            }
            offset += (e - s) as usize;
        }
        found
    }
}

fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

fn decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            if let (Some(hi), Some(lo)) = (hex_val(b[i + 1]), hex_val(b[i + 2])) {
                out.push((hi << 4) | lo);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

struct Feature {
    contig: String,
    kind: String,
    start: i64,
    end: i64,
    strand: u8,
    phase: Option<usize>,
    attrs: HashMap<String, String>,
    parents: Vec<String>,
}

fn parse_gff(path: &Path) -> Result<Vec<Feature>> {
    let file = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut features = Vec::new();
    for (n, line) in BufReader::new(file).lines().enumerate() {
        let line = line?;
        if line.starts_with('#') {
            if line.starts_with("##FASTA") {
                break;
            }
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            bail!(
                "{}:{}: GFF3 line has fewer than 9 columns",
                path.display(),
                n + 1
            );
        }
        let (Ok(start), Ok(end)) = (f[3].parse::<i64>(), f[4].parse::<i64>()) else {
            bail!("{}:{}: bad GFF3 coordinates", path.display(), n + 1);
        };
        if start < 1 || end < start {
            bail!(
                "{}:{}: invalid GFF3 interval {start}..{end}",
                path.display(),
                n + 1
            );
        }
        let mut attrs = HashMap::new();
        let mut parents = Vec::new();
        for kv in f[8].split(';') {
            if let Some((k, v)) = kv.split_once('=') {
                if k.trim() == "Parent" {
                    parents = v
                        .split(',')
                        .map(str::trim)
                        .filter(|id| !id.is_empty())
                        .map(decode)
                        .collect();
                } else {
                    attrs.insert(k.trim().to_owned(), decode(v.trim()));
                }
            }
        }
        let phase = match f[7] {
            "." => None,
            "0" => Some(0),
            "1" => Some(1),
            "2" => Some(2),
            other => bail!(
                "{}:{}: invalid GFF3 phase '{other}' (expected '.', '0', '1', or '2')",
                path.display(),
                n + 1
            ),
        };
        features.push(Feature {
            contig: f[0].to_owned(),
            kind: f[2].to_owned(),
            start,
            end,
            strand: f[6].bytes().next().unwrap_or(b'.'),
            phase,
            attrs,
            parents,
        });
    }
    Ok(features)
}

fn is_peptide(kind: &str) -> bool {
    matches!(
        kind,
        "mature_protein_region_of_CDS"
            | "mature_protein_region"
            | "mat_peptide"
            | "mature_peptide"
            | "peptide"
    )
}

/// Names go into a VCF INFO value, which cannot hold commas, semicolons, `=`, `|` or whitespace.
fn clean(s: &str) -> String {
    let c: String = s
        .chars()
        .map(|ch| {
            if ch == ',' || ch == ';' || ch == '=' || ch == '|' || ch.is_whitespace() {
                '_'
            } else {
                ch
            }
        })
        .collect();
    let c = c.trim_matches('_').to_owned();
    if c.is_empty() {
        ".".to_owned()
    } else {
        c
    }
}

fn peptide_label(f: &Feature) -> String {
    if let Some(note) = f.attrs.get("Note") {
        let first = note
            .split(|c: char| c == ';' || c.is_whitespace())
            .next()
            .unwrap_or("");
        if first.to_ascii_lowercase().starts_with("nsp") && first.len() > 3 {
            return clean(first);
        }
    }
    for key in ["product", "Name", "ID"] {
        if let Some(v) = f.attrs.get(key) {
            return clean(v);
        }
    }
    "peptide".to_owned()
}

fn load_transcripts(
    gff: &Path,
    reference: &HashMap<String, Vec<u8>>,
    warnings: &mut Vec<String>,
) -> Result<Vec<Transcript>> {
    let features = parse_gff(gff)?;
    let mut gene_names: HashMap<String, String> = HashMap::new();
    let mut gene_features: HashMap<&str, &Feature> = HashMap::new();
    for f in &features {
        if f.kind == "gene" {
            if let Some(id) = f.attrs.get("ID") {
                gene_features.insert(id.as_str(), f);
                let name = f.attrs.get("Name").or_else(|| f.attrs.get("gene")).cloned();
                if let Some(name) = name {
                    gene_names.insert(id.clone(), name);
                }
            }
        }
    }
    // The segments of one protein are joined by their Parent when that is a
    // transcript feature (mRNA, transcript: Ensembl, bcftools csq), otherwise by a
    // shared ID (NCBI: Parent is the gene, segments repeat the CDS ID). Comma-separated
    // Parent values map a shared CDS to each listed parent transcript individually.
    let mut transcript_features: HashMap<&str, &Feature> = HashMap::new();
    for f in &features {
        if matches!(
            f.kind.as_str(),
            "mRNA" | "transcript" | "ncRNA" | "lnc_RNA" | "rRNA" | "tRNA"
        ) {
            if let Some(id) = f.attrs.get("ID") {
                transcript_features.insert(id.as_str(), f);
            }
        }
    }
    let cds_keys = |f: &Feature| -> Vec<String> {
        let parents = &f.parents;
        if !parents.is_empty()
            && (parents.len() > 1
                || parents
                    .iter()
                    .any(|p| transcript_features.contains_key(p.as_str())))
        {
            return parents.clone();
        }
        if let Some(id) = f.attrs.get("ID") {
            return vec![id.clone()];
        }
        if !parents.is_empty() {
            return parents.clone();
        }
        vec![format!("cds_{}_{}", f.contig, f.start)]
    };
    let mut groups: BTreeMap<(String, String), Vec<&Feature>> = BTreeMap::new();
    for f in features.iter().filter(|f| f.kind == "CDS") {
        for key in cds_keys(f) {
            groups.entry((f.contig.clone(), key)).or_default().push(f);
        }
    }
    let mut transcripts = Vec::new();
    for ((contig, key), mut segs) in groups {
        let Some(seq) = reference.get(&contig) else {
            warnings.push(format!(
                "GFF contig {contig} is absent from the reference; its CDS were skipped"
            ));
            continue;
        };
        let strand = segs[0].strand;
        if strand != b'+' && strand != b'-' {
            continue;
        }
        segs.sort_by_key(|f| (f.start, f.end));
        if strand == b'-' {
            segs.reverse();
        }
        let phase = segs[0].phase.unwrap_or(0);
        let mut segments = Vec::new();
        let mut cds = Vec::new();
        for f in &segs {
            let (s, e) = (f.start - 1, f.end);
            if s < 0 || e as usize > seq.len() || s >= e {
                warnings.push(format!(
                    "CDS {key} has coordinates outside {contig}; skipped"
                ));
                segments.clear();
                break;
            }
            let part = seq[s as usize..e as usize].to_ascii_uppercase();
            if strand == b'-' {
                cds.extend(revcomp(&part));
            } else {
                cds.extend(part);
            }
            segments.push((s, e));
        }
        if segments.is_empty() {
            continue;
        }
        let first = segs[0];
        let tx = transcript_features.get(key.as_str()).copied();
        let parent_gene_lookup = |f: &Feature| f.parents.iter().find_map(|id| gene_names.get(id));
        let parent_gene = tx
            .and_then(|tf| tf.attrs.get("gene").or_else(|| parent_gene_lookup(tf)))
            .or_else(|| {
                segs.iter()
                    .filter(|s| s.parents.len() <= 1)
                    .find_map(|s| parent_gene_lookup(s))
            })
            .or_else(|| parent_gene_lookup(first));
        let own_attr = |attr: &str| {
            segs.iter()
                .filter(|s| s.parents.len() <= 1)
                .find_map(|s| s.attrs.get(attr))
                .or_else(|| segs.iter().find_map(|s| s.attrs.get(attr)))
        };
        let gene = own_attr("gene")
            .or(parent_gene)
            .or_else(|| gene_names.get(&key))
            .or_else(|| tx.and_then(|tf| tf.attrs.get("Name")))
            .or_else(|| own_attr("Name"))
            .or_else(|| own_attr("locus_tag"))
            .map(|s| clean(s))
            .unwrap_or_else(|| clean(&key));
        let protein = own_attr("protein_id")
            .or_else(|| tx.and_then(|tf| tf.attrs.get("protein_id").or_else(|| tf.attrs.get("Name"))))
            .or_else(|| own_attr("Name"))
            .map(|s| clean(s))
            .unwrap_or_else(|| clean(&key));
        let parse_table = |raw: &str| -> Result<u8> {
            let t = raw
                .parse::<u8>()
                .ok()
                .filter(|&id| genetic_code(id).is_some());
            t.ok_or_else(|| anyhow::anyhow!("CDS {key}: unsupported GFF3 transl_table={raw}"))
        };
        let mut raw_tables = segs
            .iter()
            .filter_map(|s| s.attrs.get("transl_table").map(String::as_str));
        let transl_table = if let Some(first_tt) = raw_tables.next() {
            let t = parse_table(first_tt)?;
            for other_tt in raw_tables {
                if parse_table(other_tt)? != t {
                    bail!("CDS {key} has conflicting transl_table values");
                }
            }
            t
        } else if let Some(tx_tt) = tx.and_then(|tf| tf.attrs.get("transl_table")) {
            parse_table(tx_tt)?
        } else if let Some(gene_tt) = tx
            .into_iter()
            .flat_map(|tf| &tf.parents)
            .chain(&first.parents)
            .filter_map(|id| {
                gene_features
                    .get(id.as_str())
                    .and_then(|gf| gf.attrs.get("transl_table"))
            })
            .next()
        {
            parse_table(gene_tt)?
        } else {
            1
        };
        let (five_prime, three_prime) = if strand == b'+' {
            ("start_range", "end_range")
        } else {
            ("end_range", "start_range")
        };
        let complete_start = phase == 0
            && !first.attrs.contains_key(five_prime)
            && (first.attrs.get("partial").is_none_or(|v| v != "true")
                || first.attrs.contains_key(three_prime));
        let protein_seq = translate(&cds, phase, transl_table, complete_start);
        if cds.len().saturating_sub(phase) % 3 != 0 {
            warnings.push(format!(
                "CDS {key} ({gene}) is not a multiple of 3; the last partial codon is ignored"
            ));
        }
        transcripts.push(Transcript {
            contig,
            gene,
            protein,
            strand,
            segments,
            phase,
            transl_table,
            complete_start,
            cds,
            protein_seq,
            peptides: Vec::new(),
        });
    }
    // Mature peptides hang off a CDS by Parent = its ID. A peptide that spans a ribosomal
    // slippage or splice is several rows sharing one ID: they are one peptide.
    let mut peptides: BTreeMap<(&str, &str, Option<&str>, usize), Vec<&Feature>> = BTreeMap::new();
    for (n, f) in features.iter().enumerate().filter(|(_, f)| is_peptide(&f.kind)) {
        let id = f.attrs.get("ID").map(String::as_str);
        for parent in &f.parents {
            peptides
                .entry((&f.contig, parent, id, if id.is_some() { 0 } else { n }))
                .or_default()
                .push(f);
        }
    }
    for ((contig, parent, _, _), rows) in peptides {
        for t in transcripts.iter_mut().filter(|t| t.contig == contig) {
            let owns = features.iter().any(|c| {
                c.kind == "CDS"
                    && (cds_keys(c).iter().any(|k| k == parent)
                        || c.attrs.get("ID").map(String::as_str) == Some(parent))
                    && c.contig == t.contig
                    && t.segments.contains(&(c.start - 1, c.end))
            });
            if !owns {
                continue;
            }
            // On the minus strand the end of a feature has the lower coding-sequence index.
            let indices: Vec<usize> = rows
                .iter()
                .flat_map(|f| t.indices(f.start - 1).into_iter().chain(t.indices(f.end - 1)))
                .collect();
            if let (Some(&lo), Some(&hi)) = (indices.iter().min(), indices.iter().max()) {
                if lo >= t.phase {
                    t.peptides.push(Peptide {
                        name: peptide_label(rows[0]),
                        start: (lo - t.phase) / 3,
                        end: (hi - t.phase) / 3 + 1,
                    });
                }
            }
        }
    }
    Ok(transcripts)
}

#[derive(Clone, Debug)]
struct Allele {
    pos0: i64,
    reference: Vec<u8>,
    alt: Vec<u8>,
}

struct Effect {
    consequence: &'static str,
    aa_change: String,
    cds_change: String,
    codon_change: String,
    peptide: String,
    /// Protein positions (0-based) whose residue changed, for codon sharing.
    codons: Vec<usize>,
}

fn aa(b: u8) -> char {
    b as char
}

/// One change to the coding sequence: positions [start, end) replaced by `replacement`.
struct Edit {
    start: usize,
    end: usize,
    replacement: Vec<u8>,
    /// Allele (by position in the call) the edit belongs to.
    group: usize,
    text: String,
}

/// The coding-sequence edits an allele makes in a transcript; `None` when it does not
/// touch the CDS, is not a substitution or simple indel, or its REF disagrees with the reference.
fn edits_of(t: &Transcript, a: &Allele, reference: &[u8], group: usize) -> Option<Vec<Edit>> {
    let Ok(pos0) = usize::try_from(a.pos0) else {
        return None;
    };
    if a.reference.is_empty()
        || a.alt.is_empty()
        || !a.reference.iter().all(|&b| crate::reference::is_acgt(b))
        || !a.alt.iter().all(|&b| crate::reference::is_acgt(b))
    {
        return None;
    }
    let ref_end = pos0.checked_add(a.reference.len())?;
    let ref_slice = reference.get(pos0..ref_end)?;
    if !ref_slice.eq_ignore_ascii_case(&a.reference) {
        return None;
    }
    let ref_len = a.reference.len();
    let alt_len = a.alt.len();
    let snv = ref_len == 1 && alt_len == 1;
    let left_ins = ref_len == 1 && alt_len > 1 && a.alt[0].eq_ignore_ascii_case(&a.reference[0]);
    let right_ins = a.pos0 == 0
        && !left_ins
        && ref_len == 1
        && alt_len > 1
        && a.alt
            .last()
            .is_some_and(|b| b.eq_ignore_ascii_case(&a.reference[0]));
    let left_del = alt_len == 1 && ref_len > 1 && a.alt[0].eq_ignore_ascii_case(&a.reference[0]);
    let right_del = a.pos0 == 0
        && !left_del
        && alt_len == 1
        && ref_len > 1
        && a.reference
            .last()
            .is_some_and(|b| b.eq_ignore_ascii_case(&a.alt[0]));
    if snv {
        let touched = t.indices(a.pos0);
        if touched.is_empty() {
            return None;
        }
        let strand_ref = if t.strand == b'-' {
            complement(a.reference[0])
        } else {
            a.reference[0].to_ascii_uppercase()
        };
        let strand_alt = if t.strand == b'-' {
            complement(a.alt[0])
        } else {
            a.alt[0].to_ascii_uppercase()
        };
        if t.cds[touched[0]] != strand_ref {
            return None; // the VCF REF disagrees with the reference
        }
        return Some(
            touched
                .iter()
                .map(|&i| Edit {
                    start: i,
                    end: i + 1,
                    replacement: vec![strand_alt],
                    group,
                    text: format!(
                        "c.{}{}>{}",
                        i + 1 - t.phase.min(i),
                        strand_ref as char,
                        strand_alt as char
                    ),
                })
                .collect(),
        );
    }
    if left_del || right_del {
        let start = if left_del { a.pos0 + 1 } else { 0 };
        let end = start + (ref_len as i64 - 1);
        let mut idx: Vec<usize> = Vec::new();
        for p in start..end {
            let i = t.indices(p);
            if i.len() != 1 {
                return None;
            }
            idx.push(i[0]);
        }
        idx.sort_unstable();
        if idx.windows(2).any(|w| w[1] != w[0] + 1) {
            return None;
        }
        let (first, last) = (idx[0], *idx.last().unwrap());
        return Some(vec![Edit {
            start: first,
            end: last + 1,
            replacement: Vec::new(),
            group,
            text: format!(
                "c.{}_{}del",
                first + 1 - t.phase.min(first),
                last + 1 - t.phase.min(last)
            ),
        }]);
    }
    if left_ins {
        // Insertion between pos0 and pos0 + 1 in genome orientation.
        let (left, right) = (t.indices(a.pos0), t.indices(a.pos0 + 1));
        if left.len() != 1 || right.len() != 1 {
            return None;
        }
        let ins_seq = &a.alt[1..];
        // On the minus strand the base after the insertion in the genome comes first in the
        // coding sequence, so the new bases go in front of the one the anchor maps to.
        let (at, seq) = if t.strand == b'-' {
            (left[0], revcomp(ins_seq))
        } else {
            (right[0], ins_seq.to_ascii_uppercase())
        };
        if (t.strand == b'-' && right[0] + 1 != left[0])
            || (t.strand == b'+' && right[0] != left[0] + 1)
        {
            return None; // insertion at a segment join
        }
        let text = format!(
            "c.{}_{}ins{}",
            at - t.phase.min(at),
            at + 1 - t.phase.min(at),
            String::from_utf8_lossy(&seq)
        );
        return Some(vec![Edit {
            start: at,
            end: at,
            replacement: seq,
            group,
            text,
        }]);
    }
    if right_ins {
        let right = t.indices(0);
        if right.len() != 1 {
            return None;
        }
        let ins_seq = &a.alt[..alt_len - 1];
        let (at, seq) = if t.strand == b'-' {
            (right[0] + 1, revcomp(ins_seq))
        } else {
            (right[0], ins_seq.to_ascii_uppercase())
        };
        let text = format!(
            "c.{}_{}ins{}",
            at.saturating_sub(t.phase),
            at + 1 - t.phase.min(at),
            String::from_utf8_lossy(&seq)
        );
        return Some(vec![Edit {
            start: at,
            end: at,
            replacement: seq,
            group,
            text,
        }]);
    }
    None
}

/// Order of consequence severity, for comparing a combined effect with its alleles alone.
fn severity(consequence: &str) -> u8 {
    match consequence {
        "frameshift_variant" => 7,
        "stop_gained" => 6,
        "start_lost" => 5,
        "stop_lost" => 4,
        "inframe_deletion" | "inframe_insertion" => 3,
        "missense_variant" => 2,
        "synonymous_variant" => 1,
        _ => 0,
    }
}

fn effect_of(t: &Transcript, a: &Allele, reference: &[u8]) -> Option<Effect> {
    effect_alleles(t, &[a], reference)
}

/// Joint effect of several alleles carried together (one molecule or haplotype).
fn effect_alleles(t: &Transcript, alleles: &[&Allele], reference: &[u8]) -> Option<Effect> {
    let mut edits: Vec<Edit> = Vec::new();
    for (g, a) in alleles.iter().enumerate() {
        edits.extend(edits_of(t, a, reference, g)?);
    }
    if edits.is_empty() {
        return None;
    }
    edits.sort_by_key(|e| (e.start, e.end));
    if edits.windows(2).any(|w| w[0].end > w[1].start) {
        return None; // overlapping edits cannot be applied together
    }
    let translated_start = t.phase;
    let translated_end = t.phase + t.protein_seq.len() * 3;
    let touches_translated = |e: &Edit| {
        if e.start < e.end {
            e.start < translated_end && e.end > translated_start
        } else if t.phase == 0 {
            e.start < translated_end
        } else {
            e.start > translated_start && e.start < translated_end
        }
    };
    if !edits.iter().any(touches_translated) {
        return None;
    }
    let mut alt_cds = t.cds.clone();
    for e in edits.iter().rev() {
        alt_cds.splice(e.start..e.end, e.replacement.iter().copied());
    }
    let in_frame_idx = edits.iter().find_map(|e| {
        if e.start < translated_end
            && (e.end > translated_start || (e.start == e.end && e.start >= translated_start))
        {
            Some(e.start.max(translated_start))
        } else {
            None
        }
    })?;
    let mut seen_group = std::collections::HashSet::new();
    let cds_change = edits
        .iter()
        .filter(|e| seen_group.insert(e.group))
        .map(|e| e.text.as_str())
        .collect::<Vec<_>>()
        .join("+");
    let mut codon_change = ".".to_owned();
    if edits
        .iter()
        .all(|e| e.end == e.start + 1 && e.replacement.len() == 1)
        && in_frame_idx >= translated_start
    {
        let c0 = translated_start + (in_frame_idx - translated_start) / 3 * 3;
        if c0 + 3 <= t.cds.len() && c0 + 3 <= alt_cds.len() {
            codon_change = format!(
                "{}>{}",
                String::from_utf8_lossy(&t.cds[c0..c0 + 3]),
                String::from_utf8_lossy(&alt_cds[c0..c0 + 3])
            );
        }
    }
    let alt_protein = translate(&alt_cds, t.phase, t.transl_table, t.complete_start);
    let refp = &t.protein_seq;
    let length_change = alt_cds.len() as i64 - t.cds.len() as i64;
    let mut codons = Vec::new();
    let (consequence, aa_change, peptide);
    if length_change % 3 != 0 {
        let first = (0..refp.len().min(alt_protein.len()))
            .find(|&i| refp[i] != alt_protein[i])
            .unwrap_or(refp.len().min(alt_protein.len()));
        let pos = if first < refp.len() {
            first
        } else {
            refp.len().saturating_sub(1)
        };
        consequence = "frameshift_variant";
        aa_change = format!(
            "{}{}fs",
            aa(refp.get(pos).copied().unwrap_or(b'X')),
            pos + 1
        );
        peptide = peptide_of(t, pos, None);
        codons.push(pos);
    } else if length_change == 0 {
        // X is an unknown residue. A change in an ambiguous codon is not evidence
        // of a synonymous or a missense substitution. Unchanged ambiguous codons elsewhere are fine.
        if t.cds[t.phase..]
            .chunks_exact(3)
            .zip(alt_cds[t.phase..].chunks_exact(3))
            .enumerate()
            .any(|(i, (r, a))| r != a && (refp[i] == b'X' || alt_protein[i] == b'X'))
        {
            return None;
        }
        let diffs: Vec<usize> = (0..refp.len().min(alt_protein.len()))
            .filter(|&i| refp[i] != alt_protein[i])
            .collect();
        if diffs.is_empty() {
            let c = (in_frame_idx - translated_start) / 3;
            let &ref_aa = refp.get(c)?;
            consequence = "synonymous_variant";
            aa_change = format!("{}{}=", aa(ref_aa), c + 1);
            peptide = peptide_of(t, c, None);
            codons.push(c);
        } else {
            let i = diffs[0];
            let (r, v) = (refp[i], alt_protein[i]);
            // Several residues can change (alleles carried together, or a base read twice at a
            // ribosomal slip), so the class looks at all of them.
            consequence = if diffs
                .iter()
                .any(|&d| alt_protein[d] == b'*' && refp[d] != b'*')
            {
                "stop_gained"
            } else if diffs
                .iter()
                .any(|&d| refp[d] == b'*' && alt_protein[d] != b'*')
            {
                "stop_lost"
            } else if i == 0 && t.complete_start && r == b'M' {
                "start_lost"
            } else {
                "missense_variant"
            };
            aa_change = diffs
                .iter()
                .map(|&d| format!("{}{}{}", aa(refp[d]), d + 1, aa(alt_protein[d])))
                .collect::<Vec<_>>()
                .join("+");
            peptide = peptide_of(t, i, Some((r, v)));
            codons = diffs;
        }
    } else {
        let n = refp.len().min(alt_protein.len());
        let mut p = (0..n).find(|&i| refp[i] != alt_protein[i]).unwrap_or(n);
        let mut s = 0usize;
        while s < refp.len() - p.min(refp.len())
            && s < alt_protein.len() - p.min(alt_protein.len())
            && refp[refp.len() - 1 - s] == alt_protein[alt_protein.len() - 1 - s]
        {
            s += 1;
        }
        p = p.min(refp.len());
        let ref_mid = &refp[p..refp.len() - s.min(refp.len() - p)];
        let alt_mid = &alt_protein[p.min(alt_protein.len())
            ..alt_protein.len() - s.min(alt_protein.len() - p.min(alt_protein.len()))];
        let range = |mid: &[u8]| -> String {
            if mid.len() == 1 {
                format!("{}{}", aa(mid[0]), p + 1)
            } else {
                format!(
                    "{}{}_{}{}",
                    aa(mid[0]),
                    p + 1,
                    aa(*mid.last().unwrap()),
                    p + mid.len()
                )
            }
        };
        if alt_mid.contains(&b'*') && !ref_mid.contains(&b'*') {
            consequence = "stop_gained";
        } else if ref_mid.contains(&b'*') && !alt_mid.contains(&b'*') {
            consequence = "stop_lost";
        } else if length_change > 0 {
            consequence = "inframe_insertion";
        } else {
            consequence = "inframe_deletion";
        }
        let alt_text = String::from_utf8_lossy(alt_mid).into_owned();
        aa_change = if ref_mid.is_empty() {
            // An insertion has a residue on each side, except at either end of the protein.
            if refp.is_empty() {
                format!("ins{alt_text}")
            } else if p == 0 {
                format!("_{}1ins{alt_text}", aa(refp[0]))
            } else if p >= refp.len() {
                format!("{}{}_ins{alt_text}", aa(refp[refp.len() - 1]), refp.len())
            } else {
                format!(
                    "{}{}_{}{}ins{alt_text}",
                    aa(refp[p - 1]),
                    p,
                    aa(refp[p]),
                    p + 1
                )
            }
        } else if alt_mid.is_empty() {
            format!("{}del", range(ref_mid))
        } else {
            format!("{}delins{alt_text}", range(ref_mid))
        };
        peptide = peptide_of(t, p, None);
        codons.push(p);
    }
    Some(Effect {
        consequence,
        aa_change,
        cds_change,
        codon_change,
        peptide,
        codons,
    })
}

/// "nsp12" (or "nsp12:P323L" for a substitution) for the peptide holding protein position `pos`.
fn peptide_of(t: &Transcript, pos: usize, substitution: Option<(u8, u8)>) -> String {
    match t.peptides.iter().find(|p| p.start <= pos && pos < p.end) {
        Some(p) => match substitution {
            Some((r, v)) => format!("{}:{}{}{}", p.name, aa(r), pos - p.start + 1, aa(v)),
            None => p.name.clone(),
        },
        None => ".".to_owned(),
    }
}

#[derive(Debug, Default)]
pub struct AnnotateSummary {
    pub transcripts: usize,
    pub records: u64,
    pub annotated_records: u64,
    pub entries: u64,
    pub by_consequence: BTreeMap<String, u64>,
    pub shared_codon_alleles: u64,
    pub skipped_alleles: u64,
    /// Codons counted from the reads, and those where molecules show a residue that no
    /// single allele predicts (the joint effect of alleles carried together).
    pub codons_observed: u64,
    pub codons_joint_residue: u64,
    pub haplotype_effects: u64,
    pub haplotype_effects_differ: u64,
    pub dense_alleles: u64,
    pub warnings: Vec<String>,
}

/// Which command `--phase` runs to build haplotypes inline.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PhaseMode {
    #[default]
    Haplotype,
    Reconstruct,
}

pub struct AnnotateOptions {
    /// BAM the VCF was called from; enables the observed-codon columns.
    pub bam: Option<std::path::PathBuf>,
    pub min_mapq: u8,
    pub min_baseq: u8,
    pub exclude_duplicates: bool,
    /// Platform override when inspecting `--bam` (`None` = auto).
    pub platform: Option<crate::preflight::Platform>,
    /// BED of primer intervals to mask at read ends.
    pub primers: Option<std::path::PathBuf>,
    /// Table of the residues molecules show at every codon touched by a PASS substitution.
    pub codon_table: Option<std::path::PathBuf>,
    /// `minorcall haplotype` or `minorcall reconstruct` output, and where to write combined effects.
    pub haplotypes: Option<std::path::PathBuf>,
    pub haplotype_effects: Option<std::path::PathBuf>,
    /// Run phasing inline instead of reading a haplotype table.
    pub phase: bool,
    /// Phasing command to run for `--phase`.
    pub phase_mode: PhaseMode,
    /// Other PASS alleles within this many bases are counted in INFO/MCDENS.
    pub cluster_window: u64,
    /// Set INFO/MCCLUSTER when at least this many are found (0 = never).
    pub cluster_min: usize,
}

/// Genomic position of coding-sequence index `idx`.
fn genome_pos(t: &Transcript, idx: usize) -> Option<i64> {
    let mut offset = 0usize;
    for &(s, e) in &t.segments {
        let len = (e - s) as usize;
        if idx < offset + len {
            let k = (idx - offset) as i64;
            return Some(if t.strand == b'-' { e - 1 - k } else { s + k });
        }
        offset += len;
    }
    None
}

/// The bases a read aligns at three reference positions, each if its quality is high enough: one
/// pass over the CIGAR, with no allocation, because this runs for every read at every codon.
fn bases_at(
    rec: &bam::Record,
    positions: &[i64; 3],
    min_baseq: u8,
    primer_mask: (u64, u64),
    junction: (usize, usize),
) -> [Option<u8>; 3] {
    let mut found = [None; 3];
    let (seq, qual) = (rec.seq(), rec.qual());
    let (mut r, mut q) = (rec.pos(), 0usize);
    for &op in rec.raw_cigar() {
        let n = i64::from(op >> 4);
        match op & 0xf {
            // M, =, X
            0 | 7 | 8 => {
                for (slot, &p) in found.iter_mut().zip(positions) {
                    if r <= p
                        && p < r + n
                        && !bam_io::in_primer_mask(primer_mask, p as u64)
                    {
                        let qi = q + (p - r) as usize;
                        if qi < qual.len()
                            && qi < seq.len()
                            && qi >= junction.0
                            && qi < junction.1
                            && bam_io::usable_bq(qual[qi], min_baseq)
                        {
                            *slot = Some(seq[qi].to_ascii_uppercase());
                        }
                    }
                }
                r += n;
                q += n as usize;
            }
            // I, S
            1 | 4 => q += n as usize,
            // D, N
            2 | 3 => r += n,
            _ => {} // H, P
        }
    }
    found
}

/// A residue counts as a joint effect only if enough molecules show it: a few molecules with a
/// miscalled base are common at depth and say nothing about alleles carried together.
const JOINT_MIN_MOLECULES: usize = 5;
const JOINT_MIN_FRACTION: f64 = 0.01;

struct CodonObs {
    informative: usize,
    codons: BTreeMap<String, usize>,
    residues: BTreeMap<u8, usize>,
}

/// End of the alignment on the reference (exclusive), without building the CIGAR.
fn reference_end(rec: &bam::Record) -> i64 {
    rec.pos()
        + rec
            .raw_cigar()
            .iter()
            .filter(|op| matches!(*op & 0xf, 0 | 2 | 3 | 7 | 8))
            .map(|op| i64::from(op >> 4))
            .sum::<i64>()
}

/// Widest stretch of reference one fetch serves. A fetch near a position still scans the reads
/// of its whole index bin, so codons are answered in sorted stretches, not one fetch each.
const OBSERVE_SPAN: i64 = 1_500;

/// Three reference positions that make up a codon, and where they lie.
struct Spot {
    tid: u32,
    contig_idx: usize,
    positions: [i64; 3],
    lo: i64,
    hi: i64,
}

/// The codon each molecule shows at each codon in `keys` (transcript, codon). A read pair is one
/// molecule; mates that disagree on a base, deletions inside the codon and low-quality bases make
/// the molecule uninformative for it. Codons that fall on the same three positions (ORF1a and
/// ORF1ab) are counted once.
#[allow(clippy::too_many_arguments)]
fn observe_codons(
    bam: &mut bam::IndexedReader,
    transcripts: &[Transcript],
    keys: &[(usize, usize)],
    opts: &AnnotateOptions,
    min_baseq: u8,
    long_reads: bool,
    primers: &crate::reference::Intervals,
) -> Result<HashMap<(usize, usize), CodonObs>> {
    let header = bam.header().clone();
    let mut spots: Vec<Spot> = Vec::new();
    let mut spot_of: HashMap<(u32, [i64; 3]), usize> = HashMap::new();
    let mut key_spot: Vec<((usize, usize), usize)> = Vec::new();
    for &(ti, codon) in keys {
        let t = &transcripts[ti];
        let Some(tid) = header.tid(t.contig.as_bytes()) else {
            continue;
        };
        let c0 = t.phase + 3 * codon;
        if c0 + 3 > t.cds.len() {
            continue;
        }
        let Some(p) = (0..3)
            .map(|k| genome_pos(t, c0 + k))
            .collect::<Option<Vec<i64>>>()
        else {
            continue;
        };
        let positions = [p[0], p[1], p[2]];
        let index = *spot_of.entry((tid, positions)).or_insert_with(|| {
            spots.push(Spot {
                tid,
                contig_idx: ti,
                positions,
                lo: *positions.iter().min().unwrap(),
                hi: *positions.iter().max().unwrap() + 1,
            });
            spots.len() - 1
        });
        key_spot.push(((ti, codon), index));
    }
    let mut order: Vec<usize> = (0..spots.len()).collect();
    order.sort_by_key(|&i| (spots[i].tid, spots[i].lo, spots[i].positions));
    // Forward-strand base triples shown by molecules, with how many show each.
    let mut counts: Vec<BTreeMap<[u8; 3], usize>> = vec![BTreeMap::new(); spots.len()];
    let mut start = 0;
    while start < order.len() {
        let first = &spots[order[start]];
        let (tid, lo) = (first.tid, first.lo);
        let contig_primers = primers.of_contig(&transcripts[first.contig_idx].contig);
        let mut stop = start + 1;
        let mut hi = first.hi;
        while stop < order.len()
            && spots[order[stop]].tid == tid
            && spots[order[stop]].hi - lo <= OBSERVE_SPAN
        {
            hi = hi.max(spots[order[stop]].hi);
            stop += 1;
        }
        let chunk = &order[start..stop];
        let widest = chunk
            .iter()
            .map(|&i| spots[i].hi - spots[i].lo)
            .max()
            .unwrap_or(3);
        let mut molecules: Vec<HashMap<u128, [u8; 3]>> = vec![HashMap::new(); chunk.len()];
        let mut mol_scratch: Vec<u8> = Vec::new();
        bam.fetch((tid, lo, hi))?;
        let mut rec = bam::Record::new();
        while let Some(res) = bam.read(&mut rec) {
            res?;
            let voff = bam.tell();
            if bam_io::is_unusable(&rec, opts.min_mapq, opts.exclude_duplicates) {
                continue;
            }
            let span = if contig_primers.is_empty() {
                (0, 0)
            } else {
                bam_io::aligned_span(&rec)
            };
            let primer_mask = bam_io::primer_mask_for_record(contig_primers, &rec, span, long_reads);
            let junction = if long_reads {
                bam_io::junction_bounds(&rec)
            } else {
                (0, rec.seq_len())
            };
            let (from, to) = (rec.pos(), reference_end(&rec));
            let begin = chunk.partition_point(|&i| spots[i].lo + widest <= from);
            let end = chunk.partition_point(|&i| spots[i].lo < to);
            let mut name = None;
            for (offset, &i) in chunk[begin..end.max(begin)].iter().enumerate() {
                let spot = &spots[i];
                if spot.hi <= from {
                    continue;
                }
                let bases = bases_at(
                    &rec,
                    &spot.positions,
                    min_baseq,
                    primer_mask,
                    junction,
                );
                if bases.iter().all(Option::is_none) {
                    continue;
                }
                let key = *name.get_or_insert_with(|| {
                    crate::read_identity::molecule_key_at(&mut mol_scratch, &rec, Some(voff))
                });
                let entry = molecules[begin + offset].entry(key).or_insert([0; 3]);
                for (slot, base) in entry.iter_mut().zip(bases) {
                    if let Some(b) = base {
                        *slot = match *slot {
                            0 => b,
                            x if x == b => x,
                            _ => b'!', // mates disagree
                        };
                    }
                }
            }
        }
        for (k, &i) in chunk.iter().enumerate() {
            for bases in molecules[k].values() {
                if bases.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                    *counts[i].entry(*bases).or_default() += 1;
                }
            }
        }
        start = stop;
    }
    let mut observed = HashMap::new();
    for ((ti, codon), index) in key_spot {
        let t = &transcripts[ti];
        let mut obs = CodonObs {
            informative: 0,
            codons: BTreeMap::new(),
            residues: BTreeMap::new(),
        };
        for (bases, &n) in &counts[index] {
            let coding: Vec<u8> = bases
                .iter()
                .map(|&b| if t.strand == b'-' { complement(b) } else { b })
                .collect();
            obs.informative += n;
            *obs.codons
                .entry(String::from_utf8_lossy(&coding).into_owned())
                .or_default() += n;
            *obs.residues
                .entry(translate_codon(
                    &coding,
                    t.transl_table,
                    codon == 0 && t.complete_start,
                ))
                .or_default() += n;
        }
        observed.insert((ti, codon), obs);
    }
    Ok(observed)
}

fn parse_site(s: &str) -> Option<Allele> {
    let (pos, rest) = s.split_once(':')?;
    let (r, a) = rest.split_once('>')?;
    Some(Allele {
        pos0: pos.parse::<i64>().ok()? - 1,
        reference: r.as_bytes().to_vec(),
        alt: a.as_bytes().to_vec(),
    })
}

/// Combined protein effect of each haplotype from `minorcall haplotype`, set against
/// what its alleles do alone.
fn write_haplotype_effects(
    haplotypes: &Path,
    output: &Path,
    reference: &HashMap<String, Vec<u8>>,
    transcripts: &[Transcript],
    summary: &mut AnnotateSummary,
) -> Result<()> {
    let text = std::fs::read_to_string(haplotypes)
        .with_context(|| format!("reading {}", haplotypes.display()))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name);
    let (
        Some(c_block),
        Some(c_contig),
        Some(c_sites),
        Some(c_hap),
        Some(c_pat),
        Some(c_mol),
        Some(c_inf),
        Some(c_freq),
    ) = (
        col("block"),
        col("contig"),
        col("sites"),
        col("haplotype"),
        col("pattern"),
        col("molecules"),
        col("informative_molecules"),
        col("frequency"),
    )
    else {
        bail!(
            "{} is not `minorcall haplotype` output",
            haplotypes.display()
        );
    };
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(output).with_context(|| format!("creating {}", output.display()))?,
    );
    writeln!(out, "block\thaplotype\tpattern\tfrequency\tmolecules\tinformative_molecules\talleles\tgene\tprotein\tconsequence\taa_change\tcds_change\talone\tdiffers")?;
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len()
            <= c_freq
                .max(c_inf)
                .max(c_mol)
                .max(c_pat)
                .max(c_hap)
                .max(c_sites)
            || f[c_hap] == "other"
        {
            continue;
        }
        let sites: Vec<Allele> = f[c_sites].split(',').filter_map(parse_site).collect();
        let chosen: Vec<&Allele> = f[c_pat]
            .chars()
            .zip(&sites)
            .filter(|(c, _)| *c == '1')
            .map(|(_, a)| a)
            .collect();
        if chosen.is_empty() {
            continue;
        }
        for t in transcripts.iter().filter(|t| t.contig == f[c_contig]) {
            let ref_seq = reference.get(&t.contig).map(Vec::as_slice).unwrap_or(&[]);
            let touching: Vec<&Allele> = chosen
                .iter()
                .copied()
                .filter(|a| edits_of(t, a, ref_seq, 0).is_some())
                .collect();
            if touching.is_empty() {
                continue;
            }
            let Some(joint) = effect_alleles(t, &touching, ref_seq) else {
                continue;
            };
            let singles: Vec<(String, Effect)> = touching
                .iter()
                .filter_map(|a| {
                    effect_alleles(t, &[*a], ref_seq).map(|e| {
                        (
                            format!(
                                "{}:{}>{}",
                                a.pos0 + 1,
                                String::from_utf8_lossy(&a.reference),
                                String::from_utf8_lossy(&a.alt)
                            ),
                            e,
                        )
                    })
                })
                .collect();
            // Carrying the alleles together matters when it changes the outcome: the combined
            // consequence is not that of the most severe allele alone (compensating frameshifts,
            // a new stop), or substitutions that each change a residue encode a different one.
            let worst = singles
                .iter()
                .map(|(_, e)| e.consequence)
                .max_by_key(|c| severity(c));
            let all_substitutions = singles.iter().all(|(_, e)| {
                matches!(
                    e.consequence,
                    "missense_variant"
                        | "synonymous_variant"
                        | "stop_gained"
                        | "stop_lost"
                        | "start_lost"
                )
            });
            let alone_changes = singles
                .iter()
                .filter(|(_, e)| e.consequence != "synonymous_variant")
                .map(|(_, e)| e.aa_change.as_str())
                .collect::<Vec<_>>()
                .join("+");
            let joint_changes = if joint.consequence == "synonymous_variant" {
                String::new()
            } else {
                joint.aa_change.clone()
            };
            let differs = touching.len() > 1
                && (worst != Some(joint.consequence)
                    || (all_substitutions && alone_changes != joint_changes));
            let alone: Vec<(String, String)> =
                singles.into_iter().map(|(k, e)| (k, e.aa_change)).collect();
            summary.haplotype_effects += 1;
            summary.haplotype_effects_differ += u64::from(differs);
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                f[c_block],
                f[c_hap],
                f[c_pat],
                f[c_freq],
                f[c_mol],
                f[c_inf],
                touching
                    .iter()
                    .map(|a| format!(
                        "{}:{}>{}",
                        a.pos0 + 1,
                        String::from_utf8_lossy(&a.reference),
                        String::from_utf8_lossy(&a.alt)
                    ))
                    .collect::<Vec<_>>()
                    .join(","),
                t.gene,
                t.protein,
                joint.consequence,
                joint.aa_change,
                joint.cds_change,
                alone
                    .iter()
                    .map(|(k, c)| format!("{k}={c}"))
                    .collect::<Vec<_>>()
                    .join(";"),
                if differs { "yes" } else { "no" }
            )?;
        }
    }
    out.flush()?;
    Ok(())
}

/// Entries for one allele that differ only in the protein (ORF1a and ORF1ab share their first
/// 4,400 residues, so every change there would otherwise appear twice) become one entry that
/// names the proteins joined by `/`.
fn collapse_entries(entries: Vec<String>) -> Vec<String> {
    let mut merged: Vec<(Vec<String>, Vec<String>)> = Vec::new(); // (columns without the protein, proteins)
    for entry in entries {
        let columns: Vec<&str> = entry.split('|').collect();
        let protein = columns[3].to_owned();
        let rest: Vec<String> = columns
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != 3)
            .map(|(_, c)| (*c).to_owned())
            .collect();
        match merged.iter_mut().find(|(r, _)| *r == rest) {
            Some((_, proteins)) => {
                if !proteins.contains(&protein) {
                    proteins.push(protein);
                }
            }
            None => merged.push((rest, vec![protein])),
        }
    }
    merged
        .into_iter()
        .map(|(mut rest, proteins)| {
            rest.insert(3, proteins.join("/"));
            rest.join("|")
        })
        .collect()
}

/// Validate conflicting or incomplete `annotate` option combinations before reading inputs
/// or creating any output file.
pub fn validate_options(opts: &AnnotateOptions) -> Result<()> {
    if opts.haplotype_effects.is_some() && !opts.phase && opts.haplotypes.is_none() {
        bail!("--haplotype-effects requires --haplotypes or --phase");
    }
    if opts.phase && (opts.bam.is_none() || opts.haplotype_effects.is_none()) {
        bail!("--phase needs --bam and --haplotype-effects");
    }
    if opts.phase && opts.haplotypes.is_some() {
        bail!("--phase and --haplotypes are alternatives: one computes the haplotypes, the other reads them");
    }
    if opts.haplotypes.is_some() && opts.haplotype_effects.is_none() {
        bail!("--haplotypes needs --haplotype-effects (where to write the combined effects)");
    }
    if opts.codon_table.is_some() && opts.bam.is_none() {
        bail!("--codon-table needs --bam");
    }
    Ok(())
}

/// Alleles eligible for PASS-only summaries. Consequences are still written for filtered records.
fn passing_alts<'a>(filter: &str, alts: &'a str, info: &'a str) -> impl Iterator<Item = &'a str> {
    let pass = filter == "PASS";
    let mut tags = info
        .split(';')
        .find_map(|field| field.strip_prefix("AS_FILTER="))
        .map(|s| s.split(','));
    alts.split(',').filter(move |&alt| {
        pass && tags.as_mut().is_none_or(|t| t.next() == Some("PASS")) && alt != "*"
    })
}

pub fn annotate(
    vcf: &Path,
    reference_path: &Path,
    gff: &Path,
    output: &Path,
    opts: &AnnotateOptions,
) -> Result<AnnotateSummary> {
    validate_options(opts)?;
    let (_, reference) = crate::reference::read_fasta(reference_path)?;
    let mut summary = AnnotateSummary::default();
    let transcripts = load_transcripts(gff, &reference, &mut summary.warnings)?;
    if transcripts.is_empty() {
        bail!(
            "no CDS features on a contig of the reference were found in {}",
            gff.display()
        );
    }
    summary.transcripts = transcripts.len();
    let lines: Vec<String> = vcf_io::text_lines(vcf)?;
    // Pass one over the PASS alleles: which codons they change (to flag codons hit more than
    // once), the residue each substitution predicts, and the positions for the density count.
    let mut codon_hits: HashMap<(usize, usize), Vec<String>> = HashMap::new();
    let mut substitution_codons: BTreeMap<(usize, usize), ()> = BTreeMap::new();
    let mut predicted: HashMap<(usize, usize), std::collections::BTreeSet<u8>> = HashMap::new();
    let mut pass_positions: HashMap<String, Vec<i64>> = HashMap::new();
    for line in lines.iter().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            continue;
        }
        let Ok(pos) = f[1].parse::<i64>() else {
            continue;
        };
        if pos <= 0 {
            continue;
        }
        for alt in passing_alts(f[6], f[4], f[7]) {
            pass_positions.entry(f[0].to_owned()).or_default().push(pos);
            let allele = Allele {
                pos0: pos - 1,
                reference: f[3].as_bytes().to_vec(),
                alt: alt.as_bytes().to_vec(),
            };
            let substitution = f[3].len() == 1 && alt.len() == 1;
            for (ti, t) in transcripts
                .iter()
                .enumerate()
                .filter(|(_, t)| t.contig == f[0])
            {
                if let Some(e) = effect_of(t, &allele, &reference[&t.contig]) {
                    for &c in &e.codons {
                        codon_hits
                            .entry((ti, c))
                            .or_default()
                            .push(format!("{}:{}>{}", pos, f[3], alt));
                    }
                    if substitution && e.codons.len() == 1 {
                        substitution_codons.insert((ti, e.codons[0]), ());
                        if let Some(last) = e.aa_change.bytes().last() {
                            let residue = if last == b'=' {
                                e.aa_change.bytes().next().unwrap_or(b'X')
                            } else {
                                last
                            };
                            predicted
                                .entry((ti, e.codons[0]))
                                .or_default()
                                .insert(residue);
                        }
                    }
                }
            }
        }
    }
    for v in pass_positions.values_mut() {
        v.sort_unstable();
    }
    // Residues the molecules show at the codons the PASS substitutions touch.
    let mut observed: HashMap<(usize, usize), CodonObs> = HashMap::new();
    let bam_info = match &opts.bam {
        Some(bam_path) => {
            crate::read_identity::validate_anonymous_pairs(bam_path)?;
            let detection = crate::preflight::detect_platform(bam_path, opts.platform, None)?;
            let long_reads = detection.reads == crate::config::ReadKind::Long;
            let min_baseq = detection.qualities.effective_min_baseq(opts.min_baseq);
            let primers = opts
                .primers
                .as_deref()
                .map(|p| crate::reference::Intervals::read(p, &reference))
                .transpose()?
                .unwrap_or_default();
            Some((bam_path, long_reads, min_baseq, primers, detection.tuning()))
        }
        None => None,
    };
    if let Some((bam_path, long_reads, min_baseq, ref primers, _)) = bam_info {
        let mut bam = bam::IndexedReader::from_path(bam_path)
            .with_context(|| format!("opening {}", bam_path.display()))?;
        let keys: Vec<(usize, usize)> = substitution_codons.keys().copied().collect();
        observed = observe_codons(
            &mut bam,
            &transcripts,
            &keys,
            opts,
            min_baseq,
            long_reads,
            primers,
        )?;
        summary.codons_observed = observed.len() as u64;
        for (key, obs) in &observed {
            let ref_residue = transcripts[key.0]
                .protein_seq
                .get(key.1)
                .copied()
                .unwrap_or(b'X');
            let singles = predicted.get(key);
            let joint = obs.residues.iter().any(|(r, n)| {
                *n >= JOINT_MIN_MOLECULES
                    && *n as f64 >= JOINT_MIN_FRACTION * obs.informative as f64
                    && *r != ref_residue
                    && singles.is_none_or(|s| !s.contains(r))
            });
            summary.codons_joint_residue += u64::from(joint);
        }
        if let Some(path) = &opts.codon_table {
            let mut table = std::io::BufWriter::new(
                std::fs::File::create(path)
                    .with_context(|| format!("creating {}", path.display()))?,
            );
            writeln!(table, "gene\tprotein\tstrand\taa_position\tref_codon\tref_residue\tobserved_codon\tobserved_residue\tmolecules\tinformative_molecules\tfraction\tpass_alleles_in_codon")?;
            let mut keys: Vec<_> = observed.keys().copied().collect();
            keys.sort_unstable();
            // Transcripts that share a residue and its observations (ORF1a/ORF1ab) give one row.
            let mut rows: Vec<(String, Vec<String>, String)> = Vec::new(); // (gene+position+codon key, proteins, row text)
            for key in keys {
                let (t, obs) = (&transcripts[key.0], &observed[&key]);
                let c0 = t.phase + 3 * key.1;
                let ref_codon = String::from_utf8_lossy(&t.cds[c0..c0 + 3]).into_owned();
                let ref_residue = t.protein_seq.get(key.1).copied().unwrap_or(b'X') as char;
                let mut alleles = codon_hits.get(&key).cloned().unwrap_or_default();
                alleles.sort();
                alleles.dedup();
                for (codon, n) in &obs.codons {
                    if *n < 2 && *codon != ref_codon {
                        continue;
                    }
                    let residue = translate_codon(
                        codon.as_bytes(),
                        t.transl_table,
                        key.1 == 0 && t.complete_start,
                    ) as char;
                    let sig = format!("{}|{}|{}|{}", t.gene, t.strand as char, key.1 + 1, codon);
                    let text = format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}",
                        ref_codon,
                        ref_residue,
                        codon,
                        residue,
                        n,
                        obs.informative,
                        *n as f64 / obs.informative as f64,
                        alleles.join("&")
                    );
                    match rows.iter_mut().find(|(s, _, x)| *s == sig && *x == text) {
                        Some((_, proteins, _)) => {
                            if !proteins.contains(&t.protein) {
                                proteins.push(t.protein.clone());
                            }
                        }
                        None => rows.push((sig, vec![t.protein.clone()], text)),
                    }
                }
            }
            for (sig, proteins, text) in rows {
                let mut parts = sig.split('|');
                let (gene, strand, position) = (
                    parts.next().unwrap_or(""),
                    parts.next().unwrap_or(""),
                    parts.next().unwrap_or(""),
                );
                // columns: gene protein strand aa_position, then ref_codon ref_residue observed_codon ... alleles
                writeln!(
                    table,
                    "{gene}\t{}\t{strand}\t{position}\t{text}",
                    proteins.join("/")
                )?;
            }
            table.flush()?;
        }
    } else if opts.codon_table.is_some() {
        bail!("--codon-table needs --bam");
    }
    if opts.phase {
        let (Some((bam_path, long_reads, min_baseq, _, tuning)), Some(out_path)) =
            (&bam_info, &opts.haplotype_effects)
        else {
            bail!("--phase needs --bam and --haplotype-effects");
        };
        if opts.haplotypes.is_some() {
            bail!("--phase and --haplotypes are alternatives: one computes the haplotypes, the other reads them");
        }
        let (table, _file) = crate::vcf_io::TemporaryVcf::create()?;
        let max_span = match (long_reads, opts.phase_mode) {
            (true, PhaseMode::Haplotype) => crate::preflight::long_read_window(bam_path)?,
            (true, PhaseMode::Reconstruct) => crate::preflight::reconstruct_window(bam_path)?.span,
            (false, PhaseMode::Haplotype) => 500,
            (false, PhaseMode::Reconstruct) => 1000,
        };
        let phasing = crate::haplotype::HaplotypeConfig {
            min_mapq: opts.min_mapq,
            min_baseq: *min_baseq,
            exclude_duplicates: opts.exclude_duplicates,
            max_span,
            // Annotate's long-read reconstruct phasing keeps 0.005 rather than the tuning's value.
            min_haplotype_fraction: if *long_reads && opts.phase_mode == PhaseMode::Reconstruct {
                0.005
            } else {
                0.01
            },
            long_reads: *long_reads,
            primers: opts.primers.clone(),
            tuning: tuning.clone(),
            ..Default::default()
        };
        match opts.phase_mode {
            PhaseMode::Haplotype => {
                crate::haplotype::run(reference_path, bam_path, vcf, &table.0, &phasing)?;
            }
            PhaseMode::Reconstruct => {
                let rec = crate::reconstruct::ReconstructConfig {
                    reads: phasing,
                    max_haplotypes: usize::MAX,
                    error_rate: 0.01,
                    keep_local: false,
                    read_assignments: None,
                    fasta: None,
                    fasta_mode: Default::default(),
                    chimeras: Default::default(),
                    also_split: None,
                    threads: 1,
                };
                crate::reconstruct::run(reference_path, bam_path, vcf, &table.0, &rec)?;
            }
        }
        write_haplotype_effects(&table.0, out_path, &reference, &transcripts, &mut summary)?;
    } else if let Some(path) = &opts.haplotypes {
        let Some(out_path) = &opts.haplotype_effects else {
            bail!("--haplotypes needs --haplotype-effects (where to write the combined effects)");
        };
        write_haplotype_effects(path, out_path, &reference, &transcripts, &mut summary)?;
    }
    let mut out = VcfSink::create(output)?;
    for line in &lines {
        if let Some(rest) = line.strip_prefix("#CHROM") {
            writeln!(out, "##INFO=<ID=MCSQ,Number=.,Type=String,Description=\"Amino-acid consequence of each alternate allele for each overlapping transcript, alone against the reference. Format: allele|consequence|gene|protein|strand|aa_change|cds_change|codon_change|peptide|shared_codon|obs_n|obs_residues. shared_codon lists other PASS alleles that change the same residue. obs_n and obs_residues (with --bam, substitutions only) are the molecules that show the whole codon and the residues they encode as residue:molecules joined by &, which gives the joint effect of alleles carried together\">")?;
            writeln!(out, "##INFO=<ID=MCDENS,Number=1,Type=Integer,Description=\"Other PASS alleles within {} bases. Descriptive: on CleanPlex amplicon data it did not separate real variants from errors\">", opts.cluster_window)?;
            if opts.cluster_min > 0 {
                writeln!(out, "##INFO=<ID=MCCLUSTER,Number=0,Type=Flag,Description=\"At least {} other PASS alleles within {} bases\">", opts.cluster_min, opts.cluster_window)?;
            }
            writeln!(
                out,
                "##minorcall_annotation={}",
                gff.file_name()
                    .map_or_else(String::new, |n| n.to_string_lossy().into_owned())
            )?;
            writeln!(out, "#CHROM{rest}")?;
            continue;
        }
        if line.starts_with('#') {
            if !line.starts_with("##minorcall_annotation=")
                && !line.starts_with("##INFO=<ID=MCSQ,")
                && !line.starts_with("##INFO=<ID=MCDENS,")
                && !line.starts_with("##INFO=<ID=MCCLUSTER,")
            {
                writeln!(out, "{line}")?;
            }
            continue;
        }
        summary.records += 1;
        let mut f: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if f.len() < 8 {
            writeln!(out, "{line}")?;
            continue;
        }
        let pos: i64 = f[1].parse().unwrap_or(0);
        let mut additions: Vec<String> = Vec::new();
        // Density of PASS alleles around this record, not counting its own alleles.
        let w = i64::try_from(opts.cluster_window).unwrap_or(i64::MAX);
        let nearby = pass_positions.get(&f[0]).map_or(0, |v| {
            let lo = v.partition_point(|&p| p < pos.saturating_sub(w));
            let hi = v.partition_point(|&p| p <= pos.saturating_add(w));
            let own = if pos > 0 {
                passing_alts(&f[6], &f[4], &f[7]).count()
            } else {
                0
            };
            hi.saturating_sub(lo).saturating_sub(own)
        });
        additions.push(format!("MCDENS={nearby}"));
        if opts.cluster_min > 0 && nearby >= opts.cluster_min {
            additions.push("MCCLUSTER".to_owned());
            summary.dense_alleles += 1;
        }
        let mut entries: Vec<String> = Vec::new();
        for (ai, alt) in f[4].clone().split(',').enumerate() {
            if pos <= 0 || alt == "*" {
                continue;
            }
            let allele = Allele {
                pos0: pos - 1,
                reference: f[3].as_bytes().to_vec(),
                alt: alt.as_bytes().to_vec(),
            };
            let mut any = false;
            for (ti, t) in transcripts
                .iter()
                .enumerate()
                .filter(|(_, t)| t.contig == f[0])
            {
                let Some(e) = effect_of(t, &allele, &reference[&t.contig]) else {
                    continue;
                };
                any = true;
                let me = format!("{pos}:{}>{alt}", f[3]);
                let mut partners: Vec<String> = e
                    .codons
                    .iter()
                    .flat_map(|c| codon_hits.get(&(ti, *c)).into_iter().flatten())
                    .filter(|p| **p != me)
                    .cloned()
                    .collect();
                partners.sort();
                partners.dedup();
                if !partners.is_empty() {
                    summary.shared_codon_alleles += 1;
                }
                let substitution = f[3].len() == 1 && alt.len() == 1 && e.codons.len() == 1;
                let (obs_n, obs_res) = match (
                    substitution,
                    observed.get(&(ti, e.codons.first().copied().unwrap_or(usize::MAX))),
                ) {
                    (true, Some(obs)) => {
                        let mut r: Vec<(&u8, &usize)> =
                            obs.residues.iter().filter(|(_, n)| **n >= 2).collect();
                        r.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
                        (
                            obs.informative.to_string(),
                            r.iter()
                                .map(|(a, n)| format!("{}:{n}", **a as char))
                                .collect::<Vec<_>>()
                                .join("&"),
                        )
                    }
                    _ => (".".to_owned(), ".".to_owned()),
                };
                entries.push(format!(
                    "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}",
                    ai + 1,
                    e.consequence,
                    t.gene,
                    t.protein,
                    t.strand as char,
                    e.aa_change,
                    e.cds_change,
                    e.codon_change,
                    e.peptide,
                    if partners.is_empty() {
                        ".".to_owned()
                    } else {
                        partners.join("&")
                    },
                    obs_n,
                    if obs_res.is_empty() {
                        ".".to_owned()
                    } else {
                        obs_res
                    }
                ));
            }
            if !any && transcripts.iter().any(|t| t.contig == f[0]) {
                let coding = transcripts.iter().any(|t| {
                    t.contig == f[0] && t.segments.iter().any(|&(s, e)| s < pos && pos <= e)
                });
                if coding {
                    summary.skipped_alleles += 1;
                }
            }
        }
        let entries = collapse_entries(entries);
        for e in &entries {
            if let Some(consequence) = e.split('|').nth(1) {
                *summary
                    .by_consequence
                    .entry(consequence.to_owned())
                    .or_default() += 1;
            }
        }
        if !entries.is_empty() {
            summary.annotated_records += 1;
            summary.entries += entries.len() as u64;
            additions.push(format!("MCSQ={}", entries.join(",")));
        }
        let mut info_parts: Vec<String> = f[7]
            .split(';')
            .filter(|k| {
                !k.is_empty()
                    && *k != "."
                    && *k != "MCCLUSTER"
                    && !k.starts_with("MCSQ=")
                    && !k.starts_with("MCDENS=")
            })
            .map(str::to_owned)
            .collect();
        info_parts.extend(additions);
        f[7] = if info_parts.is_empty() {
            ".".to_owned()
        } else {
            info_parts.join(";")
        };
        writeln!(out, "{}", f.join("\t"))?;
    }
    out.finish()?;
    Ok(summary)
}

/// Write a gene / mRNA / CDS GFF3 that `bcftools csq` accepts, from the same CDS the annotator uses.
pub fn write_csq_gff(reference_path: &Path, gff: &Path, output: &Path) -> Result<usize> {
    let (_, reference) = crate::reference::read_fasta(reference_path)?;
    let mut warnings = Vec::new();
    let transcripts = load_transcripts(gff, &reference, &mut warnings)?;
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(output).with_context(|| format!("creating {}", output.display()))?,
    );
    writeln!(out, "##gff-version 3")?;
    for (n, t) in transcripts.iter().enumerate() {
        let n = n + 1;
        let (lo, hi) = (
            t.segments.iter().map(|s| s.0).min().unwrap_or(0) + 1,
            t.segments.iter().map(|s| s.1).max().unwrap_or(0),
        );
        let strand = t.strand as char;
        writeln!(out, "{}\tminorcall\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID=gene:{n};Name={};biotype=protein_coding", t.contig, t.gene)?;
        writeln!(out, "{}\tminorcall\tmRNA\t{lo}\t{hi}\t.\t{strand}\t.\tID=transcript:{n};Parent=gene:{n};Name={};biotype=protein_coding", t.contig, t.protein)?;
        let mut phase = t.phase;
        let table = if t.transl_table == 1 {
            String::new()
        } else {
            format!(";transl_table={}", t.transl_table)
        };
        for (k, &(s, e)) in t.segments.iter().enumerate() {
            let partial = if k == 0 && t.phase == 0 && !t.complete_start {
                ";partial=true"
            } else {
                ""
            };
            writeln!(out, "{}\tminorcall\tCDS\t{}\t{e}\t.\t{strand}\t{phase}\tID=cds:{n}.{};Parent=transcript:{n};gene={};protein_id={}{table}{partial}", t.contig, s + 1, k + 1, t.gene, t.protein)?;
            let len = (e - s) as usize;
            phase = (phase + 3 - len % 3) % 3;
        }
    }
    out.flush()?;
    Ok(transcripts.len())
}

pub fn render_summary(s: &AnnotateSummary, style: &crate::report::Style) -> String {
    let mut out = format!(
        "  Transcripts: {}; records {}; annotated {} ({} entries)\n",
        s.transcripts, s.records, s.annotated_records, s.entries
    );
    if !s.by_consequence.is_empty() {
        let parts: Vec<String> = s
            .by_consequence
            .iter()
            .map(|(k, v)| format!("{k} {v}"))
            .collect();
        out.push_str(&format!("    {}\n", parts.join(", ")));
    }
    if s.codons_observed > 0 {
        out.push_str(&format!(
            "  Codons counted from the reads: {}; {} show a residue that no single allele predicts (alleles carried together)\n",
            s.codons_observed, s.codons_joint_residue
        ));
    }
    if s.haplotype_effects > 0 {
        out.push_str(&format!(
            "  Haplotype effects: {}; {} differ from what their alleles do alone\n",
            s.haplotype_effects, s.haplotype_effects_differ
        ));
    }
    if s.dense_alleles > 0 {
        out.push_str(&format!(
            "  {} records flagged MCCLUSTER\n",
            s.dense_alleles
        ));
    }
    if s.shared_codon_alleles > 0 {
        out.push_str(&format!(
            "  {} {} entries share a residue with another PASS allele; their combined effect depends on phase (--bam or --haplotypes)\n",
            style.info(),
            s.shared_codon_alleles
        ));
    }
    if s.skipped_alleles > 0 {
        out.push_str(&format!(
            "  {} {} alleles inside a CDS were not annotated (multi-base substitutions, indels that cross a segment join, or REF not matching the reference)\n",
            style.warn(),
            s.skipped_alleles
        ));
    }
    for w in &s.warnings {
        out.push_str(&format!("  {} {w}\n", style.warn()));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_malformed_percent_utf8_does_not_panic() {
        assert_eq!(decode("Name=%日"), "Name=%日");
        assert_eq!(decode("a%3Bb%20c"), "a;b c");
    }

    #[test]
    fn annotate_skips_spanning_star_and_strips_prior_annotation_on_rerun() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        // Start with ATG (M), AAA (K), TTT (F), TAA (*). Position 4..6 is AAA -> CAA (Q).
        std::fs::write(&ref_path, ">ctg\nATGAAATTTTAA\n").unwrap();
        let gff_path = dir.join("genes.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg\t.\tgene\t1\t12\t.\t+\t.\tID=g1;Name=G1%日\n\
             ctg\t.\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=g1\n",
        )
        .unwrap();
        let vcf_path = dir.join("in.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=ctg,length=12>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t4\t.\tA\tC,*\t60\tPASS\tDP=50\n",
        )
        .unwrap();
        let out1 = dir.join("ann1.vcf");
        let out2 = dir.join("ann2.vcf");
        let opts = AnnotateOptions {
            cluster_min: 0,
            cluster_window: 100,
            bam: None,
            min_mapq: 20,
            min_baseq: 20,
            exclude_duplicates: true,
            platform: None,
            primers: None,
            codon_table: None,
            phase: false,
            phase_mode: PhaseMode::Haplotype,
            haplotype_effects: None,
            haplotypes: None,
        };
        let sum1 = annotate(&vcf_path, &ref_path, &gff_path, &out1, &opts).unwrap();
        assert_eq!(sum1.skipped_alleles, 0);
        assert_eq!(sum1.entries, 1);

        let body1 = std::fs::read_to_string(&out1).unwrap();
        let rec1 = body1.lines().find(|l| !l.starts_with('#')).unwrap();
        assert!(rec1.contains("MCSQ=1|missense_variant|"), "rec1: {rec1}");
        assert!(!rec1.contains("MCSQ=2|"), "spanning star must not emit MCSQ");

        let sum2 = annotate(&out1, &ref_path, &gff_path, &out2, &opts).unwrap();
        assert_eq!(sum2.entries, 1);
        let body2 = std::fs::read_to_string(&out2).unwrap();
        assert_eq!(
            body2.lines().filter(|l| l.starts_with("##INFO=<ID=MCSQ,")).count(),
            1
        );
        assert_eq!(
            body2.lines().filter(|l| l.starts_with("##INFO=<ID=MCDENS,")).count(),
            1
        );
        assert_eq!(
            body2.lines().filter(|l| l.starts_with("##minorcall_annotation=")).count(),
            1
        );
        let rec2 = body2.lines().find(|l| !l.starts_with('#')).unwrap();
        let info2 = rec2.split('\t').nth(7).unwrap();
        assert_eq!(info2.matches("MCSQ=").count(), 1, "info2: {info2}");
        assert_eq!(info2.matches("MCDENS=").count(), 1, "info2: {info2}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn annotate_ignores_discordant_indel_ref_and_keeps_concordant_first_base_del() {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_ann_ref_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        // Starts with GA (ref bases 0..2), so GA->A at POS=1 is concordant while CA->A is discordant.
        std::fs::write(&ref_path, ">ctg\nGAAATTTTATAG\n").unwrap();
        let gff_path = dir.join("genes.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg\t.\tgene\t1\t12\t.\t+\t.\tID=g1;Name=G1\n\
             ctg\t.\tCDS\t1\t12\t.\t+\t0\tID=c1;Parent=g1\n",
        )
        .unwrap();
        let opts = AnnotateOptions {
            cluster_min: 0,
            cluster_window: 50,
            bam: None,
            min_mapq: 20,
            min_baseq: 20,
            exclude_duplicates: true,
            platform: None,
            primers: None,
            codon_table: None,
            phase: false,
            phase_mode: PhaseMode::Haplotype,
            haplotype_effects: None,
            haplotypes: None,
        };

        // Discordant indels: POS=1 CA>A (right-padded), POS=2 TT>T (left-padded), POS=2 T>TC (ins).
        let bad_vcf = dir.join("bad.vcf");
        std::fs::write(
            &bad_vcf,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=ctg,length=12>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t1\t.\tCA\tA\t60\tPASS\tDP=50\n\
             ctg\t2\t.\tTT\tT\t60\tPASS\tDP=50\n\
             ctg\t2\t.\tT\tTC\t60\tPASS\tDP=50\n",
        )
        .unwrap();
        let bad_out = dir.join("bad_ann.vcf");
        let bad_sum = annotate(&bad_vcf, &ref_path, &gff_path, &bad_out, &opts).unwrap();
        assert_eq!(bad_sum.entries, 0);
        assert_eq!(bad_sum.skipped_alleles, 3);
        let bad_body = std::fs::read_to_string(&bad_out).unwrap();
        assert!(!bad_body.contains("MCSQ="), "unexpected MCSQ in {bad_body}");

        // Concordant first-base right-padded deletion POS=1 GA>A.
        let good_vcf = dir.join("good.vcf");
        std::fs::write(
            &good_vcf,
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=ctg,length=12>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t1\t.\tGA\tA\t60\tPASS\tDP=50\n",
        )
        .unwrap();
        let good_out = dir.join("good_ann.vcf");
        let good_sum = annotate(&good_vcf, &ref_path, &gff_path, &good_out, &opts).unwrap();
        assert_eq!(good_sum.entries, 1);
        let good_body = std::fs::read_to_string(&good_out).unwrap();
        assert!(
            good_body.contains("MCSQ=1|frameshift_variant|") && good_body.contains("|c.1_1del|"),
            "unexpected good_body: {good_body}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn default_opts() -> AnnotateOptions {
        AnnotateOptions {
            cluster_min: 0,
            cluster_window: 50,
            bam: None,
            min_mapq: 20,
            min_baseq: 20,
            exclude_duplicates: true,
            platform: None,
            primers: None,
            codon_table: None,
            phase: false,
            phase_mode: PhaseMode::Haplotype,
            haplotype_effects: None,
            haplotypes: None,
        }
    }

    #[test]
    fn shared_cds_with_comma_separated_parent_annotates_each_transcript() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_shared_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        // 1..6: ATGTTT (t1 start), 7..15: GATGCTTAA (shared: D A * in frame)
        // Position 10 (GAT=D in t1 codon 3, t2 codon 2? Let's make t2 start at pos 4: TTT GATGCTTAA)
        // ctg: 1..3 ATG (M), 4..6 ATG (M), 7..9 GAT (D -> GCT = A at pos 8 A>C), 10..12 TAA (*)
        // For t1: CDS 1..12 -> M M D * => pos 8 A>C is D3A!
        // For t2: CDS 4..12 -> M D *   => pos 8 A>C is D2A!
        std::fs::write(&ref_path, ">ctg\nATGATGGATTAA\n").unwrap();
        let gff_path = dir.join("shared.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg\t.\tgene\t1\t12\t.\t+\t.\tID=g1;Name=G1\n\
             ctg\t.\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g1;protein_id=P1\n\
             ctg\t.\tmRNA\t4\t12\t.\t+\t.\tID=t2;Parent=g1;protein_id=P2\n\
             ctg\t.\tCDS\t1\t6\t.\t+\t0\tID=c1;Parent=t1\n\
             ctg\t.\tCDS\t4\t6\t.\t+\t0\tID=c2;Parent=t2\n\
             ctg\t.\tCDS\t7\t12\t.\t+\t0\tID=c_shared;Parent=t1,t2\n",
        )
        .unwrap();
        let vcf_path = dir.join("in.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=12>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t8\t.\tA\tC\t60\tPASS\t.\n",
        )
        .unwrap();
        let out_vcf = dir.join("out.vcf");
        annotate(&vcf_path, &ref_path, &gff_path, &out_vcf, &default_opts()).unwrap();
        let body = std::fs::read_to_string(&out_vcf).unwrap();
        assert!(body.contains("|G1|P1|+|D3A|"), "missing P1 D3A: {body}");
        assert!(body.contains("|G1|P2|+|D2A|"), "missing P2 D2A: {body}");
        assert!(!body.contains("t1_t2"), "unexpected merged t1_t2: {body}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn partial_cds_ignores_bases_before_phase_and_in_incomplete_terminal_codon() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_part_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        // 8 bases: A | ATG | AAA | T  (phase=1 -> protein MA; base 1 is before phase, base 8 is partial codon)
        std::fs::write(&ref_path, ">ctg\nAATGAAAT\n").unwrap();
        let gff_path = dir.join("partial.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg\t.\tCDS\t1\t8\t.\t+\t1\tID=p1;gene=G\n",
        )
        .unwrap();
        let vcf_path = dir.join("in.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=8>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t1\t.\tA\tC\t60\tPASS\t.\n\
             ctg\t7\t.\tA\tG\t60\tPASS\t.\n\
             ctg\t8\t.\tT\tC\t60\tPASS\t.\n",
        )
        .unwrap();
        let out_vcf = dir.join("out.vcf");
        let sum = annotate(&vcf_path, &ref_path, &gff_path, &out_vcf, &default_opts()).unwrap();
        assert_eq!(sum.entries, 1);
        let body = std::fs::read_to_string(&out_vcf).unwrap();
        let data: Vec<&str> = body.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(!data[0].contains("MCSQ="), "base before phase annotated: {}", data[0]);
        assert!(data[1].contains("|synonymous_variant|") && data[1].contains("|K2=|"), "in-frame codon failed: {}", data[1]);
        assert!(!data[2].contains("MCSQ="), "partial terminal codon annotated: {}", data[2]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn transl_table_2_translates_tga_as_tryptophan() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_tt2_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_path = dir.join("ref.fa");
        // ATG TGG TAA (M W *); mutating TGG -> TGA at pos 6 retains W under transl_table=2.
        std::fs::write(&ref_path, ">ctg\nATGTGGTAA\n").unwrap();
        let gff_path = dir.join("mt.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ctg\t.\tCDS\t1\t9\t.\t+\t0\tID=mt;gene=MT;transl_table=2\n",
        )
        .unwrap();
        let vcf_path = dir.join("in.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=9>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             ctg\t6\t.\tG\tA\t60\tPASS\t.\n",
        )
        .unwrap();
        let out_vcf = dir.join("out.vcf");
        annotate(&vcf_path, &ref_path, &gff_path, &out_vcf, &default_opts()).unwrap();
        let body = std::fs::read_to_string(&out_vcf).unwrap();
        assert!(
            body.contains("|synonymous_variant|") && body.contains("|W2=|"),
            "expected synonymous W2= under transl_table=2: {body}"
        );
        let exported = dir.join("export.gff3");
        write_csq_gff(&ref_path, &gff_path, &exported).unwrap();
        annotate(&vcf_path, &ref_path, &exported, &out_vcf, &default_opts()).unwrap();
        assert!(std::fs::read_to_string(&out_vcf).unwrap().contains("|W2=|"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn complete_start_and_ambiguous_codons() {
        assert_eq!(translate(b"GTGGTG", 0, 11, true), b"MV");
        assert_eq!(translate(b"GTGGTG", 0, 11, false), b"VV");
        let dir =
            std::env::temp_dir().join(format!("minorcall_uncertain_codon_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let gff = dir.join("model.gff");
        std::fs::write(&gff, "##gff-version 3\nx\ts\tmRNA\t1\t9\t.\t+\t.\tID=t%2Cone;Name=real\nx\ts\tCDS\t1\t9\t.\t+\t0\tParent=t%2Cone;transl_table=11\n").unwrap();
        let seq = b"ATGNGATAA";
        let reference = HashMap::from([("x".to_string(), seq.to_vec())]);
        let tx = load_transcripts(&gff, &reference, &mut vec![]).unwrap();
        assert_eq!(tx.len(), 1);
        assert_eq!(tx[0].protein, "real");
        let snv = |pos0, r, a| Allele {
            pos0,
            reference: vec![r],
            alt: vec![a],
        };
        assert_eq!(
            effect_of(&tx[0], &snv(0, b'A', b'G'), seq)
                .unwrap()
                .aa_change,
            "M1="
        );
        assert!(effect_of(&tx[0], &snv(5, b'A', b'G'), seq).is_none());
        std::fs::write(
            &gff,
            "x\ts\tCDS\t-9223372036854775808\t9\t.\t+\t0\tID=bad\n",
        )
        .unwrap();
        assert!(parse_gff(&gff).is_err());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn pass_summaries_only_count_explicit_passing_alts() {
        assert!(passing_alts(".", "G", ".").next().is_none());
        assert!(passing_alts("LOW_DEPTH", "G", "AS_FILTER=PASS")
            .next()
            .is_none());
        assert_eq!(
            passing_alts("PASS", "A,*,G,T", "AF=.;AS_FILTER=LOW_DEPTH,PASS,PASS,.")
                .collect::<Vec<_>>(),
            vec!["G"]
        );
    }

    #[test]
    fn haplotype_effects_without_source_is_rejected_before_creating_vcf() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_heff_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let out_vcf = dir.join("out.vcf");
        let opts = AnnotateOptions {
            haplotype_effects: Some(dir.join("effects.tsv")),
            ..default_opts()
        };
        let err = annotate(
            &dir.join("missing.vcf"),
            &dir.join("missing.fa"),
            &dir.join("missing.gff"),
            &out_vcf,
            &opts,
        )
        .unwrap_err();
        assert!(err.to_string().contains("--haplotype-effects requires"), "{err}");
        assert!(!out_vcf.exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn gff_rejects_invalid_phase_without_panicking() {
        let dir = std::env::temp_dir().join(format!("minorcall_ann_badphase_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ref_path = dir.join("ref.fa");
        std::fs::write(&ref_path, ">ctg\nATGTTTTAA\n").unwrap();
        for bad_phase in ["18446744073709551615", "3", "-1"] {
            let gff_path = dir.join("bad.gff3");
            std::fs::write(
                &gff_path,
                format!("##gff-version 3\nctg\t.\tCDS\t1\t9\t.\t+\t{bad_phase}\tID=c1\n"),
            )
            .unwrap();
            let vcf_path = dir.join("in.vcf");
            std::fs::write(
                &vcf_path,
                "##fileformat=VCFv4.2\n##contig=<ID=ctg,length=9>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            )
            .unwrap();
            let err = annotate(&vcf_path, &ref_path, &gff_path, &dir.join("out.vcf"), &default_opts())
                .unwrap_err();
            assert!(err.to_string().contains("invalid GFF3 phase"), "{err}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
