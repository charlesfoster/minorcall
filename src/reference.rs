//! Reference FASTA and BED interval handling.

use anyhow::{anyhow, bail, Context, Result};
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

pub(crate) type Reference = HashMap<String, Vec<u8>>;

/// The error for a BAM contig the reference does not have, naming some that it does.
pub(crate) fn missing_contig(id: &str, reference: &Reference) -> anyhow::Error {
    let mut known: Vec<&str> = reference.keys().map(String::as_str).collect();
    known.sort_unstable();
    known.truncate(5);
    anyhow::anyhow!(
        "BAM contig {id} is not in the reference FASTA (which has {}); was the BAM aligned to a different reference?",
        known.join(", ")
    )
}

#[derive(Debug, Default)]
pub(crate) struct Intervals(HashMap<String, Vec<(u64, u64)>>);
impl Intervals {
    pub(crate) fn read(path: &Path, reference: &HashMap<String, Vec<u8>>) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("opening BED {}", path.display()))?;
        let mut result = Self::default();
        let mut total_rows = 0usize;
        let mut matched_rows = 0usize;
        let mut absent_contigs: BTreeSet<String> = BTreeSet::new();
        for (line_no, line) in BufReader::new(f).lines().enumerate() {
            let line = line?;
            let line = line.trim();
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                continue;
            }
            let fields: Vec<_> = line.split_whitespace().collect();
            if fields.len() < 3 {
                bail!(
                    "{}:{}: BED requires at least three columns",
                    path.display(),
                    line_no + 1
                );
            }
            let start: u64 = fields[1].parse().with_context(|| {
                format!("{}:{}: invalid BED start", path.display(), line_no + 1)
            })?;
            let end: u64 = fields[2]
                .parse()
                .with_context(|| format!("{}:{}: invalid BED end", path.display(), line_no + 1))?;
            if start >= end {
                bail!(
                    "{}:{}: BED interval outside contig or empty",
                    path.display(),
                    line_no + 1
                );
            }
            total_rows += 1;
            let Some(seq) = reference.get(fields[0]) else {
                absent_contigs.insert(fields[0].to_owned());
                continue;
            };
            let len = seq.len() as u64;
            if end > len {
                bail!(
                    "{}:{}: BED interval outside contig or empty",
                    path.display(),
                    line_no + 1
                );
            }
            matched_rows += 1;
            result
                .0
                .entry(fields[0].to_owned())
                .or_default()
                .push((start, end));
        }
        if total_rows > 0 && matched_rows == 0 {
            let mut bed_contigs: Vec<&str> = absent_contigs.iter().map(String::as_str).collect();
            bed_contigs.truncate(5);
            let mut known: Vec<&str> = reference.keys().map(String::as_str).collect();
            known.sort_unstable();
            known.truncate(5);
            bail!(
                "{}: none of the BED contigs ({}) are in the reference FASTA (which has {}); check that BED contig names match the reference FASTA",
                path.display(),
                bed_contigs.join(", "),
                known.join(", ")
            );
        }
        for intervals in result.0.values_mut() {
            intervals.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::new();
            for &(start, end) in intervals.iter() {
                if let Some(last) = merged.last_mut() {
                    if start <= last.1 {
                        last.1 = last.1.max(end);
                        continue;
                    }
                }
                merged.push((start, end));
            }
            *intervals = merged;
        }
        Ok(result)
    }
    pub(crate) fn contains(&self, contig: &str, pos: u64) -> bool {
        self.interval(contig, pos).is_some()
    }
    /// The (merged, sorted) intervals of one contig.
    pub(crate) fn of_contig(&self, contig: &str) -> &[(u64, u64)] {
        self.0.get(contig).map_or(&[], Vec::as_slice)
    }
    /// The (merged) interval that holds `pos`.
    pub(crate) fn interval(&self, contig: &str, pos: u64) -> Option<(u64, u64)> {
        interval_in(self.of_contig(contig), pos)
    }
}

/// The interval in a sorted, merged slice that holds `pos`.
pub(crate) fn interval_in(intervals: &[(u64, u64)], pos: u64) -> Option<(u64, u64)> {
    let i = intervals.partition_point(|&(start, _)| start <= pos);
    (i > 0 && pos < intervals[i - 1].1).then(|| intervals[i - 1])
}

/// A VCF contig ID (VCF 4.3 section 1.4.7): `[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*`.
/// GISAID, Influenza and ENA headers carry `/` and `|`.
fn is_valid_contig_id(id: &str) -> bool {
    let any = |b: u8| b.is_ascii_alphanumeric() || b"!#$%&+./:;?@^_|~-".contains(&b);
    let bytes = id.as_bytes();
    !bytes.is_empty() && any(bytes[0]) && bytes[1..].iter().all(|&b| any(b) || b == b'*' || b == b'=')
}

pub(crate) fn read_fasta(path: &Path) -> Result<(Vec<String>, Reference)> {
    let f = File::open(path).with_context(|| format!("opening FASTA {}", path.display()))?;
    let mut order = Vec::new();
    let mut sequences: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current: Option<String> = None;
    for (line_no, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let id = h.split_whitespace().next().unwrap_or("");
            if !is_valid_contig_id(id) {
                bail!(
                    "{}:{}: FASTA contig ID must be letters, digits and !#$%&+./:;?@^_|~- (and * or = after the first character), as VCF requires",
                    path.display(),
                    line_no + 1
                );
            }
            if sequences.contains_key(id) {
                bail!("duplicate FASTA contig {id}");
            }
            order.push(id.to_owned());
            sequences.insert(id.to_owned(), Vec::new());
            current = Some(id.to_owned());
        } else {
            let id = current.as_ref().ok_or_else(|| {
                anyhow!("{}:{}: sequence before header", path.display(), line_no + 1)
            })?;
            let seq = sequences.get_mut(id).expect("current contig exists");
            for b in line.bytes().filter(|b| !b.is_ascii_whitespace()) {
                if !b.is_ascii_alphabetic() {
                    bail!("{}:{}: invalid FASTA base", path.display(), line_no + 1);
                }
                seq.push(b.to_ascii_uppercase());
            }
        }
    }
    if order.is_empty() {
        bail!("empty FASTA");
    }
    Ok((order, sequences))
}

/// Whether `b` is one of the four unambiguous bases, in either case.
pub(crate) fn is_acgt(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// Column of an uppercase base in the A, C, G, T order; anything else is 3.
pub(crate) fn base_index(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_bed(name: &str, body: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "minorcall_ref_{}_{}_{}",
            name,
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("test.bed");
        std::fs::write(&path, body).unwrap();
        path
    }

    #[test]
    fn multi_species_bed_keeps_matching_contigs() {
        let reference = HashMap::from([("NC_002645.1".to_owned(), vec![b'A'; 1000])]);
        let bed = temp_bed(
            "multispecies",
            "NC_002645.1\t10\t40\tP1\nNC_005831.2\t20\t50\tP2\nNC_006577.2\t30\t60\tP3\n",
        );
        let intervals = Intervals::read(&bed, &reference).unwrap();
        assert_eq!(intervals.of_contig("NC_002645.1"), &[(10, 40)]);
        assert!(intervals.of_contig("NC_005831.2").is_empty());
        let _ = std::fs::remove_dir_all(bed.parent().unwrap());
    }

    #[test]
    fn non_empty_bed_with_zero_matching_contigs_errors_clearly() {
        let reference = HashMap::from([("NC_002645.1".to_owned(), vec![b'A'; 1000])]);
        let bed = temp_bed(
            "nomatch",
            "NC_005831.2\t20\t50\tP1\nNC_006577.2\t30\t60\tP2\n",
        );
        let err = Intervals::read(&bed, &reference).unwrap_err().to_string();
        assert!(err.contains("none of the BED contigs"), "{err}");
        assert!(err.contains("NC_005831.2"), "{err}");
        assert!(err.contains("NC_002645.1"), "{err}");
        let _ = std::fs::remove_dir_all(bed.parent().unwrap());
    }

    #[test]
    fn malformed_bed_row_on_absent_contig_still_errors() {
        let reference = HashMap::from([("NC_002645.1".to_owned(), vec![b'A'; 1000])]);
        let bed1 = temp_bed("bad_cols", "OTHER\t10\n");
        assert!(Intervals::read(&bed1, &reference).is_err());
        let _ = std::fs::remove_dir_all(bed1.parent().unwrap());

        let bed2 = temp_bed("bad_coords", "OTHER\t50\t20\nNC_002645.1\t10\t40\n");
        assert!(Intervals::read(&bed2, &reference).is_err());
        let _ = std::fs::remove_dir_all(bed2.parent().unwrap());
    }
}
