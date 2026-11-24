//! Reference FASTA and BED interval handling.

use anyhow::{anyhow, bail, Context, Result};
use std::collections::HashMap;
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

#[derive(Default)]
pub(crate) struct Intervals(HashMap<String, Vec<(u64, u64)>>);
impl Intervals {
    pub(crate) fn read(path: &Path, reference: &HashMap<String, Vec<u8>>) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("opening BED {}", path.display()))?;
        let mut result = Self::default();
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
            let len = reference
                .get(fields[0])
                .ok_or_else(|| {
                    anyhow!(
                        "{}:{}: BED contig {} absent from FASTA",
                        path.display(),
                        line_no + 1,
                        fields[0]
                    )
                })?
                .len() as u64;
            let start: u64 = fields[1].parse().with_context(|| {
                format!("{}:{}: invalid BED start", path.display(), line_no + 1)
            })?;
            let end: u64 = fields[2]
                .parse()
                .with_context(|| format!("{}:{}: invalid BED end", path.display(), line_no + 1))?;
            if start >= end || end > len {
                bail!(
                    "{}:{}: BED interval outside contig or empty",
                    path.display(),
                    line_no + 1
                );
            }
            result
                .0
                .entry(fields[0].to_owned())
                .or_default()
                .push((start, end));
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

pub(crate) fn read_fasta(path: &Path) -> Result<(Vec<String>, Reference)> {
    let f = File::open(path).with_context(|| format!("opening FASTA {}", path.display()))?;
    let mut order = Vec::new();
    let mut sequences: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current: Option<String> = None;
    for (line_no, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let id = h.split_whitespace().next().unwrap_or("");
            if id.is_empty()
                || !id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
            {
                bail!(
                    "{}:{}: FASTA contig ID must contain only ASCII letters, digits, underscore, dot, or hyphen",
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
