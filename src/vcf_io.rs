//! Output sink shared by the commands that write a VCF: plain text, BGZF or BCF,
//! chosen from the output extension ('-' is plain text on standard output).

use anyhow::{bail, Context, Result};
use rust_htslib::{bcf, bcf::Read};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub(crate) struct VcfSink {
    writer: Option<Box<dyn Write>>,
    bcf: Option<(TemporaryVcf, PathBuf)>,
    /// The output file already created, to remove if the run ends before `finish`.
    partial: Option<PathBuf>,
}

impl VcfSink {
    pub(crate) fn create(path: &Path) -> Result<Self> {
        let name = path.to_string_lossy();
        if path == Path::new("-") {
            return Ok(Self {
                writer: Some(Box::new(BufWriter::new(std::io::stdout()))),
                bcf: None,
                partial: None,
            });
        }
        if name.ends_with(".bcf") {
            let (temp, file) = TemporaryVcf::create()?;
            return Ok(Self {
                writer: Some(Box::new(BufWriter::new(file))),
                bcf: Some((temp, path.to_path_buf())),
                partial: None,
            });
        }
        if name.ends_with(".gz") || name.ends_with(".bgz") {
            let writer = rust_htslib::bgzf::Writer::from_path(path)
                .with_context(|| format!("creating {}", path.display()))?;
            return Ok(Self {
                writer: Some(Box::new(writer)),
                bcf: None,
                partial: Some(path.to_path_buf()),
            });
        }
        let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        Ok(Self {
            writer: Some(Box::new(BufWriter::new(file))),
            bcf: None,
            partial: Some(path.to_path_buf()),
        })
    }

    /// Flushes and closes the output, converting to BCF when that was requested.
    pub(crate) fn finish(mut self) -> Result<()> {
        if let Some(mut w) = self.writer.take() {
            w.flush()?;
        }
        if let Some((temp, output)) = self.bcf.take() {
            convert_vcf_to_bcf(&temp.0, &output)?;
        }
        self.partial = None;
        Ok(())
    }
}

impl Drop for VcfSink {
    /// A run that fails before `finish` leaves no truncated VCF behind.
    fn drop(&mut self) {
        if let Some(path) = self.partial.take() {
            drop(self.writer.take());
            let _ = std::fs::remove_file(path);
        }
    }
}

impl Write for VcfSink {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.writer.as_mut().expect("sink open").write(buf)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.writer.as_mut().expect("sink open").flush()
    }
}

pub(crate) struct TemporaryVcf(pub(crate) PathBuf);

impl TemporaryVcf {
    pub(crate) fn create() -> Result<(Self, File)> {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .context("system clock before UNIX epoch")?
            .as_nanos();
        for attempt in 0..100u32 {
            let path = std::env::temp_dir().join(format!(
                "minorcall-{}-{now}-{attempt}.vcf",
                std::process::id()
            ));
            match OpenOptions::new().write(true).create_new(true).open(&path) {
                Ok(file) => return Ok((Self(path), file)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e).context("creating temporary VCF for BCF output"),
            }
        }
        bail!("could not allocate a unique temporary VCF path");
    }
}

impl Drop for TemporaryVcf {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

pub(crate) fn convert_vcf_to_bcf(plain: &Path, output: &Path) -> Result<()> {
    let mut reader = bcf::Reader::from_path(plain).context("reading temporary VCF")?;
    let header = bcf::Header::from_template(reader.header());
    let mut writer = if output == Path::new("-") {
        bcf::Writer::from_stdout(&header, false, bcf::Format::Bcf)
    } else {
        bcf::Writer::from_path(output, &header, false, bcf::Format::Bcf)
    }
    .context("opening BCF output")?;
    for record in reader.records() {
        let record = record.context("parsing generated VCF record for BCF")?;
        writer.write(&record).context("writing BCF record")?;
    }
    Ok(())
}

/// The lines of a plain or BGZF/gzip-compressed text VCF, or of a BCF written out as text by
/// htslib (numbers then follow htslib's formatting, which is exact for what a BCF stores).
pub(crate) fn text_lines(path: &Path) -> Result<Vec<String>> {
    let is_bcf = path.extension().is_some_and(|e| e == "bcf");
    let converted = if is_bcf {
        Some(bcf_as_vcf(path)?)
    } else {
        None
    };
    let source = converted
        .as_ref()
        .map_or(path, |(temp, _)| temp.0.as_path());
    let reader = rust_htslib::bgzf::Reader::from_path(source)
        .with_context(|| format!("opening {}", source.display()))?;
    BufReader::new(reader)
        .lines()
        .map(|l| l.map_err(Into::into))
        .collect()
}

/// Writes a BCF to a temporary plain VCF.
fn bcf_as_vcf(path: &Path) -> Result<(TemporaryVcf, File)> {
    let (temp, file) = TemporaryVcf::create()?;
    let mut reader =
        bcf::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
    let header = bcf::Header::from_template(reader.header());
    {
        let mut writer = bcf::Writer::from_path(&temp.0, &header, true, bcf::Format::Vcf)
            .context("writing the BCF as text")?;
        for record in reader.records() {
            writer.write(&record.context("reading the BCF")?)?;
        }
    }
    Ok((temp, file))
}

/// Opens a VCF or BCF for record reading.
pub(crate) fn open_reader(path: &Path) -> Result<bcf::Reader> {
    bcf::Reader::from_path(path).with_context(|| format!("opening {}", path.display()))
}

/// Contig name of a record, `None` for a record with no contig.
pub(crate) fn contig_of(record: &bcf::Record) -> Result<Option<String>> {
    let Some(rid) = record.rid() else {
        return Ok(None);
    };
    Ok(Some(
        String::from_utf8_lossy(record.header().rid2name(rid)?).into_owned(),
    ))
}

/// Whether `FILTER` is explicitly `PASS` (not `.` and no filter tags).
pub(crate) fn is_explicit_pass(record: &bcf::Record) -> bool {
    let mut filters = record.filters();
    matches!(
        (filters.next(), filters.next()),
        (Some(id), None) if record.header().id_to_name(id) == b"PASS"
    )
}

/// Per-alternate `INFO/AS_FILTER` tags split across comma-separated values.
pub(crate) fn as_filters(record: &mut bcf::Record) -> Option<Vec<Vec<u8>>> {
    record.info(b"AS_FILTER").string().ok().flatten().map(|v| {
        v.iter()
            .flat_map(|s| s.split(|&b| b == b','))
            .map(|s| s.to_vec())
            .collect()
    })
}
