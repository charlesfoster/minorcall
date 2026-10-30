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
}

impl VcfSink {
    pub(crate) fn create(path: &Path) -> Result<Self> {
        let name = path.to_string_lossy();
        if path == Path::new("-") {
            return Ok(Self {
                writer: Some(Box::new(BufWriter::new(std::io::stdout()))),
                bcf: None,
            });
        }
        if name.ends_with(".bcf") {
            let (temp, file) = TemporaryVcf::create()?;
            return Ok(Self {
                writer: Some(Box::new(BufWriter::new(file))),
                bcf: Some((temp, path.to_path_buf())),
            });
        }
        if name.ends_with(".gz") || name.ends_with(".bgz") {
            let writer = rust_htslib::bgzf::Writer::from_path(path)
                .with_context(|| format!("creating {}", path.display()))?;
            return Ok(Self {
                writer: Some(Box::new(writer)),
                bcf: None,
            });
        }
        let file = File::create(path).with_context(|| format!("creating {}", path.display()))?;
        Ok(Self {
            writer: Some(Box::new(BufWriter::new(file))),
            bcf: None,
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
        Ok(())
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

/// Opens a plain or BGZF/gzip-compressed text VCF for line reading.
pub(crate) fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    if path.extension().is_some_and(|e| e == "bcf") {
        bail!("annotate reads text VCF (optionally gzipped); convert BCF with `bcftools view`");
    }
    let reader = rust_htslib::bgzf::Reader::from_path(path)
        .with_context(|| format!("opening {}", path.display()))?;
    Ok(Box::new(BufReader::new(reader)))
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
