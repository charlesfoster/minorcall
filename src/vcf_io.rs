//! Output sink shared by the commands that write a VCF: plain text, BGZF or BCF,
//! chosen from the output extension ('-' is plain text on standard output).

use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

pub(crate) struct VcfSink {
    writer: Option<Box<dyn Write>>,
    bcf: Option<(crate::TemporaryVcf, PathBuf)>,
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
            let (temp, file) = crate::TemporaryVcf::create()?;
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
        let file =
            File::create(path).with_context(|| format!("creating {}", path.display()))?;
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
            crate::convert_vcf_to_bcf(&temp.0, &output)?;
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
