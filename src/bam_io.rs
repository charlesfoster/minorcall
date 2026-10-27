//! BGZF settings for the BAM passes that read or rewrite a whole file.
//!
//! These passes are sequential record streams, so their cost is dominated by
//! inflating and deflating BGZF blocks. htslib can do that on a thread pool,
//! and a working copy that is deleted after the run does not need strong
//! compression.

use anyhow::{Context, Result};
use rust_htslib::bam::{self, CompressionLevel, Header};
use rust_htslib::bam::{Read, Reader, Writer};
use std::path::Path;

#[derive(Clone, Copy, Debug)]
pub struct BamIo {
    /// Worker threads for BGZF compression and decompression and for indexing.
    pub threads: usize,
    /// Write with the fastest compression level. Used for temporary files.
    pub fast_compression: bool,
}

impl Default for BamIo {
    fn default() -> Self {
        Self {
            threads: 1,
            fast_compression: false,
        }
    }
}

impl BamIo {
    pub fn reader(&self, path: &Path) -> Result<Reader> {
        let mut reader =
            Reader::from_path(path).with_context(|| format!("opening {}", path.display()))?;
        if self.threads > 1 {
            reader.set_threads(self.threads)?;
        }
        Ok(reader)
    }

    pub fn writer(&self, path: &Path, header: &Header) -> Result<Writer> {
        let mut writer = Writer::from_path(path, header, bam::Format::Bam)
            .with_context(|| format!("creating {}", path.display()))?;
        if self.threads > 1 {
            writer.set_threads(self.threads)?;
        }
        if self.fast_compression {
            writer.set_compression_level(CompressionLevel::Fastest)?;
        }
        Ok(writer)
    }

    pub fn index(&self, path: &Path, kind: bam::index::Type) -> Result<()> {
        bam::index::build(path, None, kind, self.threads.max(1) as u32)
            .with_context(|| format!("indexing {}", path.display()))
    }
}
