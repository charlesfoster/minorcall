//! BGZF settings for the BAM passes that read or rewrite a whole file.
//!
//! These passes are sequential record streams, so their cost is dominated by
//! inflating and deflating BGZF blocks. htslib can do that on a thread pool,
//! and a working copy that is deleted after the run does not need strong
//! compression.

use anyhow::{Context, Result};
use rust_htslib::bam::record::Record;
use rust_htslib::bam::{self, CompressionLevel, Header};
use rust_htslib::bam::{Read, Reader, Writer};
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::{mpsc, Arc, Mutex};

/// A read that no count may include: unmapped, secondary, supplementary,
/// failing vendor QC, or (when `exclude_duplicates`) marked duplicate.
#[inline]
pub(crate) fn is_discarded(record: &Record, exclude_duplicates: bool) -> bool {
    record.is_unmapped()
        || record.is_secondary()
        || record.is_supplementary()
        || record.is_quality_check_failed()
        || (exclude_duplicates && record.is_duplicate())
}

/// A read that cannot contribute evidence: discarded, or with a mapping quality
/// that is unavailable (255) or below `min_mapq`.
#[inline]
pub(crate) fn is_unusable(record: &Record, min_mapq: u8, exclude_duplicates: bool) -> bool {
    is_discarded(record, exclude_duplicates) || record.mapq() == 255 || record.mapq() < min_mapq
}

/// Records handed to a worker at a time.
const BATCH: usize = 256;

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

/// Copy every record of `reader` to `writer` after `step` has modified it,
/// preserving order. With `threads > 1`, batches of records are modified on
/// that many workers; each owns the state made by `make_worker`, and
/// `finish` turns it into a result (typically counters) once the input is
/// exhausted. The output does not depend on the thread count.
pub fn rewrite<W, R: Send>(
    reader: &mut Reader,
    writer: &mut Writer,
    threads: usize,
    make_worker: impl Fn() -> Result<W> + Sync,
    step: impl Fn(&mut W, &mut Record) -> Result<()> + Sync,
    finish: impl Fn(W) -> R + Sync,
) -> Result<Vec<R>> {
    if threads <= 1 {
        let mut worker = make_worker()?;
        for record in reader.records() {
            let mut record = record?;
            step(&mut worker, &mut record)?;
            writer.write(&record)?;
        }
        return Ok(vec![finish(worker)]);
    }
    let (job_tx, job_rx) = mpsc::sync_channel::<(usize, Vec<Record>)>(threads);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (out_tx, out_rx) = mpsc::sync_channel::<(usize, Result<Vec<Record>>)>(threads);
    std::thread::scope(|scope| {
        let reading = scope.spawn(move || -> Result<()> {
            let mut batch = Vec::with_capacity(BATCH);
            let mut sequence = 0;
            // A record read by `Reader` holds a non-atomic reference count on
            // the reader's header, so it must not leave this thread. `clone`
            // copies the alignment without that handle.
            let mut scratch = Record::new();
            while let Some(read) = reader.read(&mut scratch) {
                read?;
                batch.push(scratch.clone());
                if batch.len() == BATCH {
                    let full = std::mem::replace(&mut batch, Vec::with_capacity(BATCH));
                    if job_tx.send((sequence, full)).is_err() {
                        return Ok(());
                    }
                    sequence += 1;
                }
            }
            if !batch.is_empty() {
                let _ = job_tx.send((sequence, batch));
            }
            Ok(())
        });
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let jobs = Arc::clone(&job_rx);
                let results = out_tx.clone();
                let (make_worker, step, finish) = (&make_worker, &step, &finish);
                scope.spawn(move || -> Result<R> {
                    let mut worker = make_worker()?;
                    loop {
                        let job = jobs.lock().expect("record job receiver").recv();
                        let Ok((sequence, mut batch)) = job else {
                            return Ok(finish(worker));
                        };
                        let done = batch
                            .iter_mut()
                            .try_for_each(|record| step(&mut worker, record))
                            .map(|()| batch);
                        let failed = done.is_err();
                        if results.send((sequence, done)).is_err() || failed {
                            return Ok(finish(worker));
                        }
                    }
                })
            })
            .collect();
        drop(job_rx);
        drop(out_tx);
        let written = (|| -> Result<()> {
            let mut pending = BTreeMap::new();
            let mut next = 0;
            for (sequence, batch) in out_rx {
                pending.insert(sequence, batch?);
                while let Some(batch) = pending.remove(&next) {
                    for record in &batch {
                        writer.write(record)?;
                    }
                    next += 1;
                }
            }
            Ok(())
        })();
        let read = reading.join().expect("BAM reading thread panicked");
        let mut results = Vec::new();
        let mut first_error = written.err();
        for worker in workers {
            match worker.join().expect("BAM rewriting thread panicked") {
                Ok(result) => results.push(result),
                Err(error) => first_error = first_error.or(Some(error)),
            }
        }
        match (first_error, read) {
            (Some(error), _) | (None, Err(error)) => Err(error),
            (None, Ok(())) => Ok(results),
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};

    fn write_input(path: &Path, n: usize) -> Result<Header> {
        let mut header = Header::new();
        header.push_record(
            HeaderRecord::new(b"HD")
                .push_tag(b"VN", "1.6")
                .push_tag(b"SO", "coordinate"),
        );
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        let mut writer = Writer::from_path(path, &header, bam::Format::Bam)?;
        for i in 0..n {
            let mut r = Record::new();
            r.set(
                format!("read{i}").as_bytes(),
                Some(&CigarString(vec![Cigar::Match(4)])),
                b"ACGT",
                &[30; 4],
            );
            r.set_tid(0);
            r.set_pos((i % 900) as i64);
            writer.write(&r)?;
        }
        Ok(header)
    }

    fn temp_dir() -> Result<std::path::PathBuf> {
        static COUNTER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("minorcall-bamio-{}-{n}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        Ok(dir)
    }

    #[test]
    fn rewrite_keeps_order_and_counts_on_any_thread_count() -> Result<()> {
        let dir = temp_dir()?;
        let input = dir.join("in.bam");
        let header = write_input(&input, 3 * BATCH + 17)?;
        for threads in [1, 2, 5] {
            let output = dir.join(format!("out{threads}.bam"));
            let mut reader = Reader::from_path(&input)?;
            let mut writer = Writer::from_path(&output, &header, bam::Format::Bam)?;
            let counts = rewrite(
                &mut reader,
                &mut writer,
                threads,
                || Ok(0u64),
                |seen, record| {
                    *seen += 1;
                    let name = String::from_utf8(record.qname().to_vec())?;
                    record.push_aux(b"XN", Aux::String(&name))?;
                    Ok(())
                },
                |seen| seen,
            )?;
            drop(writer);
            assert_eq!(counts.iter().sum::<u64>(), (3 * BATCH + 17) as u64);
            let mut back = Reader::from_path(&output)?;
            let mut n = 0;
            for record in back.records() {
                let record = record?;
                let expected = format!("read{n}");
                assert_eq!(record.qname(), expected.as_bytes());
                assert!(matches!(record.aux(b"XN")?, Aux::String(s) if s == expected));
                n += 1;
            }
            assert_eq!(n, 3 * BATCH + 17);
        }
        std::fs::remove_dir_all(dir)?;
        Ok(())
    }

    #[test]
    fn rewrite_reports_a_failing_step_without_hanging() -> Result<()> {
        let dir = temp_dir()?;
        let input = dir.join("in.bam");
        let header = write_input(&input, 6 * BATCH)?;
        let mut reader = Reader::from_path(&input)?;
        let mut writer = Writer::from_path(dir.join("out.bam"), &header, bam::Format::Bam)?;
        let rejected = format!("read{}", 4 * BATCH + 3);
        let result = rewrite(
            &mut reader,
            &mut writer,
            3,
            || Ok(()),
            |_, record| {
                if record.qname() == rejected.as_bytes() {
                    anyhow::bail!("rejected {rejected}");
                }
                Ok(())
            },
            |_| (),
        );
        assert!(result
            .unwrap_err()
            .to_string()
            .contains("rejected read1027"));
        std::fs::remove_dir_all(dir)?;
        Ok(())
    }
}
