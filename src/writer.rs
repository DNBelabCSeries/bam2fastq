//! writer.rs — FASTQ output writing
//!
//! Contains `GenWriter` (gzip or raw output), `FastqWriter` (per-lane file management),
//! and `FastqManager` (dispatches writes to the appropriate writer by read-group).

use crate::formatter::{FormatBamRecords, FqRecord, Rg};
use anyhow::{anyhow, Error};
use gzp::{
    deflate::Gzip,
    par::compress::{ParCompress, ParCompressBuilder},
    syncz::{SyncZ, SyncZBuilder},
    SyncWriter, ZWriter,
};
use std::collections::HashMap;
use std::fs::{create_dir_all, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Current available system memory, in bytes (used to size the working budget).
pub fn get_memory() -> usize {
    get_available_memory()
}

#[cfg(test)]
mod tests {
    use super::*;
    struct ZeroWriter;
    impl Write for ZeroWriter {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Ok(0)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    struct PartialWriter(Vec<u8>);
    impl Write for PartialWriter {
        fn write(&mut self, input: &[u8]) -> std::io::Result<usize> {
            let size = input.len().min(2);
            self.0.extend_from_slice(&input[..size]);
            Ok(size)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    #[test]
    fn zero_and_partial_writes_are_handled() {
        let rec = FqRecord {
            head: b"read/1".to_vec(),
            seq: b"ACGT".to_vec(),
            qual: b"IIII".to_vec(),
        };
        assert!(FastqWriter::write_rec(&mut ZeroWriter, &rec).is_err());
        let mut writer = PartialWriter(Vec::new());
        FastqWriter::write_rec(&mut writer, &rec).unwrap();
        assert_eq!(writer.0, b"@read/1\nACGT\n+\nIIII\n");
    }
    #[test]
    fn raw_finish_reports_io_errors() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut writer = GenWriter::Raw(BufWriter::new(File::open(file.path()).unwrap()));
        writer.write_all(b"data").unwrap();
        assert!(writer.finish().is_err());
    }
    #[test]
    fn macos_memory_uses_real_page_size_and_all_available_page_classes() {
        assert_eq!(memory_from_vm_stat("Mach Virtual Memory Statistics: (page size of 16384 bytes)\nPages free: 10.\nPages inactive: 20.\nPages speculative: 3.\n"), 33 * 16384);
    }
}

#[cfg(target_os = "macos")]
fn get_available_memory() -> usize {
    use std::process::Command;
    if let Ok(output) = Command::new("vm_stat").output() {
        if output.status.success() {
            return memory_from_vm_stat(&String::from_utf8_lossy(&output.stdout));
        }
    }
    1024 * 1024 * 1024
}

#[cfg(any(target_os = "macos", test))]
fn memory_from_vm_stat(stdout: &str) -> usize {
    let page_size = stdout
        .lines()
        .next()
        .and_then(|line| line.split("page size of ").nth(1))
        .and_then(|value| value.split_whitespace().next())
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(4096);
    let pages: usize = stdout
        .lines()
        .filter(|line| {
            line.starts_with("Pages free:")
                || line.starts_with("Pages inactive:")
                || line.starts_with("Pages speculative:")
        })
        .filter_map(|line| {
            line.split_once(':')
                .and_then(|(_, count)| count.trim().trim_end_matches('.').parse::<usize>().ok())
        })
        .sum();
    if pages > 0 {
        pages.saturating_mul(page_size)
    } else {
        1024 * 1024 * 1024
    }
}

#[cfg(target_os = "linux")]
fn get_available_memory() -> usize {
    use std::fs;
    let meminfo = fs::read_to_string("/proc/meminfo").unwrap_or_default();
    for line in meminfo.lines() {
        if line.starts_with("MemAvailable:") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() > 1 {
                let kb: usize = parts[1].parse().unwrap_or(0);
                return kb * 1024;
            }
        }
    }
    1024 * 1024 * 1024
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
fn get_available_memory() -> usize {
    1024 * 1024 * 1024
}

// ─── GenWriter ────────────────────────────────────────────────────────────

/// Output writer that is either parallel-gzip compressed or raw uncompressed.
///
/// The `Gz` variant wraps a `BufWriter<ParCompress<Gzip>>`:
///   1MB BufWriter → ParCompress (N parallel 64KB blocks) → output file
///
/// Raw output uses a BufWriter directly; the pipeline already owns a write thread.
pub enum GenWriter {
    Gz(BufWriter<ParCompress<Gzip>>),
    SyncGz(BufWriter<SyncZ<<Gzip as SyncWriter<BufWriter<File>>>::OutputWriter>>),
    Raw(BufWriter<File>),
}

impl Write for GenWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            GenWriter::Gz(bw) => bw.write(buf),
            GenWriter::SyncGz(bw) => bw.write(buf),
            GenWriter::Raw(w) => w.write(buf),
        }
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        match self {
            GenWriter::Gz(bw) => bw.write_vectored(bufs),
            GenWriter::SyncGz(bw) => bw.write_vectored(bufs),
            GenWriter::Raw(w) => w.write_vectored(bufs),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            GenWriter::Gz(bw) => bw.flush(),
            GenWriter::SyncGz(bw) => bw.flush(),
            GenWriter::Raw(w) => w.flush(),
        }
    }
}

impl GenWriter {
    fn finish(self) -> Result<(), Error> {
        match self {
            Self::Raw(mut writer) => writer.flush()?,
            Self::Gz(mut writer) => {
                writer.flush()?;
                writer.get_mut().finish()?;
            }
            Self::SyncGz(mut writer) => {
                writer.flush()?;
                writer.get_mut().finish()?;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct OutputSettings {
    buffer_bytes: usize,
    compression_threads: usize,
}

/// Alias for `GenWriter` used at call sites.
pub type Bgw = GenWriter;

// ─── FastqManager ─────────────────────────────────────────────────────────

/// Manages a collection of `FastqWriter` instances, one per read-group.
/// Dispatches `write()` calls to the correct writer based on the `Rg` tag.
pub struct FastqManager {
    pub writers: HashMap<Rg, FastqWriter>,
    pub out_dir: PathBuf,
    pub memory_budget: usize,
}

impl FastqManager {
    pub fn new(
        out_dir: &Path,
        formatter: FormatBamRecords,
        _sample_name: String,
        reads_per_fastq: Option<usize>,
        no_compress: bool,
        memory_budget: usize,
        compression_budget: usize,
    ) -> Self {
        let formatter = Arc::new(formatter);
        let unique: std::collections::HashSet<_> = formatter.rg_spec.values().cloned().collect();
        let streams = unique.len().max(1)
            * (2 + usize::from(!formatter.i1_spec.is_empty())
                + usize::from(!formatter.i2_spec.is_empty()));
        let settings = OutputSettings {
            buffer_bytes: (memory_budget / 16 / streams).clamp(4 * 1024, 1024 * 1024),
            compression_threads: compression_budget / streams,
        };
        let mut sample_def_paths: HashMap<String, PathBuf> = HashMap::new();
        let mut writers = HashMap::new();

        for (_sample, lane) in unique {
            let sample = _sample.clone();
            let path = sample_def_paths
                .entry(sample)
                .or_insert_with(|| out_dir.join(&_sample));

            let writer = FastqWriter::new(
                path,
                Arc::clone(&formatter),
                "bam2fastq".to_string(),
                lane,
                reads_per_fastq,
                no_compress,
                settings,
            );
            writers.insert((_sample.clone(), lane), writer);
        }

        FastqManager {
            writers,
            out_dir: out_dir.to_path_buf(),
            memory_budget,
        }
    }

    /// Write a read pair directly to the appropriate `FastqWriter`.
    pub fn write(
        &mut self,
        rg: &Option<Rg>,
        r1: &FqRecord,
        r2: &FqRecord,
        i1: &Option<FqRecord>,
        i2: &Option<FqRecord>,
    ) -> Result<(), Error> {
        let writer = match rg {
            Some(rg) => self
                .writers
                .get_mut(rg)
                .ok_or_else(|| anyhow!("Unknown output read group {:?}", rg))?,
            None if self.writers.len() == 1 => self
                .writers
                .values_mut()
                .next()
                .ok_or_else(|| anyhow!("No output writer"))?,
            None => {
                return Err(anyhow!(
                    "Cannot choose output for missing RG when multiple read groups are present"
                ))
            }
        };
        writer.write(r1, r2, i1, i2)
    }

    pub fn finish(&mut self) -> Result<(), Error> {
        let mut failure = None;
        for writer in self.writers.values_mut() {
            if let Err(error) = writer.close_current_writers() {
                if failure.is_none() {
                    failure = Some(error);
                }
            }
        }
        if let Some(error) = failure {
            Err(error)
        } else {
            Ok(())
        }
    }

    pub fn total_written(&self) -> usize {
        self.writers.values().map(|w| w.total_written).sum()
    }

    pub fn paths(&self) -> Vec<(PathBuf, PathBuf, Option<PathBuf>, Option<PathBuf>)> {
        self.writers
            .values()
            .flat_map(|w| w.path_sets.clone())
            .collect()
    }
}

// ─── FastqWriter ──────────────────────────────────────────────────────────

/// Manages the actual file handles for one read-group's FASTQ output.
/// Supports optional chunking via `reads_per_fastq`.
pub struct FastqWriter {
    formatter: Arc<FormatBamRecords>,
    out_dir: PathBuf,
    sample_name: String,
    lane: u32,

    pub r1: Option<Bgw>,
    pub r2: Option<Bgw>,
    pub i1: Option<Bgw>,
    pub i2: Option<Bgw>,

    chunk_written: usize,
    pub total_written: usize,
    n_chunks: usize,
    reads_per_fastq: Option<usize>,
    pub path_sets: Vec<(PathBuf, PathBuf, Option<PathBuf>, Option<PathBuf>)>,
    no_compress: bool,
    settings: OutputSettings,
}

impl FastqWriter {
    fn new(
        out_dir: &Path,
        formatter: Arc<FormatBamRecords>,
        sample_name: String,
        lane: u32,
        reads_per_fastq: Option<usize>,
        no_compress: bool,
        settings: OutputSettings,
    ) -> Self {
        Self {
            formatter,
            out_dir: out_dir.to_path_buf(),
            sample_name,
            lane,
            r1: None,
            r2: None,
            i1: None,
            i2: None,
            chunk_written: 0,
            total_written: 0,
            n_chunks: 0,
            reads_per_fastq,
            path_sets: vec![],
            no_compress,
            settings,
        }
    }

    fn get_paths(
        out_dir: &Path,
        sample_name: &str,
        lane: u32,
        n_files: usize,
        formatter: &FormatBamRecords,
        no_compress: bool,
    ) -> (PathBuf, PathBuf, Option<PathBuf>, Option<PathBuf>) {
        let ext = if no_compress { "fastq" } else { "fastq.gz" };
        let mk = |suffix: &str| {
            out_dir.join(format!(
                "{}_L{:02}_{:01}_{}.{}",
                sample_name,
                lane,
                n_files + 1,
                suffix,
                ext
            ))
        };

        if let Some(ref names) = formatter.rename {
            (
                mk(&names[0]),
                mk(&names[1]),
                if !formatter.i1_spec.is_empty() {
                    Some(mk(&names[2]))
                } else {
                    None
                },
                if !formatter.i2_spec.is_empty() {
                    Some(mk(&names[3]))
                } else {
                    None
                },
            )
        } else {
            let mk_default = |suffix: &str| {
                out_dir.join(format!(
                    "{}_L{:02}_{:01}_{}.{}",
                    sample_name,
                    lane,
                    n_files + 1,
                    suffix,
                    ext
                ))
            };
            (
                mk_default("1"),
                mk_default("2"),
                if !formatter.i1_spec.is_empty() {
                    Some(mk_default("I1"))
                } else {
                    None
                },
                if !formatter.i2_spec.is_empty() {
                    Some(mk_default("I2"))
                } else {
                    None
                },
            )
        }
    }

    /// Write a FASTQ record using `write_vectored` for maximum IO throughput.
    /// Falls back to `write_all` on partial writes (rare with BufWriter backing).
    pub fn write_rec<W: Write>(w: &mut W, rec: &FqRecord) -> Result<(), Error> {
        use std::io::IoSlice;
        let mut slices: [IoSlice<'_>; 7] = [
            IoSlice::new(b"@"),
            IoSlice::new(&rec.head),
            IoSlice::new(b"\n"),
            IoSlice::new(&rec.seq),
            IoSlice::new(b"\n+\n"),
            IoSlice::new(&rec.qual),
            IoSlice::new(b"\n"),
        ];
        let mut bufs = &mut slices[..];
        while !bufs.is_empty() {
            let n = w.write_vectored(bufs)?;
            if n == 0 {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::WriteZero,
                    "FASTQ writer returned zero bytes",
                )
                .into());
            }
            let mut remaining = n;
            while remaining > 0 && !bufs.is_empty() {
                if remaining >= bufs[0].len() {
                    remaining -= bufs[0].len();
                    bufs = &mut bufs[1..];
                } else {
                    let offset = remaining;
                    w.write_all(&bufs[0][offset..])?;
                    bufs = &mut bufs[1..];
                    remaining = 0;
                }
            }
        }
        Ok(())
    }

    pub fn try_write_rec(w: &mut Option<Bgw>, rec: &Option<FqRecord>) -> Result<(), Error> {
        if let Some(ref mut w) = w {
            if let Some(r) = rec {
                FastqWriter::write_rec(w, r)?;
            } else {
                return Err(anyhow!("No record to write"));
            }
        }
        Ok(())
    }

    pub fn try_write_recs(w: &mut Option<Bgw>, rec: &FqRecord) -> Result<(), Error> {
        if let Some(ref mut w) = w {
            FastqWriter::write_rec(w, rec)?;
        }
        Ok(())
    }

    pub fn write(
        &mut self,
        r1: &FqRecord,
        r2: &FqRecord,
        i1: &Option<FqRecord>,
        i2: &Option<FqRecord>,
    ) -> Result<(), Error> {
        if self.reads_per_fastq == Some(0) {
            return Err(anyhow!("FASTQ chunk size must be positive"));
        }
        if self.r1.is_none() || self.reads_per_fastq == Some(self.chunk_written) {
            create_dir_all(&self.out_dir)?;
            self.cycle_writers()?;
        }

        FastqWriter::try_write_recs(&mut self.r1, r1)?;
        FastqWriter::try_write_recs(&mut self.r2, r2)?;
        FastqWriter::try_write_rec(&mut self.i1, i1)?;
        FastqWriter::try_write_rec(&mut self.i2, i2)?;

        self.chunk_written += 1;
        self.total_written += 1;

        Ok(())
    }

    fn cycle_writers(&mut self) -> Result<(), Error> {
        self.close_current_writers()?;
        let paths = Self::get_paths(
            &self.out_dir,
            &self.sample_name,
            self.lane,
            self.n_chunks,
            &self.formatter,
            self.no_compress,
        );
        self.r1 = Some(Self::open_writer(
            &paths.0,
            self.no_compress,
            self.settings,
        )?);
        self.r2 = Some(Self::open_writer(
            &paths.1,
            self.no_compress,
            self.settings,
        )?);
        self.i1 = paths
            .2
            .as_ref()
            .map(|p| Self::open_writer(p, self.no_compress, self.settings))
            .transpose()?;
        self.i2 = paths
            .3
            .as_ref()
            .map(|p| Self::open_writer(p, self.no_compress, self.settings))
            .transpose()?;
        self.n_chunks += 1;
        self.chunk_written = 0;
        self.path_sets.push(paths);
        Ok(())
    }

    pub fn close_current_writers(&mut self) -> Result<(), Error> {
        let mut failure = None;
        for writer in [
            self.r1.take(),
            self.r2.take(),
            self.i1.take(),
            self.i2.take(),
        ]
        .into_iter()
        .flatten()
        {
            if let Err(error) = writer.finish() {
                if failure.is_none() {
                    failure = Some(error);
                }
            }
        }
        if let Some(error) = failure {
            Err(error)
        } else {
            Ok(())
        }
    }

    fn open_writer<P: AsRef<Path>>(
        path: P,
        no_compress: bool,
        settings: OutputSettings,
    ) -> Result<GenWriter, Error> {
        let file = File::create(path)?;
        let buffered = BufWriter::with_capacity(settings.buffer_bytes, file);
        Ok(if no_compress {
            GenWriter::Raw(buffered)
        } else if settings.compression_threads == 0 {
            GenWriter::SyncGz(BufWriter::with_capacity(
                settings.buffer_bytes,
                SyncZBuilder::<Gzip, _>::new().from_writer(buffered),
            ))
        } else {
            let gz = ParCompressBuilder::<Gzip>::new()
                .num_threads(settings.compression_threads)?
                .from_writer(buffered);
            GenWriter::Gz(BufWriter::with_capacity(settings.buffer_bytes, gz))
        })
    }
}
