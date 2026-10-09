//! main.rs — Entry point and orchestration for bam2fastq
//!
//! This binary converts C4 RNA and c4_oligo BAM files to FASTQ format.
//! The heavy logic lives in the submodules below:
//!   - `formatter` — BAM record → FqRecord conversion
//!   - `writer`    — FASTQ file management (GenWriter, FastqManager)
//!   - `processing`— end-to-end pipelines (single-ended, double-ended)

mod bx_index;
mod detection;
mod formatter;
mod locus;
mod processing;
mod rpcache;
mod writer;

use anyhow::{anyhow, Context, Error};
use bx_index::BxListIter;
use clap::{Parser, ValueEnum};
use formatter::{FormatBamRecords, OutPaths};
use processing::{proc_double_ended, proc_single_ended};
use rust_htslib::bam::{self, Read};
use std::{backtrace, panic, path::Path, str::FromStr};
use writer::FastqManager;

// ─── CLI arguments ────────────────────────────────────────────────────────

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum LibraryType {
    Auto,
    #[value(name = "cDNA")]
    Cdna,
    Oligo,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum OligoLayout {
    Auto,
    C4,
    C6,
}

#[derive(Parser, Debug, Clone)]
#[command(
    author,
    version,
    about = "BAM to FASTQ Converter for cDNA and oligo data",
    long_about = None
)]
pub struct Args {
    /// Input BAM file path
    #[arg(value_name = "BAM", help = "Path to the input BAM file")]
    bam: String,

    /// Output directory for FASTQ files
    #[arg(
        value_name = "OUTPUT",
        help = "Directory where FASTQ files will be written"
    )]
    outputpath: String,

    /// BAM library format; auto checks c4_oligo program metadata and oligo tags.
    #[arg(long, value_enum, ignore_case = true, default_value_t = LibraryType::Auto)]
    library_type: LibraryType,

    /// Oligo layout (default: auto): c4 barcode only or c6 barcode plus R1 UMI.
    #[arg(long, value_enum, default_value = "auto")]
    oligo_layout: Option<OligoLayout>,

    /// Number of CPU threads to use
    #[arg(
        short = 't',
        long,
        value_name = "THREADS",
        default_value_t = num_cpus::get(),
        help = "Number of CPU threads for parallel processing (default: all available cores)"
    )]
    threads: usize,

    /// Process specific genomic region
    #[arg(
        short = 'r',
        long,
        value_name = "REGION",
        help = "Process a zero-based, half-open genomic region (format: chr1:1000-2000)"
    )]
    locus: Option<String>,

    /// BX list; requires a BX-sorted BAM and .bam.bxi index
    #[arg(long)]
    bx_list: Option<String>,

    /// Number of reads per FASTQ file
    #[arg(
        short = 'n',
        long,
        value_name = "READS",
        help = "Maximum number of reads per FASTQ file. All reads go to a single file if not specified."
    )]
    reads_per_fastq: Option<usize>,

    /// Working-memory target in MB (default: half the available system memory)
    #[arg(
        long,
        value_name = "MEMORY",
        help = "Working-memory target in MB for caches, queues and output buffers; not a hard RSS limit."
    )]
    max_memory: Option<usize>,

    /// Show detailed error traceback
    #[arg(long)]
    traceback: bool,

    /// Relaxed mode: skip unpaired reads instead of erroring
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, require_equals = true, default_missing_value = "true", default_value_t = true)]
    relaxed: bool,

    /// Automatically detect paired-end status from BAM flags
    #[arg(long, action = clap::ArgAction::Set, num_args = 0..=1, require_equals = true, default_missing_value = "true", default_value_t = true)]
    auto_detect: bool,

    /// Disable gzip compression for output FASTQ files
    #[arg(long, help = "Disable gzip compression for output FASTQ files")]
    no_compress: bool,
}

// ─── Panic handler ────────────────────────────────────────────────────────

fn set_panic_handler() {
    panic::set_hook(Box::new(move |info| {
        let backtrace = backtrace::Backtrace::capture();
        let msg = match info.payload().downcast_ref::<&'static str>() {
            Some(s) => *s,
            None => match info.payload().downcast_ref::<String>() {
                Some(s) => &**s,
                None => "Box<Any>",
            },
        };
        let msg = match info.location() {
            Some(loc) => format!(
                "bam2fastq failed unexpectedly: '{}' at {}:{}\nBacktrace:\n{:?}",
                msg,
                loc.file(),
                loc.line(),
                backtrace
            ),
            None => format!(
                "bam2fastq failed unexpectedly: '{}'\nBacktrace:\n{:?}",
                msg, backtrace
            ),
        };
        println!("{}", msg);
    }))
}

// ─── Public entry points ──────────────────────────────────────────────────

fn validate_format_options(args: &Args) -> Result<(), Error> {
    if args.locus.is_some() && args.bx_list.is_some() {
        return Err(anyhow!("--locus and --bx-list cannot be combined"));
    }
    if args
        .oligo_layout
        .is_some_and(|layout| layout != OligoLayout::Auto)
        && args.library_type == LibraryType::Cdna
    {
        return Err(anyhow!("--oligo-layout requires --library-type oligo"));
    }
    if args.library_type == LibraryType::Oligo {
        if args.locus.is_some() {
            return Err(anyhow!(
                "--locus is unavailable for unmapped c4_oligo BAM files"
            ));
        }
        if args.bx_list.is_some() {
            return Err(anyhow!("--bx-list is unavailable for c4_oligo BAM files"));
        }
    }
    Ok(())
}

/// Open once for whole-file conversion. Region filtering uses a separate indexed reader.
pub fn go(mut args: Args, cache_size: Option<usize>) -> Result<Vec<OutPaths>, Error> {
    validate_format_options(&args)?;
    if args.threads == 0 || args.max_memory == Some(0) || args.reads_per_fastq == Some(0) {
        return Err(anyhow!(
            "--threads, --max-memory and --reads-per-fastq must be positive"
        ));
    }
    let mut reader = bam::Reader::from_path(&args.bam).context("Error opening BAM file")?;
    reader.set_threads((args.threads / 4).max(1))?;
    let detected = detection::prepare(&mut args, &mut reader)?;
    validate_format_options(&args)?;
    let memory_budget = match args.max_memory {
        Some(mb) => mb
            .checked_mul(1024 * 1024)
            .ok_or_else(|| anyhow!("--max-memory is too large"))?,
        None => (writer::get_memory() / 2).max(1024 * 1024),
    };
    let cache_size = cache_size.unwrap_or((memory_budget / 4 / 1024).clamp(128, 2_000_000));
    if let Some(ref region) = args.locus {
        drop(reader);
        let loc = locus::Locus::from_str(region).context("Invalid locus argument")?;
        let mut indexed = bam::IndexedReader::from_path(&args.bam)
            .context("The BAM file must be indexed when using --locus")?;
        indexed.set_threads((args.threads / 4).max(1))?;
        let tid = indexed
            .header()
            .tid(loc.chrom.as_bytes())
            .ok_or_else(|| anyhow!("Requested chromosome not present: {}", loc.chrom))?;
        indexed.fetch((tid, loc.start, loc.end))?;
        run_prepared(
            args,
            cache_size,
            memory_budget,
            indexed,
            detection::DetectedInput {
                records: Vec::new(),
                paired: detected.paired,
            },
        )
    } else {
        run_prepared(args, cache_size, memory_budget, reader, detected)
    }
}

/// Repeated calls get independent Rayon pools and replay their detection sample.
pub fn inner<R: bam::Read + Send>(
    mut args: Args,
    cache_size: usize,
    mut bam: R,
) -> Result<Vec<OutPaths>, Error> {
    validate_format_options(&args)?;
    if args.threads == 0 || args.max_memory == Some(0) || args.reads_per_fastq == Some(0) {
        return Err(anyhow!(
            "--threads, --max-memory and --reads-per-fastq must be positive"
        ));
    }
    bam.set_threads((args.threads / 4).max(1))?;
    let detected = detection::prepare(&mut args, &mut bam)?;
    validate_format_options(&args)?;
    let memory_budget = match args.max_memory {
        Some(mb) => mb
            .checked_mul(1024 * 1024)
            .ok_or_else(|| anyhow!("--max-memory is too large"))?,
        None => (writer::get_memory() / 2).max(1024 * 1024),
    };
    run_prepared(args, cache_size, memory_budget, bam, detected)
}

fn run_prepared<R: bam::Read + Send>(
    args: Args,
    cache_size: usize,
    memory_budget: usize,
    mut bam: R,
    detected: detection::DetectedInput,
) -> Result<Vec<OutPaths>, Error> {
    let formatter = match args.library_type {
        LibraryType::Oligo => match args.oligo_layout {
            Some(OligoLayout::C4) => FormatBamRecords::oligohead(&bam),
            Some(OligoLayout::C6) => FormatBamRecords::oligo_c6head(&bam),
            None | Some(OligoLayout::Auto) => {
                return Err(anyhow!("Oligo layout must be resolved before processing"))
            }
        },
        LibraryType::Cdna => {
            println!(
                "Detected cDNA {} data",
                if detected.paired {
                    "paired-end"
                } else {
                    "single-end"
                }
            );
            if detected.paired {
                FormatBamRecords::c4head_with_pairing(&bam, true)
            } else {
                FormatBamRecords::c4head(&bam)
            }
        }
        LibraryType::Auto => {
            return Err(anyhow!("Library type must be resolved before processing"))
        }
    };
    std::fs::create_dir_all(&args.outputpath).context("Error creating output directory")?;
    let fq = FastqManager::new(
        Path::new(&args.outputpath),
        formatter.clone(),
        "bam2fastq".into(),
        args.reads_per_fastq,
        args.no_compress,
        memory_budget,
        (args.threads / 2).max(1),
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build()
        .context("Failed to create formatting thread pool")?;
    pool.install(move || {
        let paired = formatter.is_double_ended();
        if let Some(bx_list) = args.bx_list {
            let index = bx_index::BxIndex::new(&args.bam)?;
            let records = BxListIter::from_path(bx_list, index, bam)?;
            if paired {
                proc_double_ended(
                    records,
                    formatter,
                    fq,
                    cache_size,
                    false,
                    args.relaxed,
                    args.threads,
                )
            } else {
                proc_single_ended(records, formatter, fq, args.threads)
            }
        } else {
            let records = detected.records.into_iter().map(Ok).chain(bam.records());
            if paired {
                proc_double_ended(
                    records,
                    formatter,
                    fq,
                    cache_size,
                    args.locus.is_some(),
                    args.relaxed,
                    args.threads,
                )
            } else {
                proc_single_ended(records, formatter, fq, args.threads)
            }
        }
    })
}

// ─── Binary entry point ───────────────────────────────────────────────────

fn main() {
    set_panic_handler();
    std::env::set_var("RUST_BACKTRACE", "1");

    let args = Args::parse();
    let traceback = args.traceback;
    let res = go(args, None);

    if let Err(ref e) = res {
        println!("bam2fastq error: {e}\n");
        if traceback {
            println!("see below for more details:");
            println!("==========================");
            println!("{}\n{}", e, e.backtrace());
        }
        ::std::process::exit(1);
    }
}

// ─── Tests ────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use clap::Parser;
    use rust_htslib::bam::{self, header::Header, Format, Writer};
    use std::io::Read;
    use tempfile::Builder;

    fn oligo_record(name: &[u8]) -> bam::Record {
        let mut record = bam::Record::new();
        record.set(name, None, b"AACG", &[0, 10, 20, 30]);
        record.set_flags(4);
        record.set_tid(-1);
        record.set_pos(-1);
        record.set_mtid(-1);
        record.set_mpos(-1);
        for (tag, value) in [
            (b"CR", "AGTN"),
            (b"CY", "I!+5"),
            (b"UR", "CC"),
            (b"UY", "II"),
            (b"OR", "AA"),
            (b"OY", "II"),
            (b"CB", "AAAA"),
            (b"OB", "TT"),
        ] {
            record
                .push_aux(tag, bam::record::Aux::String(value))
                .unwrap();
        }
        record
    }

    fn write_oligo_bam(path: &std::path::Path, records: &[bam::Record]) {
        let mut header = Header::new();
        let mut pg = bam::header::HeaderRecord::new(b"PG");
        pg.push_tag(b"ID", "c4_oligo").push_tag(b"PN", "c4_oligo");
        header.push_record(&pg);
        write_records_bam(path, &header, records);
    }

    fn write_records_bam(path: &std::path::Path, header: &Header, records: &[bam::Record]) {
        let mut writer = Writer::from_path(path, header, Format::Bam).unwrap();
        for record in records {
            writer.write(record).unwrap();
        }
    }

    fn oligo_args(bam_path: &std::path::Path, out_dir: &std::path::Path) -> crate::Args {
        crate::Args::try_parse_from([
            "bam2fastq",
            "--library-type",
            "oligo",
            "-t",
            "2",
            "--no-compress",
            bam_path.to_str().unwrap(),
            out_dir.to_str().unwrap(),
        ])
        .unwrap()
    }

    fn read_fastq(path: &std::path::Path) -> String {
        if path.extension().is_some_and(|extension| extension == "gz") {
            let mut text = String::new();
            flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
                .read_to_string(&mut text)
                .unwrap();
            text
        } else {
            std::fs::read_to_string(path).unwrap()
        }
    }

    #[test]
    fn test_oligo_fastq_contents_compression_and_chunks() {
        for compressed in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("oligo.bam");
            let mut reverse = oligo_record(b"reverse");
            reverse.set_flags(4 | 16);
            let mut no_umi = oligo_record(b"no_umi");
            for tag in [b"UR", b"UY", b"CB", b"OB"] {
                no_umi.remove_aux(tag).unwrap();
            }
            write_oligo_bam(&bam_path, &[oligo_record(b"first"), reverse, no_umi]);
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.no_compress = !compressed;
            args.reads_per_fastq = Some(2);
            let paths = super::go(args, Some(2)).unwrap();
            assert_eq!(paths.len(), 2);
            assert!(paths
                .iter()
                .all(|paths| paths.2.is_none() && paths.3.is_none()));
            assert_eq!(
                read_fastq(&paths[0].0),
                "@first/1\nAGTN\n+\nI!+5\n@reverse/1\nAGTN\n+\nI!+5\n"
            );
            assert_eq!(
                read_fastq(&paths[0].1),
                "@first/2\nAACG\n+\n!+5?\n@reverse/2\nCGTT\n+\n?5+!\n"
            );
            assert_eq!(read_fastq(&paths[1].0), "@no_umi/1\nAGTN\n+\nI!+5\n");
            assert_eq!(read_fastq(&paths[1].1), "@no_umi/2\nAACG\n+\n!+5?\n");
        }
    }

    #[test]
    fn test_oligo_keeps_all_records_across_batch_boundary() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("oligo.bam");
        let records: Vec<_> = (0..5001)
            .map(|i| oligo_record(format!("read{i}").as_bytes()))
            .collect();
        write_oligo_bam(&bam_path, &records);
        let args = oligo_args(&bam_path, &tempdir.path().join("out"));
        let paths = super::go(args, Some(2)).unwrap();
        let r1 = read_fastq(&paths[0].0);
        let r2 = read_fastq(&paths[0].1);
        assert_eq!(r1.lines().count(), 5001 * 4);
        assert_eq!(r2.lines().count(), 5001 * 4);
        for (i, (first, second)) in r1.lines().step_by(4).zip(r2.lines().step_by(4)).enumerate() {
            assert_eq!(first, format!("@read{i}/1"));
            assert_eq!(second, format!("@read{i}/2"));
        }
    }

    #[test]
    fn test_oligo_rejects_missing_mismatched_and_invalid_fields() {
        for (case, expected) in [
            ("missing_cr", "CR"),
            ("missing_cy", "CY"),
            ("short_cy", "equal lengths"),
            ("invalid_cy", "Invalid FASTQ quality"),
            ("missing_r2_qual", "R2 sequence or FASTQ quality"),
            ("paired", "unpaired R2"),
        ] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("oligo.bam");
            let mut record = oligo_record(b"invalid");
            match case {
                "missing_cr" => record.remove_aux(b"CR").unwrap(),
                "missing_cy" => record.remove_aux(b"CY").unwrap(),
                "short_cy" | "invalid_cy" => {
                    record.remove_aux(b"CY").unwrap();
                    record
                        .push_aux(
                            b"CY",
                            bam::record::Aux::String(if case == "short_cy" { "I" } else { "    " }),
                        )
                        .unwrap();
                }
                "missing_r2_qual" => record.set(b"invalid", None, b"AACG", &[255; 4]),
                "paired" => record.set_flags(4 | 1 | 64),
                _ => unreachable!(),
            }
            write_oligo_bam(&bam_path, &[record]);
            let args = oligo_args(&bam_path, &tempdir.path().join("out"));
            let error = super::go(args, Some(2)).unwrap_err().to_string();
            assert!(error.contains(expected), "{case}: {error}");
        }
    }

    #[test]
    fn test_library_type_default_and_oligo_filter_validation() {
        let args = crate::Args::try_parse_from(["bam2fastq", "input.bam", "out"]).unwrap();
        assert_eq!(args.library_type, crate::LibraryType::Auto);
        let args = crate::Args::try_parse_from([
            "bam2fastq",
            "--library-type",
            "cDNA",
            "--oligo-layout",
            "c6",
            "missing.bam",
            "out",
        ])
        .unwrap();
        assert!(super::go(args, Some(2))
            .unwrap_err()
            .to_string()
            .contains("--library-type oligo"));
        for option in ["--locus", "--bx-list"] {
            let mut args = oligo_args(
                std::path::Path::new("missing.bam"),
                std::path::Path::new("out"),
            );
            if option == "--locus" {
                args.locus = Some("chr1:1-10".into());
            } else {
                args.bx_list = Some("barcodes.txt".into());
            }
            assert!(super::go(args, Some(2))
                .unwrap_err()
                .to_string()
                .contains(option));
        }
    }

    fn c6_oligo_record(reverse: bool) -> bam::Record {
        let mut record = oligo_record(b"c6");
        let seq = b"TTAACCGGTTAACCGGACGTACGTACGGGTTT";
        let mut stored_seq = seq.to_vec();
        if reverse {
            stored_seq = stored_seq
                .into_iter()
                .rev()
                .map(crate::formatter::complement)
                .collect();
        }
        record.set(b"c6", None, &stored_seq, &vec![40; seq.len()]);
        record.set_flags(if reverse { 4 | 16 } else { 4 });
        // Include QC-failed fragments: corrected barcode tags are not required.
        for tag in [b"CR", b"CY", b"UR", b"UY", b"CB", b"OB"] {
            record.remove_aux(tag).unwrap();
        }
        for (tag, value) in [
            (b"CR", "ACGTACGTACTTGGTTGGTTCCCCCCCCCC"),
            (b"CY", "!!!!!!!!!!++++++++++5555555555"),
            (b"UR", "GGCCAATTGG"),
            (b"UY", "JJJJJJJJJJ"),
            (b"U2", "TTAACCGGTT"),
            (b"Y2", "IIIIIIIIII"),
        ] {
            record
                .push_aux(tag, bam::record::Aux::String(value))
                .unwrap();
        }
        record
    }

    #[test]
    fn test_c6_oligo_preserves_both_umis() {
        for compressed in [false, true] {
            for reverse in [false, true] {
                let tempdir = tempfile::tempdir().unwrap();
                let bam_path = tempdir.path().join("c6.bam");
                write_oligo_bam(&bam_path, &[c6_oligo_record(reverse)]);
                let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
                args.oligo_layout = Some(crate::OligoLayout::C6);
                args.no_compress = !compressed;
                let paths = super::go(args, Some(2)).unwrap();
                assert_eq!(paths.len(), 1);
                assert_eq!(read_fastq(&paths[0].0), "@c6/1\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n");
                let seq = "TTAACCGGTTAACCGGACGTACGTACGGGTTT";
                assert_eq!(
                    read_fastq(&paths[0].1),
                    format!("@c6/2\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
                );
            }
        }
    }

    #[test]
    fn test_c6_oligo_rejects_incomplete_or_inconsistent_umis() {
        for (tag, replacement, expected) in [
            (b"UR", None, "UR"),
            (b"UY", None, "UY"),
            (b"U2", None, "U2"),
            (b"Y2", None, "Y2"),
            (b"UR", Some("A"), "equal lengths"),
            (b"Y2", Some("I"), "equal lengths"),
            (b"U2", Some("AAAAAAAAAA"), "do not match R2"),
            (b"Y2", Some("JJJJJJJJJJ"), "do not match R2"),
        ] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("c6.bam");
            let mut record = c6_oligo_record(false);
            record.remove_aux(tag).unwrap();
            if let Some(value) = replacement {
                record
                    .push_aux(tag, bam::record::Aux::String(value))
                    .unwrap();
            }
            write_oligo_bam(&bam_path, &[record]);
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.oligo_layout = Some(crate::OligoLayout::C6);
            let error = super::go(args, Some(2)).unwrap_err().to_string();
            assert!(error.contains(expected), "{tag:?}: {error}");
        }
        for (seq_tag, qual_tag, len) in [(b"CR", b"CY", 29), (b"UR", b"UY", 9), (b"U2", b"Y2", 9)] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("c6.bam");
            let mut record = c6_oligo_record(false);
            for tag in [seq_tag, qual_tag] {
                record.remove_aux(tag).unwrap();
            }
            record
                .push_aux(seq_tag, bam::record::Aux::String(&"A".repeat(len)))
                .unwrap();
            record
                .push_aux(qual_tag, bam::record::Aux::String(&"I".repeat(len)))
                .unwrap();
            write_oligo_bam(&bam_path, &[record]);
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.oligo_layout = Some(crate::OligoLayout::C6);
            assert!(super::go(args, Some(2))
                .unwrap_err()
                .to_string()
                .contains("C6 oligo requires"));
        }
    }

    #[test]
    fn test_barcode_only_mode_does_not_silently_drop_double_umi() {
        for remove in [None, Some(b"U2"), Some(b"Y2")] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("c6.bam");
            let mut record = c6_oligo_record(false);
            if let Some(tag) = remove {
                record.remove_aux(tag).unwrap();
            }
            write_oligo_bam(&bam_path, &[record]);
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.oligo_layout = Some(crate::OligoLayout::C4);
            assert!(super::go(args, Some(2))
                .unwrap_err()
                .to_string()
                .contains("--oligo-layout c6"));
        }
    }

    #[test]
    fn test_auto_detects_oligo_from_header_or_tags_and_keeps_first_read() {
        for header_only in [false, true] {
            for double in [false, true] {
                let tempdir = tempfile::tempdir().unwrap();
                let bam_path = tempdir.path().join("sample.bam");
                let mut record = if double {
                    c6_oligo_record(false)
                } else {
                    oligo_record(b"first")
                };
                if header_only {
                    for tag in [b"OR", b"OY"] {
                        record.remove_aux(tag).unwrap();
                    }
                    write_oligo_bam(&bam_path, &[record]);
                } else {
                    write_records_bam(&bam_path, &Header::new(), &[record]);
                }
                let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
                args.library_type = crate::LibraryType::Auto;
                crate::detection::resolve_format(&mut args).unwrap();
                assert_eq!(args.library_type, crate::LibraryType::Oligo);
                assert_eq!(
                    args.oligo_layout,
                    Some(if double {
                        crate::OligoLayout::C6
                    } else {
                        crate::OligoLayout::C4
                    })
                );
                let paths = super::go(args, Some(2)).unwrap();
                let expected = if double {
                    "@c6/1\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n"
                } else {
                    "@first/1\nAGTN\n+\nI!+5\n"
                };
                assert_eq!(read_fastq(&paths[0].0), expected);
            }
        }
    }

    #[test]
    fn test_default_cli_auto_converts_c4_and_c6() {
        for case in ["single", "paired", "c6"] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("sample.bam");
            let out_dir = tempdir.path().join("out");
            if case == "c6" {
                write_oligo_bam(&bam_path, &[c6_oligo_record(true)]);
            } else {
                create_test_bam(&bam_path, case == "paired");
            }
            let args = crate::Args::try_parse_from([
                "bam2fastq",
                "-t",
                "2",
                "--no-compress",
                bam_path.to_str().unwrap(),
                out_dir.to_str().unwrap(),
            ])
            .unwrap();
            let paths = super::go(args, Some(2)).unwrap();
            let expected = match case {
                "single" => "@read1/1\nAGAGTCGA\n+\n++++++++\n",
                "paired" => "@read1/1\nAGAGTCGAACGT\n+\n++++++++LLLL\n",
                _ => "@c6/1\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n",
            };
            assert_eq!(read_fastq(&paths[0].0), expected);
        }
    }

    #[test]
    fn test_auto_rejects_mixed_or_unsupported_double_umi_layouts_before_output() {
        for mixed in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("sample.bam");
            let out_dir = tempdir.path().join("out");
            let mut double = c6_oligo_record(false);
            let records = if mixed {
                vec![oligo_record(b"single"), double]
            } else {
                double.remove_aux(b"U2").unwrap();
                double
                    .push_aux(b"U2", bam::record::Aux::String("AAAAAAAAAA"))
                    .unwrap();
                vec![double]
            };
            write_oligo_bam(&bam_path, &records);
            let mut args = oligo_args(&bam_path, &out_dir);
            args.library_type = crate::LibraryType::Auto;
            let error = super::go(args, Some(2)).unwrap_err().to_string();
            assert!(
                error.contains(if mixed {
                    "Mixed single- and double-UMI"
                } else {
                    "does not match the supported C6 layout"
                }),
                "{error}"
            );
            assert!(!out_dir.exists());
        }
    }

    #[test]
    fn test_auto_detection_respects_explicit_choices_and_revalidates_late_umi() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("sample.bam");
        write_oligo_bam(&bam_path, &[oligo_record(b"single")]);
        let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
        args.library_type = crate::LibraryType::Cdna;
        crate::detection::resolve_format(&mut args).unwrap();
        assert_eq!(args.library_type, crate::LibraryType::Cdna);
        let paths = super::go(args, Some(2)).unwrap();
        assert_eq!(read_fastq(&paths[0].0), "@single/1\nAGTNCC\n+\nI!+5II\n");

        let mut records = vec![oligo_record(b"single"); 1000];
        records.push(c6_oligo_record(false));
        write_oligo_bam(&bam_path, &records);
        let args = oligo_args(&bam_path, &tempdir.path().join("late"));
        assert!(super::go(args, Some(2))
            .unwrap_err()
            .to_string()
            .contains("--oligo-layout c6"));
    }

    fn create_test_bam(path: &std::path::Path, is_paired: bool) {
        let header = Header::new();
        let mut writer = Writer::from_path(path, &header, Format::Bam).unwrap();

        let mut rec1 = bam::Record::new();
        // A single-ended read or first in pair
        rec1.set(b"read1", None, b"ACGT", b"++++");
        let _ = rec1.push_aux(b"CR", bam::record::Aux::String("AGAG"));
        let _ = rec1.push_aux(b"CY", bam::record::Aux::String("++++"));
        let _ = rec1.push_aux(b"UR", bam::record::Aux::String("TCGA"));
        let _ = rec1.push_aux(b"UY", bam::record::Aux::String("++++"));
        let _ = rec1.push_aux(b"CB", bam::record::Aux::String("AGAG-1"));
        let mut flags: u16 = 4; // UNMAPPED
        if is_paired {
            flags |= 1 | 64; // PAIRED | READ_1
        }
        rec1.set_flags(flags);
        writer.write(&rec1).unwrap();

        if is_paired {
            let mut rec2 = bam::Record::new();
            rec2.set(b"read1", None, b"TGCA", b"++++");
            let flags2: u16 = 4 | 1 | 128; // UNMAPPED | PAIRED | READ_2
            rec2.set_flags(flags2);
            writer.write(&rec2).unwrap();
        }
    }

    #[test]
    fn test_missing_orphan_tags_return_error_instead_of_panic() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("paired.bam");
        create_test_bam(&bam_path, true);
        let reader = bam::Reader::from_path(&bam_path).unwrap();
        let formatter = crate::formatter::FormatBamRecords::c4head_with_pairing(&reader, true);
        let mut r1 = oligo_record(b"broken");
        r1.set_flags(4 | 1 | 64);
        r1.remove_aux(b"CR").unwrap();
        assert!(formatter.bam_rec_to_ser(&r1).is_err());
        let mut r2 = bam::Record::new();
        r2.set(b"broken", None, b"ACGT", &[255; 4]);
        r2.set_flags(4 | 1 | 128);
        assert!(formatter.bam_rec_to_ser(&r2).is_err());
    }

    #[test]
    fn test_repeated_inner_calls_and_nested_output() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("rna.bam");
        create_test_bam(&bam_path, false);
        for threads in [1, 3] {
            let out = tempdir.path().join(format!("a/b/threads{threads}"));
            let mut args = oligo_args(&bam_path, &out);
            args.library_type = crate::LibraryType::Cdna;
            args.oligo_layout = None;
            args.threads = threads;
            let reader = bam::Reader::from_path(&bam_path).unwrap();
            let paths = super::inner(args, 2, reader).unwrap();
            assert_eq!(read_fastq(&paths[0].0), "@read1/1\nAGAGTCGA\n+\n++++++++\n");
        }
    }

    #[test]
    fn test_orphan_spill_preserves_pairs_and_strict_mode_rejects_missing_mate() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("paired.bam");
        let mut records = Vec::new();
        for second in [false, true] {
            for i in 0..32 {
                let mut record = oligo_record(format!("read{i}").as_bytes());
                record.set_flags(4 | 1 | if second { 128 } else { 64 });
                records.push(record);
            }
        }
        write_records_bam(&bam_path, &Header::new(), &records);
        for compressed in [false, true] {
            let mut args = oligo_args(&bam_path, &tempdir.path().join(format!("out{compressed}")));
            args.library_type = crate::LibraryType::Cdna;
            args.oligo_layout = None;
            args.no_compress = !compressed;
            args.max_memory = Some(1);
            let paths = super::go(args, Some(2)).unwrap();
            let r1 = read_fastq(&paths[0].0);
            let r2 = read_fastq(&paths[0].1);
            assert_eq!(r1.lines().count(), 32 * 4);
            assert_eq!(r2.lines().count(), 32 * 4);
            let mut seen = std::collections::HashSet::new();
            for (first, second) in r1.lines().step_by(4).zip(r2.lines().step_by(4)) {
                assert_eq!(first.strip_suffix("/1"), second.strip_suffix("/2"));
                assert!(seen.insert(first));
            }
        }
        write_records_bam(&bam_path, &Header::new(), &records[..1]);
        let mut args = oligo_args(&bam_path, &tempdir.path().join("strict"));
        args.library_type = crate::LibraryType::Cdna;
        args.oligo_layout = None;
        args.relaxed = false;
        assert!(super::go(args.clone(), Some(2))
            .unwrap_err()
            .to_string()
            .contains("exactly one R1 and R2"));
        args.relaxed = true;
        args.outputpath = tempdir.path().join("relaxed").to_str().unwrap().into();
        assert!(super::go(args, Some(2)).unwrap().is_empty());
    }

    #[test]
    fn test_exact_chunk_boundary_and_read_name_with_internal_slash() {
        for compressed in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("oligo.bam");
            write_oligo_bam(
                &bam_path,
                &[oligo_record(b"internal/name/1"), oligo_record(b"other")],
            );
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.no_compress = !compressed;
            args.reads_per_fastq = Some(2);
            let paths = super::go(args, Some(2)).unwrap();
            assert_eq!(paths.len(), 1);
            assert!(read_fastq(&paths[0].0).starts_with("@internal/name/1\n"));
            assert!(read_fastq(&paths[0].1).starts_with("@internal/name/2\n"));
            assert_eq!(
                std::fs::read_dir(paths[0].0.parent().unwrap())
                    .unwrap()
                    .count(),
                2
            );
        }
    }

    #[test]
    fn test_multiple_lanes_have_separate_outputs_in_raw_and_sync_gzip_mode() {
        for compressed in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("oligo.bam");
            let mut header = Header::new();
            let mut records = Vec::new();
            for lane in [1, 2] {
                let id = format!("sample:{lane}");
                header.push_record(bam::header::HeaderRecord::new(b"RG").push_tag(b"ID", &id));
                let mut record = oligo_record(format!("lane{lane}").as_bytes());
                record
                    .push_aux(b"RG", bam::record::Aux::String(&id))
                    .unwrap();
                records.push(record);
            }
            write_records_bam(&bam_path, &header, &records);
            let mut args = oligo_args(&bam_path, &tempdir.path().join("out"));
            args.no_compress = !compressed;
            let paths = super::go(args, Some(2)).unwrap();
            assert_eq!(paths.len(), 2);
            assert_ne!(paths[0].0, paths[1].0);
            for path in paths {
                let lane = if path.0.to_str().unwrap().contains("_L01_") {
                    1
                } else {
                    2
                };
                assert!(read_fastq(&path.0).starts_with(&format!("@lane{lane}/1\n")));
                assert!(read_fastq(&path.1).starts_with(&format!("@lane{lane}/2\n")));
            }
        }
    }

    #[test]
    fn test_sampler_skips_secondary_before_primary_limit_and_bad_cdna_errors() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("oligo.bam");
        let mut secondary = oligo_record(b"secondary");
        secondary.set_flags(4 | 256);
        let mut records = vec![secondary; 1000];
        records.push(c6_oligo_record(false));
        write_records_bam(&bam_path, &Header::new(), &records);
        let mut args = oligo_args(&bam_path, &tempdir.path().join("auto"));
        args.library_type = crate::LibraryType::Auto;
        let paths = super::go(args, Some(2)).unwrap();
        assert_eq!(read_fastq(&paths[0].0).lines().nth(1).unwrap().len(), 40);
        let mut bad = oligo_record(b"bad");
        bad.remove_aux(b"CR").unwrap();
        write_records_bam(&bam_path, &Header::new(), &[bad]);
        let mut args = oligo_args(&bam_path, &tempdir.path().join("bad"));
        args.library_type = crate::LibraryType::Cdna;
        args.oligo_layout = None;
        assert!(super::go(args, Some(2)).is_err());
    }

    #[test]
    fn test_reverse_read_preserves_iupac_bases() {
        let temp = tempfile::tempdir().unwrap();
        let bam = temp.path().join("iupac.bam");
        let mut record = oligo_record(b"iupac");
        let quality: Vec<_> = (0..15).collect();
        record.set(b"iupac", None, b"ACMGRSVTWYHKDBN", &quality);
        record.set_flags(4 | 16);
        write_oligo_bam(&bam, &[record]);
        let paths = super::go(oligo_args(&bam, &temp.path().join("out")), Some(2)).unwrap();
        let output = read_fastq(&paths[0].1);
        assert_eq!(output.lines().nth(1).unwrap(), "NVHMDRWABSYCKGT");
        let expected: String = quality.iter().rev().map(|q| char::from(q + 33)).collect();
        assert_eq!(output.lines().nth(3).unwrap(), expected);
    }

    #[test]
    fn test_visible_boolean_options_and_invalid_resource_arguments() {
        let args = crate::Args::try_parse_from([
            "bam2fastq",
            "--relaxed=false",
            "--auto-detect=false",
            "--traceback",
            "input.bam",
            "out",
        ])
        .unwrap();
        assert!(!args.relaxed && !args.auto_detect && args.traceback);
        let bare = crate::Args::try_parse_from([
            "bam2fastq",
            "--relaxed",
            "--auto-detect",
            "input.bam",
            "out",
        ])
        .unwrap();
        assert!(bare.relaxed && bare.auto_detect);
        let conflicting = crate::Args::try_parse_from([
            "bam2fastq",
            "--locus",
            "chr1:0-100",
            "--bx-list",
            "barcodes.txt",
            "input.bam",
            "out",
        ])
        .unwrap();
        assert!(super::go(conflicting, None)
            .unwrap_err()
            .to_string()
            .contains("cannot be combined"));
        for option in ["--threads", "--max-memory", "--reads-per-fastq"] {
            let args = crate::Args::try_parse_from(["bam2fastq", option, "0", "input.bam", "out"])
                .unwrap();
            assert!(super::go(args, None)
                .unwrap_err()
                .to_string()
                .contains("must be positive"));
        }
    }

    #[test]
    fn test_single_end_conversion() {
        let tempdir = Builder::new()
            .prefix("bam_to_fq_se_test")
            .tempdir()
            .expect("create temp dir");
        let bam_path = tempdir.path().join("test_se.bam");
        create_test_bam(&bam_path, false);

        let out_dir = tempdir.path().join("outs");
        let args = crate::Args {
            library_type: crate::LibraryType::Cdna,
            oligo_layout: None,
            threads: 2,
            bam: bam_path.to_str().unwrap().to_string(),
            outputpath: out_dir.to_str().unwrap().to_string(),
            reads_per_fastq: None,
            locus: None,
            bx_list: None,
            traceback: true,
            relaxed: true,
            max_memory: None,
            auto_detect: true,
            no_compress: true,
        };

        let result = super::go(args, Some(2));
        assert!(
            result.is_ok(),
            "Single-end BAM conversion failed: {:?}",
            result.err()
        );

        // Assert output format
        let out_path_sets = result.unwrap();
        assert_eq!(out_path_sets.len(), 1);
        assert_eq!(
            read_fastq(&out_path_sets[0].0),
            "@read1/1\nAGAGTCGA\n+\n++++++++\n"
        );
        assert_eq!(read_fastq(&out_path_sets[0].1), "@read1/2\nACGT\n+\nLLLL\n");
    }

    #[test]
    fn test_paired_end_conversion() {
        let tempdir = Builder::new()
            .prefix("bam_to_fq_pe_test")
            .tempdir()
            .expect("create temp dir");
        let bam_path = tempdir.path().join("test_pe.bam");
        create_test_bam(&bam_path, true);

        let out_dir = tempdir.path().join("outs");
        let args = crate::Args {
            library_type: crate::LibraryType::Cdna,
            oligo_layout: None,
            threads: 2,
            bam: bam_path.to_str().unwrap().to_string(),
            outputpath: out_dir.to_str().unwrap().to_string(),
            reads_per_fastq: None,
            locus: None,
            bx_list: None,
            traceback: true,
            relaxed: true,
            max_memory: None,
            auto_detect: true,
            no_compress: true,
        };

        let result = super::go(args, Some(2));
        assert!(
            result.is_ok(),
            "Paired-end BAM conversion failed: {:?}",
            result.err()
        );

        let out_path_sets = result.unwrap();
        assert_eq!(out_path_sets.len(), 1);
        assert_eq!(
            read_fastq(&out_path_sets[0].0),
            "@read1/1\nAGAGTCGAACGT\n+\n++++++++LLLL\n"
        );
        assert_eq!(read_fastq(&out_path_sets[0].1), "@read1/2\nTGCA\n+\nLLLL\n");
    }
}
