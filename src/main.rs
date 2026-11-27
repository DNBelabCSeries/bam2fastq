//! main.rs — Entry point and orchestration for bam2fastq
//!
//! This binary converts C4/C6 RNA, oligo, ATAC, and CRISPR BAM files to FASTQ format.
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
pub(crate) enum BamFormat {
    Auto,
    #[value(name = "c4-rna")]
    C4Rna,
    #[value(name = "c6-rna")]
    C6Rna,
    #[value(name = "c4-oligo")]
    C4Oligo,
    #[value(name = "c6-oligo")]
    C6Oligo,
    Atac,
    Crispr,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum ReadOrder {
    Auto,
    #[value(name = "R1R2")]
    R1R2,
    #[value(name = "R2R1")]
    R2R1,
}

#[derive(Parser, Debug, Clone)]
#[command(
    author,
    version,
    about = "BAM to FASTQ Converter for C4/C6 RNA, oligo, ATAC, and CRISPR data",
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

    /// BAM format preset; auto checks @PG/@RG headers and BAM tags
    #[arg(
        long,
        help_heading = "Format",
        value_enum,
        ignore_case = true,
        default_value_t = BamFormat::Auto
    )]
    format: BamFormat,

    /// Output FASTQ mate order (auto -> R2R1 for C6 RNA/oligo and CRISPR, R1R2 for C4/ATAC)
    #[arg(
        long,
        help_heading = "Format",
        value_enum,
        ignore_case = true,
        default_value_t = ReadOrder::Auto
    )]
    read_order: ReadOrder,

    /// Process specific genomic region
    #[arg(
        short = 'r',
        long,
        help_heading = "Filtering & Output",
        value_name = "REGION",
        help = "Process a zero-based, half-open genomic region (format: chr1:1000-2000)"
    )]
    locus: Option<String>,

    /// BX list; requires a BX-sorted BAM and .bam.bxi index
    #[arg(long, help_heading = "Filtering & Output")]
    bx_list: Option<String>,

    /// Number of reads per FASTQ file
    #[arg(
        short = 'n',
        long,
        help_heading = "Filtering & Output",
        value_name = "READS",
        help = "Maximum number of reads per FASTQ file. All reads go to a single file if not specified."
    )]
    reads_per_fastq: Option<usize>,

    /// Disable gzip compression for output FASTQ files
    #[arg(
        long,
        help_heading = "Filtering & Output",
        help = "Disable gzip compression for output FASTQ files"
    )]
    no_compress: bool,

    /// Number of CPU threads to use
    #[arg(
        short = 't',
        long,
        help_heading = "Performance & Reliability",
        value_name = "THREADS",
        default_value_t = num_cpus::get(),
        help = "Number of CPU threads for parallel processing (default: all available cores)"
    )]
    threads: usize,

    /// Fail on unmatched or duplicate mate records instead of skipping them
    #[arg(
        long,
        help_heading = "Performance & Reliability",
        help = "Error on unmatched/duplicate mate records instead of skipping them"
    )]
    strict: bool,

    /// Show detailed error traceback
    #[arg(long, hide = true)]
    traceback: bool,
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
    if matches!(args.format, BamFormat::C4Oligo | BamFormat::C6Oligo) {
        if args.locus.is_some() {
            return Err(anyhow!(
                "--locus is unavailable for unmapped oligo BAM files"
            ));
        }
        if args.bx_list.is_some() {
            return Err(anyhow!("--bx-list is unavailable for oligo BAM files"));
        }
    }
    if args.format == BamFormat::Crispr {
        if args.locus.is_some() {
            return Err(anyhow!(
                "--locus is unavailable for unmapped CRISPR BAM files"
            ));
        }
        if args.bx_list.is_some() {
            return Err(anyhow!("--bx-list is unavailable for CRISPR BAM files"));
        }
    }
    Ok(())
}

/// Open once for whole-file conversion. Region filtering uses a separate indexed reader.
pub fn go(mut args: Args, cache_size: Option<usize>) -> Result<Vec<OutPaths>, Error> {
    validate_format_options(&args)?;
    if args.threads == 0 || args.reads_per_fastq == Some(0) {
        return Err(anyhow!("--threads and --reads-per-fastq must be positive"));
    }
    let mut reader = bam::Reader::from_path(&args.bam).context("Error opening BAM file")?;
    reader.set_threads((args.threads / 4).max(1))?;
    let detected = detection::prepare(&mut args, &mut reader)?;
    validate_format_options(&args)?;
    let memory_budget = (writer::get_memory() / 2).max(1024 * 1024);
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
                ..detected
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
    if args.threads == 0 || args.reads_per_fastq == Some(0) {
        return Err(anyhow!("--threads and --reads-per-fastq must be positive"));
    }
    bam.set_threads((args.threads / 4).max(1))?;
    let detected = detection::prepare(&mut args, &mut bam)?;
    validate_format_options(&args)?;
    let memory_budget = (writer::get_memory() / 2).max(1024 * 1024);
    run_prepared(args, cache_size, memory_budget, bam, detected)
}

fn run_prepared<R: bam::Read + Send>(
    args: Args,
    cache_size: usize,
    memory_budget: usize,
    mut bam: R,
    detected: detection::DetectedInput,
) -> Result<Vec<OutPaths>, Error> {
    let swap_r1_r2 = match args.read_order {
        ReadOrder::R2R1 => true,
        ReadOrder::R1R2 => false,
        ReadOrder::Auto => return Err(anyhow!("Read order must be resolved before processing")),
    };
    let formatter = match args.format {
        BamFormat::C4Oligo => FormatBamRecords::oligohead(&bam),
        BamFormat::C6Oligo => FormatBamRecords::oligo_c6head(&bam),
        BamFormat::C6Rna => {
            println!("Selected C6 RNA data");
            FormatBamRecords::c6_cdna_head(&bam)
        }
        BamFormat::C4Rna => {
            println!(
                "Detected C4 RNA {} data",
                if detected.paired {
                    "paired-end"
                } else {
                    "single-end"
                }
            );
            let mut formatter = FormatBamRecords::c4head_with_pairing(&bam, detected.paired);
            formatter.reject_c6_cdna = detected.reject_c6_cdna;
            formatter
        }
        BamFormat::Atac => {
            println!("Selected ATAC paired-end data");
            FormatBamRecords::atac_head(&bam)
        }
        BamFormat::Crispr => {
            println!("Selected CRISPR data");
            FormatBamRecords::crispr_head(&bam)
        }
        BamFormat::Auto => return Err(anyhow!("BAM format must be resolved before processing")),
    }
    .with_swap_r1_r2(swap_r1_r2);
    println!(
        "Output read order: {}",
        if swap_r1_r2 { "R2R1 (swapped)" } else { "R1R2" }
    );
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
        let relaxed = !args.strict;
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
                    relaxed,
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
                    relaxed,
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
            "--format",
            "c4-oligo",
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
    fn test_format_default_and_oligo_filter_validation() {
        let args = crate::Args::try_parse_from(["bam2fastq", "input.bam", "out"]).unwrap();
        assert_eq!(args.format, crate::BamFormat::Auto);
        assert_eq!(args.read_order, crate::ReadOrder::Auto);
        assert!(!args.strict);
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
                args.format = crate::BamFormat::C6Oligo;
                args.no_compress = !compressed;
                let paths = super::go(args, Some(2)).unwrap();
                assert_eq!(paths.len(), 1);
                let seq = "TTAACCGGTTAACCGGACGTACGTACGGGTTT";
                // Default read order for C6 oligo is R2R1 (_1 = R2, _2 = CR+UR).
                assert_eq!(
                    read_fastq(&paths[0].0),
                    format!("@c6/1\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
                );
                assert_eq!(read_fastq(&paths[0].1), "@c6/2\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n");

                let mut args_r1r2 = oligo_args(&bam_path, &tempdir.path().join("out_r1r2"));
                args_r1r2.format = crate::BamFormat::C6Oligo;
                args_r1r2.read_order = crate::ReadOrder::R1R2;
                args_r1r2.no_compress = !compressed;
                let paths_r1r2 = super::go(args_r1r2, Some(2)).unwrap();
                assert_eq!(read_fastq(&paths_r1r2[0].0), "@c6/1\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n");
                assert_eq!(
                    read_fastq(&paths_r1r2[0].1),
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
            args.format = crate::BamFormat::C6Oligo;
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
            args.format = crate::BamFormat::C6Oligo;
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
            args.format = crate::BamFormat::C4Oligo;
            assert!(super::go(args, Some(2))
                .unwrap_err()
                .to_string()
                .contains("--format c6-oligo"));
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
                args.format = crate::BamFormat::Auto;
                crate::detection::resolve_format(&mut args).unwrap();
                assert_eq!(
                    args.format,
                    if double {
                        crate::BamFormat::C6Oligo
                    } else {
                        crate::BamFormat::C4Oligo
                    }
                );
                let paths = super::go(args, Some(2)).unwrap();
                if double {
                    assert_eq!(
                        read_fastq(&paths[0].1),
                        "@c6/2\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n"
                    );
                } else {
                    assert_eq!(read_fastq(&paths[0].0), "@first/1\nAGTN\n+\nI!+5\n");
                }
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
            match case {
                "single" => {
                    assert_eq!(read_fastq(&paths[0].0), "@read1/1\nAGAGTCGA\n+\n++++++++\n")
                }
                "paired" => assert_eq!(
                    read_fastq(&paths[0].0),
                    "@read1/1\nAGAGTCGAACGT\n+\n++++++++LLLL\n"
                ),
                _ => {
                    assert_eq!(
                        read_fastq(&paths[0].0),
                        "@c6/1\nTTAACCGGTTAACCGGACGTACGTACGGGTTT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
                    );
                    assert_eq!(
                        read_fastq(&paths[0].1),
                        "@c6/2\nACGTACGTACTTGGTTGGTTCCCCCCCCCCGGCCAATTGG\n+\n!!!!!!!!!!++++++++++5555555555JJJJJJJJJJ\n"
                    );
                }
            }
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
            args.format = crate::BamFormat::Auto;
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
        args.format = crate::BamFormat::C4Rna;
        crate::detection::resolve_format(&mut args).unwrap();
        assert_eq!(args.format, crate::BamFormat::C4Rna);
        let paths = super::go(args, Some(2)).unwrap();
        assert_eq!(read_fastq(&paths[0].0), "@single/1\nAGTNCC\n+\nI!+5II\n");

        let mut records = vec![oligo_record(b"single"); 1000];
        records.push(c6_oligo_record(false));
        write_oligo_bam(&bam_path, &records);
        let args = oligo_args(&bam_path, &tempdir.path().join("late"));
        assert!(super::go(args, Some(2))
            .unwrap_err()
            .to_string()
            .contains("--format c6-oligo"));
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
            args.format = crate::BamFormat::C4Rna;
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
            args.format = crate::BamFormat::C4Rna;
            args.no_compress = !compressed;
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
        args.format = crate::BamFormat::C4Rna;
        args.strict = true;
        assert!(super::go(args.clone(), Some(2))
            .unwrap_err()
            .to_string()
            .contains("exactly one R1 and R2"));
        args.strict = false;
        args.outputpath = tempdir.path().join("relaxed").to_str().unwrap().into();
        assert!(super::go(args, Some(2)).unwrap().is_empty());
    }

    #[test]
    fn test_swapped_pairs_use_original_r1_read_group_after_spilling() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("paired.bam");
        let mut header = Header::new();
        for id in ["sample:1", "sample:2"] {
            let mut group = bam::header::HeaderRecord::new(b"RG");
            group.push_tag(b"ID", id);
            header.push_record(&group);
        }
        let mut records = Vec::new();
        for second in [false, true] {
            for i in 0..8 {
                let mut record = oligo_record(format!("read{i}").as_bytes());
                record.set_flags(4 | 1 | if second { 128 } else { 64 });
                if !second {
                    record
                        .push_aux(b"RG", bam::record::Aux::String("sample:1"))
                        .unwrap();
                } else if i % 2 == 0 {
                    record
                        .push_aux(b"RG", bam::record::Aux::String("sample:2"))
                        .unwrap();
                }
                records.push(record);
            }
        }
        write_records_bam(&bam_path, &header, &records);
        for cache_size in [128, 2] {
            let out = tempdir.path().join(format!("out{cache_size}"));
            let mut args = oligo_args(&bam_path, &out);
            args.format = crate::BamFormat::C4Rna;
            args.read_order = crate::ReadOrder::R2R1;
            let paths = super::go(args, Some(cache_size)).unwrap();
            assert_eq!(paths.len(), 1);
            assert!(paths[0]
                .0
                .file_name()
                .unwrap()
                .to_str()
                .unwrap()
                .contains("_L01_"));
            for (path, suffix, sequence) in [
                (&paths[0].0, "/1", "AACG"),
                (&paths[0].1, "/2", "AGTNCCAACG"),
            ] {
                let fastq = read_fastq(path);
                let headers: std::collections::HashSet<_> = fastq.lines().step_by(4).collect();
                for i in 0..8 {
                    assert!(headers.contains(format!("@read{i}{suffix}").as_str()));
                }
                assert_eq!(fastq.lines().count(), 8 * 4);
                assert!(fastq
                    .lines()
                    .skip(1)
                    .step_by(4)
                    .all(|line| line == sequence));
            }
        }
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
        args.format = crate::BamFormat::Auto;
        let paths = super::go(args, Some(2)).unwrap();
        assert_eq!(read_fastq(&paths[0].1).lines().nth(1).unwrap().len(), 40);
        let mut bad = oligo_record(b"bad");
        bad.remove_aux(b"CR").unwrap();
        write_records_bam(&bam_path, &Header::new(), &[bad]);
        let mut args = oligo_args(&bam_path, &tempdir.path().join("bad"));
        args.format = crate::BamFormat::C4Rna;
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
            "--strict",
            "--no-compress",
            "--traceback",
            "input.bam",
            "out",
        ])
        .unwrap();
        assert!(args.strict && args.no_compress && args.traceback);
        let defaults = crate::Args::try_parse_from(["bam2fastq", "input.bam", "out"]).unwrap();
        assert!(!defaults.strict && !defaults.no_compress && !defaults.traceback);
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
        for option in ["--threads", "--reads-per-fastq"] {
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
            format: crate::BamFormat::C4Rna,
            read_order: crate::ReadOrder::Auto,
            threads: 2,
            bam: bam_path.to_str().unwrap().to_string(),
            outputpath: out_dir.to_str().unwrap().to_string(),
            reads_per_fastq: None,
            locus: None,
            bx_list: None,
            traceback: true,
            strict: false,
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
            format: crate::BamFormat::C4Rna,
            read_order: crate::ReadOrder::Auto,
            threads: 2,
            bam: bam_path.to_str().unwrap().to_string(),
            outputpath: out_dir.to_str().unwrap().to_string(),
            reads_per_fastq: None,
            locus: None,
            bx_list: None,
            traceback: true,
            strict: false,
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

    fn c6_cdna_record(name: &[u8], reverse: bool) -> bam::Record {
        let mut record = bam::Record::new();
        let seq = b"GATTACAGATTACA";
        let mut stored_seq = seq.to_vec();
        if reverse {
            stored_seq = stored_seq
                .into_iter()
                .rev()
                .map(crate::formatter::complement)
                .collect();
        }
        record.set(name, None, &stored_seq, &vec![35; seq.len()]);
        record.set_flags(if reverse { 4 | 16 } else { 4 });
        // CR = 30bp cell barcode + 10bp probe barcode; UR = 10bp UMI.
        for (tag, value) in [
            (b"CR", "AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTT"),
            (b"CY", "!!!!!!!!!!++++++++++5555555555IIIIIIIIII"),
            (b"UR", "ACGTACGTAC"),
            (b"UY", "JJJJJJJJJJ"),
            (b"CB", "CELL1_BC01"),
        ] {
            record
                .push_aux(tag, bam::record::Aux::String(value))
                .unwrap();
        }
        record
    }

    #[test]
    fn test_c6_cdna_auto_detect_layout_and_read_order() {
        let tempdir = tempfile::tempdir().unwrap();
        let bam_path = tempdir.path().join("c6_rna.bam");
        write_records_bam(
            &bam_path,
            &Header::new(),
            &[c6_cdna_record(b"r1", false), c6_cdna_record(b"r2", true)],
        );

        // Default auto: C6 cDNA + R2R1 (_1 = cDNA R2, _2 = CR[0..30]+UR+CR[30..40]).
        let mut args = crate::Args::try_parse_from([
            "bam2fastq",
            "-t",
            "2",
            "--no-compress",
            bam_path.to_str().unwrap(),
            tempdir.path().join("out_auto").to_str().unwrap(),
        ])
        .unwrap();
        crate::detection::resolve_format(&mut args).unwrap();
        assert_eq!(args.format, crate::BamFormat::C6Rna);
        assert_eq!(args.read_order, crate::ReadOrder::R2R1);

        let paths = super::go(args, Some(2)).unwrap();
        let expected_r1_seq = "AAAAAAAAAACCCCCCCCCCGGGGGGGGGGACGTACGTACTTTTTTTTTT";
        let expected_r1_qual = "!!!!!!!!!!++++++++++5555555555JJJJJJJJJJIIIIIIIIII";
        assert_eq!(
            read_fastq(&paths[0].0),
            "@r1/1\nGATTACAGATTACA\n+\nDDDDDDDDDDDDDD\n@r2/1\nGATTACAGATTACA\n+\nDDDDDDDDDDDDDD\n"
        );
        assert_eq!(
            read_fastq(&paths[0].1),
            format!(
                "@r1/2\n{expected_r1_seq}\n+\n{expected_r1_qual}\n@r2/2\n{expected_r1_seq}\n+\n{expected_r1_qual}\n"
            )
        );

        // Explicit --read-order R1R2 swaps _1 and _2.
        let args_r1r2 = crate::Args::try_parse_from([
            "bam2fastq",
            "-t",
            "2",
            "--no-compress",
            "--read-order",
            "R1R2",
            bam_path.to_str().unwrap(),
            tempdir.path().join("out_r1r2").to_str().unwrap(),
        ])
        .unwrap();
        let paths_r1r2 = super::go(args_r1r2, Some(2)).unwrap();
        assert_eq!(
            read_fastq(&paths_r1r2[0].0),
            format!(
                "@r1/1\n{expected_r1_seq}\n+\n{expected_r1_qual}\n@r2/1\n{expected_r1_seq}\n+\n{expected_r1_qual}\n"
            )
        );
        assert_eq!(
            read_fastq(&paths_r1r2[0].1),
            "@r1/2\nGATTACAGATTACA\n+\nDDDDDDDDDDDDDD\n@r2/2\nGATTACAGATTACA\n+\nDDDDDDDDDDDDDD\n"
        );

        // Mixed C4/C6 cDNA sample is rejected before creating output.
        let mixed_bam = tempdir.path().join("mixed.bam");
        let mut c4_rec = bam::Record::new();
        c4_rec.set(b"c4", None, b"ACGT", b"++++");
        c4_rec.set_flags(4);
        c4_rec
            .push_aux(b"CR", bam::record::Aux::String("ACGTACGTACGTACGTACGT"))
            .unwrap();
        c4_rec
            .push_aux(b"CY", bam::record::Aux::String("IIIIIIIIIIIIIIIIIIII"))
            .unwrap();
        c4_rec
            .push_aux(b"UR", bam::record::Aux::String("ACGTACGTAC"))
            .unwrap();
        c4_rec
            .push_aux(b"UY", bam::record::Aux::String("IIIIIIIIII"))
            .unwrap();
        write_records_bam(
            &mixed_bam,
            &Header::new(),
            &[c4_rec.clone(), c6_cdna_record(b"c6", false)],
        );
        let mixed_out = tempdir.path().join("mixed_out");
        let args_mixed = crate::Args::try_parse_from([
            "bam2fastq",
            bam_path_str(&mixed_bam),
            mixed_out.to_str().unwrap(),
        ])
        .unwrap();
        assert!(super::go(args_mixed, Some(2))
            .unwrap_err()
            .to_string()
            .contains("Mixed C4 and C6"));
        assert!(!mixed_out.exists());

        let mut records = vec![c4_rec; crate::detection::SAMPLE_RECORDS];
        records.push(c6_cdna_record(b"late_c6", false));
        write_records_bam(&mixed_bam, &Header::new(), &records);
        let mut args_mixed = crate::Args::try_parse_from([
            "bam2fastq",
            "-t",
            "2",
            "--no-compress",
            bam_path_str(&mixed_bam),
            mixed_out.to_str().unwrap(),
        ])
        .unwrap();
        let error = super::go(args_mixed.clone(), Some(2))
            .unwrap_err()
            .to_string();
        assert!(error.contains("Mixed C4 and C6") && error.contains("late_c6"));

        args_mixed.format = crate::BamFormat::C4Rna;
        args_mixed.outputpath = tempdir
            .path()
            .join("mixed_explicit")
            .to_str()
            .unwrap()
            .into();
        assert!(super::go(args_mixed, Some(2)).is_ok());
    }

    fn bam_path_str(p: &std::path::Path) -> &str {
        p.to_str().unwrap()
    }

    fn crispr_normal_record(name: &[u8]) -> bam::Record {
        let mut rec = bam::Record::new();
        rec.set(name, None, b"GTTTTAGAGCTAGAAATAGC", &[40; 20]);
        rec.set_flags(4);
        for (tag, val) in [
            (b"CR", "AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTT"),
            (b"CY", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII"),
            (b"UR", "ACGTACGTAC"),
            (b"UY", "JJJJJJJJJJ"),
            (
                b"1R",
                "AAAAAAAAAANNNCCCCCCCCCCNNNGGGGGGGGGGNNNNNNACGTACGTAC",
            ),
            (
                b"1Y",
                "IIIIIIIIII!!!++++++++++!!!5555555555!!!!!!JJJJJJJJJJ",
            ),
        ] {
            rec.push_aux(tag, bam::record::Aux::String(val)).unwrap();
        }
        rec
    }

    fn crispr_qcfail_record(name: &[u8]) -> bam::Record {
        let mut rec = bam::Record::new();
        rec.set(name, None, b"CCCCCCCCCCCCCCCCCCCC", &[30; 20]);
        rec.set_flags(4 | 0x200); // UNMAPPED | QCFAIL
        for (tag, val) in [(b"1R", "TTTTGGGGAAAACCCC"), (b"1Y", "################")] {
            rec.push_aux(tag, bam::record::Aux::String(val)).unwrap();
        }
        rec
    }

    #[test]
    fn test_crispr_bam_lossless_and_auto_detect() {
        for with_pg in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("crispr.bam");
            let mut header = Header::new();
            if with_pg {
                let mut pg = bam::header::HeaderRecord::new(b"PG");
                pg.push_tag(b"ID", "c4_crispr").push_tag(b"PN", "c4_crispr");
                header.push_record(&pg);
            }
            write_records_bam(
                &bam_path,
                &header,
                &[crispr_normal_record(b"ok"), crispr_qcfail_record(b"skip")],
            );

            let mut args = crate::Args::try_parse_from([
                "bam2fastq",
                "-t",
                "2",
                "--no-compress",
                bam_path_str(&bam_path),
                tempdir.path().join("out").to_str().unwrap(),
            ])
            .unwrap();
            crate::detection::resolve_format(&mut args).unwrap();
            assert_eq!(args.format, crate::BamFormat::Crispr);
            assert_eq!(args.read_order, crate::ReadOrder::R2R1);

            let paths = super::go(args, Some(2)).unwrap();
            assert_eq!(
                read_fastq(&paths[0].0),
                "@ok/1\nGTTTTAGAGCTAGAAATAGC\n+\nIIIIIIIIIIIIIIIIIIII\n@skip/1\nCCCCCCCCCCCCCCCCCCCC\n+\n????????????????????\n"
            );
            assert_eq!(
                read_fastq(&paths[0].1),
                "@ok/2\nAAAAAAAAAANNNCCCCCCCCCCNNNGGGGGGGGGGNNNNNNACGTACGTAC\n+\nIIIIIIIIII!!!++++++++++!!!5555555555!!!!!!JJJJJJJJJJ\n@skip/2\nTTTTGGGGAAAACCCC\n+\n################\n"
            );

            // Explicit R1R2 reverses them back to logical order.
            let args_r1r2 = crate::Args::try_parse_from([
                "bam2fastq",
                "--no-compress",
                "--read-order",
                "R1R2",
                bam_path_str(&bam_path),
                tempdir.path().join("out_r1r2").to_str().unwrap(),
            ])
            .unwrap();
            let paths_r1r2 = super::go(args_r1r2, Some(2)).unwrap();
            assert!(read_fastq(&paths_r1r2[0].0)
                .starts_with("@ok/1\nAAAAAAAAAANNNCCCCCCCCCCNNNGGGGGGGGGGNNNNNNACGTACGTAC\n"));
            assert!(read_fastq(&paths_r1r2[0].1).starts_with("@ok/2\nGTTTTAGAGCTAGAAATAGC\n"));
        }
    }

    #[test]
    fn test_atac_bam_paired_end_conversion_and_validation() {
        for with_header in [false, true] {
            let tempdir = tempfile::tempdir().unwrap();
            let bam_path = tempdir.path().join("atac.bam");
            let mut header = Header::new();
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", "chr1").push_tag(b"LN", 10000u32);
            header.push_record(&sq);
            if with_header {
                let mut pg = bam::header::HeaderRecord::new(b"PG");
                pg.push_tag(b"ID", "scATAC").push_tag(b"PN", "dnbc4tools");
                header.push_record(&pg);
                let mut rg = bam::header::HeaderRecord::new(b"RG");
                rg.push_tag(b"ID", "DNBelabC4").push_tag(b"LB", "scATAC");
                header.push_record(&rg);
            }

            // Pair 1: mapped (R1 forward, R2 reverse), plus Pair 2: unmapped pair.
            let mut p1_r1 = bam::Record::new();
            p1_r1.set(
                b"pair1",
                None,
                b"ACGTACGT",
                &[30, 31, 32, 33, 34, 35, 36, 37],
            );
            p1_r1.set_flags(1 | 2 | 64);
            p1_r1.set_tid(0);
            p1_r1.set_pos(100);
            p1_r1
                .push_aux(b"CR", bam::record::Aux::String("AAAACCCCGGGGTTTT"))
                .unwrap();
            p1_r1
                .push_aux(b"CY", bam::record::Aux::String("!!!!!!!!!!!!!!!!"))
                .unwrap();
            p1_r1
                .push_aux(b"CB", bam::record::Aux::String("CELL_DB1"))
                .unwrap();

            let mut p1_r2 = bam::Record::new();
            // Reverse complement of TTTTAAAA is TTTTAAAA; use asymmetric AACCGGTT (rc = AACCGGTT) -> use AAAAACGT (rc = ACGTTTTT)
            p1_r2.set(
                b"pair1",
                None,
                b"ACGTTTTT",
                &[10, 11, 12, 13, 14, 15, 16, 17],
            );
            p1_r2.set_flags(1 | 2 | 16 | 128);
            p1_r2.set_tid(0);
            p1_r2.set_pos(200);
            p1_r2
                .push_aux(b"CR", bam::record::Aux::String("AAAACCCCGGGGTTTT"))
                .unwrap();
            p1_r2
                .push_aux(b"CY", bam::record::Aux::String("!!!!!!!!!!!!!!!!"))
                .unwrap();

            write_records_bam(&bam_path, &header, &[p1_r1, p1_r2]);

            let mut args = crate::Args::try_parse_from([
                "bam2fastq",
                "-t",
                "2",
                "--no-compress",
                bam_path_str(&bam_path),
                tempdir.path().join("out").to_str().unwrap(),
            ])
            .unwrap();
            crate::detection::resolve_format(&mut args).unwrap();
            assert_eq!(args.format, crate::BamFormat::Atac);
            assert_eq!(args.read_order, crate::ReadOrder::R1R2);

            let paths = super::go(args, Some(2)).unwrap();
            assert_eq!(
                read_fastq(&paths[0].0),
                "@pair1/1\nAAAACCCCGGGGTTTTACGTACGT\n+\n!!!!!!!!!!!!!!!!?@ABCDEF\n"
            );
            assert_eq!(read_fastq(&paths[0].1), "@pair1/2\nAAAAACGT\n+\n210/.-,+\n");
        }

        // Reject missing CY on ATAC R1.
        let tempdir = tempfile::tempdir().unwrap();
        let bad_bam = tempdir.path().join("bad_atac.bam");
        let mut r1 = bam::Record::new();
        r1.set(b"bad", None, b"ACGT", &[30; 4]);
        r1.set_flags(1 | 64);
        r1.push_aux(b"CR", bam::record::Aux::String("AAAA"))
            .unwrap();
        let mut r2 = bam::Record::new();
        r2.set(b"bad", None, b"TGCA", &[30; 4]);
        r2.set_flags(1 | 128);
        write_records_bam(&bad_bam, &Header::new(), &[r1, r2]);
        let args = crate::Args::try_parse_from([
            "bam2fastq",
            "--format",
            "atac",
            "--no-compress",
            bam_path_str(&bad_bam),
            tempdir.path().join("bad_out").to_str().unwrap(),
        ])
        .unwrap();
        assert!(super::go(args, Some(2))
            .unwrap_err()
            .to_string()
            .contains("CY"));
    }

    #[test]
    fn test_option_validation_for_new_modes() {
        for option in ["--locus", "--bx-list"] {
            let mut argv = vec!["bam2fastq", "--format", "crispr"];
            if option == "--locus" {
                argv.extend(["--locus", "chr1:0-10"]);
            } else {
                argv.extend(["--bx-list", "barcodes.txt"]);
            }
            argv.extend(["missing.bam", "out"]);
            let args = crate::Args::try_parse_from(argv).unwrap();
            assert!(super::go(args, None)
                .unwrap_err()
                .to_string()
                .contains(option));
        }
    }
}
