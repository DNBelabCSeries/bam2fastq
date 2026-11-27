//! Resolve BAM format and read order from metadata and a bounded sample.

use crate::formatter::FormatBamRecords;
use crate::{Args, BamFormat, ReadOrder};
use anyhow::{anyhow, Context, Error};
use rust_htslib::bam::{self, record::Aux, Read};

pub(crate) const SAMPLE_RECORDS: usize = 1_000;

pub struct DetectedInput {
    pub records: Vec<bam::Record>,
    pub paired: bool,
    pub reject_c6_cdna: bool,
}

#[cfg(test)]
pub fn resolve_format(args: &mut Args) -> Result<(), Error> {
    let mut reader = bam::Reader::from_path(&args.bam)?;
    prepare(args, &mut reader)?;
    Ok(())
}

fn resolve_read_order(args: &mut Args) {
    if args.read_order == ReadOrder::Auto {
        args.read_order = match args.format {
            BamFormat::C6Rna | BamFormat::C6Oligo | BamFormat::Crispr => ReadOrder::R2R1,
            _ => ReadOrder::R1R2,
        };
    }
}

fn pg_matches_tool(line: &str, tool: &str) -> bool {
    let pn = format!("PN:{tool}");
    let id = format!("ID:{tool}");
    let id_dot = format!("ID:{tool}.");
    line.split('\t').any(|field| {
        field == pn
            || field == id
            || field.strip_prefix(&id_dot).is_some_and(|suffix| {
                !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit())
            })
    })
}

/// Sample and replay the same reader; never discard the sampled primary reads.
pub fn prepare<R: Read>(args: &mut Args, reader: &mut R) -> Result<DetectedInput, Error> {
    if matches!(
        args.format,
        BamFormat::C6Rna
            | BamFormat::C4Oligo
            | BamFormat::C6Oligo
            | BamFormat::Atac
            | BamFormat::Crispr
    ) {
        resolve_read_order(args);
        return Ok(DetectedInput {
            records: Vec::new(),
            paired: false,
            reject_c6_cdna: false,
        });
    }
    let header = std::str::from_utf8(reader.header().as_bytes())?;
    let oligo_program = header
        .lines()
        .filter(|line| line.starts_with("@PG\t"))
        .any(|line| pg_matches_tool(line, "c4_oligo"));
    let crispr_program = header
        .lines()
        .filter(|line| line.starts_with("@PG\t"))
        .any(|line| pg_matches_tool(line, "c4_crispr"));
    let atac_header = header.lines().any(|line| {
        (line.starts_with("@PG\t")
            && line
                .split('\t')
                .any(|f| f == "ID:scATAC" || f == "PN:chromap"))
            || (line.starts_with("@RG\t") && line.split('\t').any(|f| f == "LB:scATAC"))
    });

    let records: Vec<_> = reader
        .records()
        .filter(|result| {
            result
                .as_ref()
                .map_or(true, |rec| !rec.is_secondary() && !rec.is_supplementary())
        })
        .take(SAMPLE_RECORDS)
        .collect::<Result<_, _>>()?;
    let paired = !records.is_empty()
        && records.iter().filter(|rec| rec.is_paired()).count() * 2 > records.len();

    let auto_format = args.format == BamFormat::Auto;
    if auto_format {
        let oligo_tags = records.iter().any(|rec| {
            [b"OR", b"OY", b"OB", b"U2", b"Y2"]
                .iter()
                .any(|tag| rec.aux(*tag).is_ok())
        });
        let crispr_tags = !records.is_empty()
            && records.iter().all(|rec| {
                !rec.is_paired()
                    && rec.is_unmapped()
                    && matches!(rec.aux(b"1R"), Ok(Aux::String(_)))
                    && matches!(rec.aux(b"1Y"), Ok(Aux::String(_)))
            });
        let atac_tags = paired
            && records
                .iter()
                .any(|rec| rec.aux(b"CR").is_ok() && rec.aux(b"CY").is_ok())
            && records
                .iter()
                .all(|rec| rec.aux(b"UR").is_err() && rec.aux(b"UY").is_err());

        args.format = if oligo_program || oligo_tags {
            println!(
                "Auto-detected library: oligo ({})",
                if oligo_program {
                    "c4_oligo @PG"
                } else {
                    "oligo-specific BAM tags"
                }
            );
            let has_double_umi =
                |rec: &bam::Record| rec.aux(b"U2").is_ok() || rec.aux(b"Y2").is_ok();
            let double_count = records.iter().filter(|rec| has_double_umi(rec)).count();
            if double_count == 0 {
                println!("Auto-detected format: c4-oligo (no second-UMI tags in the sample)");
                BamFormat::C4Oligo
            } else {
                if double_count != records.len() {
                    return Err(anyhow!("Mixed single- and double-UMI oligo records in detection sample; split the BAM by layout before conversion"));
                }
                let formatter = FormatBamRecords::oligo_c6head(reader);
                for rec in &records {
                    formatter.format_read(rec).context(
                        "Double-UMI BAM does not match the supported C6 layout (CR=30, UR/U2=10, U2/Y2 at R2 bases 1-10)"
                    )?;
                }
                println!("Auto-detected format: c6-oligo (inferred from tags and R2; assumes UR/UY comes from R1)");
                BamFormat::C6Oligo
            }
        } else if crispr_program || crispr_tags {
            println!(
                "Auto-detected format: crispr ({})",
                if crispr_program {
                    "c4_crispr @PG"
                } else {
                    "1R/1Y tags on unpaired unmapped reads"
                }
            );
            BamFormat::Crispr
        } else if atac_header || atac_tags {
            if !records.is_empty() && !paired {
                return Err(anyhow!("ATAC mode requires paired-end BAM records"));
            }
            println!(
                "Auto-detected format: atac ({})",
                if atac_header {
                    "scATAC/chromap header"
                } else {
                    "paired-end CR/CY tags without UR/UY"
                }
            );
            BamFormat::Atac
        } else if paired {
            println!("Selected format: c4-rna (paired-end)");
            BamFormat::C4Rna
        } else {
            let c6_count = records
                .iter()
                .filter(|rec| FormatBamRecords::has_c6_cdna_tags(rec))
                .count();
            if !records.is_empty() && c6_count == records.len() {
                let formatter = FormatBamRecords::c6_cdna_head(reader);
                for rec in &records {
                    formatter.format_read(rec).context(
                        "cDNA BAM does not match the supported C6 layout (CR=40, UR=10)",
                    )?;
                }
                println!("Auto-detected format: c6-rna (CR=40, UR=10)");
                BamFormat::C6Rna
            } else if c6_count > 0 {
                return Err(anyhow!(
                    "Mixed C4 and C6 cDNA records in detection sample; split the BAM or pass --format explicitly"
                ));
            } else {
                println!("Selected format: c4-rna (fallback)");
                BamFormat::C4Rna
            }
        };
    }

    resolve_read_order(args);
    Ok(DetectedInput {
        records,
        paired,
        reject_c6_cdna: auto_format && args.format == BamFormat::C4Rna && !paired,
    })
}
