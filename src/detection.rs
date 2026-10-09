//! Resolve library and oligo layout from BAM metadata and a bounded sample.

use crate::formatter::FormatBamRecords;
use crate::{Args, LibraryType, OligoLayout};
use anyhow::{anyhow, Context, Error};
use rust_htslib::bam::{self, Read};

const SAMPLE_RECORDS: usize = 1_000;

pub struct DetectedInput {
    pub records: Vec<bam::Record>,
    pub paired: bool,
}

#[cfg(test)]
pub fn resolve_format(args: &mut Args) -> Result<(), Error> {
    let mut reader = bam::Reader::from_path(&args.bam)?;
    prepare(args, &mut reader)?;
    Ok(())
}

/// Sample and replay the same reader; never discard the sampled primary reads.
pub fn prepare<R: Read>(args: &mut Args, reader: &mut R) -> Result<DetectedInput, Error> {
    let explicit_layout = matches!(args.oligo_layout, Some(OligoLayout::C4 | OligoLayout::C6));
    if (args.library_type == LibraryType::Cdna && !args.auto_detect)
        || (args.library_type == LibraryType::Oligo && explicit_layout)
    {
        return Ok(DetectedInput {
            records: Vec::new(),
            paired: false,
        });
    }
    let header = std::str::from_utf8(reader.header().as_bytes())?;
    let oligo_program = header
        .lines()
        .filter(|line| line.starts_with("@PG\t"))
        .any(|line| {
            line.split('\t').any(|field| {
                field == "PN:c4_oligo"
                    || field == "ID:c4_oligo"
                    || field.strip_prefix("ID:c4_oligo.").is_some_and(|suffix| {
                        !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit())
                    })
            })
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
    let paired = args.auto_detect
        && !records.is_empty()
        && records.iter().filter(|rec| rec.is_paired()).count() * 2 > records.len();

    if args.library_type == LibraryType::Auto {
        let oligo_tags = records.iter().any(|rec| {
            [b"OR", b"OY", b"OB", b"U2", b"Y2"]
                .iter()
                .any(|tag| rec.aux(*tag).is_ok())
        });
        args.library_type = if oligo_program || oligo_tags {
            println!(
                "Auto-detected library: oligo ({})",
                if oligo_program {
                    "c4_oligo @PG"
                } else {
                    "oligo-specific BAM tags"
                }
            );
            LibraryType::Oligo
        } else {
            println!(
                "Selected library: cDNA (fallback: no oligo-specific metadata/tags in the sample)"
            );
            LibraryType::Cdna
        };
    }
    if args.library_type != LibraryType::Oligo
        || matches!(args.oligo_layout, Some(OligoLayout::C4 | OligoLayout::C6))
    {
        return Ok(DetectedInput { records, paired });
    }

    let has_double_umi = |rec: &bam::Record| rec.aux(b"U2").is_ok() || rec.aux(b"Y2").is_ok();
    let double_count = records.iter().filter(|rec| has_double_umi(rec)).count();
    args.oligo_layout = Some(if double_count == 0 {
        println!("Auto-detected oligo layout: c4 (no second-UMI tags in the sample)");
        OligoLayout::C4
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
        println!("Auto-detected oligo layout: c6 (inferred from tags and R2; assumes the C6 convention that UR/UY comes from R1)");
        OligoLayout::C6
    });
    Ok(DetectedInput { records, paired })
}
