//! Generate deterministic synthetic BAMs; these are not biological benchmarks.
use anyhow::{bail, Result};
use rust_htslib::bam::{self, header::HeaderRecord, record::Aux, Header, Record};

fn make_record(i: usize, second: bool, paired: bool, c6: bool) -> Result<Record> {
    let mut state = (i as u64 + 1) * 7919 + u64::from(second);
    let mut sequence = Vec::with_capacity(100);
    let mut quality = Vec::with_capacity(100);
    for _ in 0..100 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        sequence.push(b"ACGT"[(state & 3) as usize]);
        quality.push((state % 30 + 10) as u8);
    }
    let mut record = Record::new();
    record.set(format!("read{i:09}").as_bytes(), None, &sequence, &quality);
    record.set_flags(
        4 | if paired {
            1 | if second { 128 } else { 64 }
        } else {
            0
        },
    );
    record.set_tid(-1);
    record.set_pos(-1);
    record.set_mtid(-1);
    record.set_mpos(-1);
    if !second {
        let barcode = if c6 {
            "ACGTACGTACTTGGTTGGTTCCCCCCCCCC"
        } else {
            "ACGTACGTACTTGGTTGGTT"
        };
        record.push_aux(b"CR", Aux::String(barcode))?;
        record.push_aux(b"CY", Aux::String(&"I".repeat(barcode.len())))?;
        record.push_aux(b"UR", Aux::String("GGCCAATTGG"))?;
        record.push_aux(b"UY", Aux::String("IIIIIIIIII"))?;
        if c6 {
            record.push_aux(b"OR", Aux::String("ACGTACGTACTTGGTTGGTTCCCCCCCCCC"))?;
            record.push_aux(b"OY", Aux::String(&"I".repeat(30)))?;
            record.push_aux(b"U2", Aux::String(std::str::from_utf8(&sequence[..10])?))?;
            let q: Vec<_> = quality[..10].iter().map(|q| q + 33).collect();
            record.push_aux(b"Y2", Aux::String(std::str::from_utf8(&q)?))?;
        }
    }
    Ok(record)
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 4 {
        bail!(
            "Usage: generate_benchmark_bam OUTPUT MODE FRAGMENTS (MODE: single|paired|distant|c6)"
        );
    }
    let mode = args[2].as_str();
    if !["single", "paired", "distant", "c6"].contains(&mode) {
        bail!("Unknown mode");
    }
    let count: usize = args[3].parse()?;
    let mut header = Header::new();
    if mode == "c6" {
        header.push_record(
            HeaderRecord::new(b"PG")
                .push_tag(b"ID", "c4_oligo")
                .push_tag(b"PN", "c4_oligo"),
        );
    }
    let mut writer = bam::Writer::from_path(&args[1], &header, bam::Format::Bam)?;
    writer.set_threads(2)?;
    let paired = mode == "paired" || mode == "distant";
    for i in 0..count {
        writer.write(&make_record(i, false, paired, mode == "c6")?)?;
        if mode == "paired" {
            writer.write(&make_record(i, true, true, false)?)?;
        }
    }
    if mode == "distant" {
        for i in 0..count {
            writer.write(&make_record(i, true, true, false)?)?;
        }
    }
    Ok(())
}
