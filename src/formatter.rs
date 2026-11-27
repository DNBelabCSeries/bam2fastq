//! formatter.rs — BAM → FASTQ record conversion
//!
//! Contains all core data types and the `FormatBamRecords` struct that handles
//! reading BAM tags and sequences and producing `FqRecord` / `SerFq` outputs.

use anyhow::{anyhow, Error};
use once_cell::sync::Lazy;
use regex::Regex;
use rust_htslib::bam::record::{Aux, Record};
use rust_htslib::bam::{self};
use serde::{Deserialize, Serialize};
use shardio::SortKey;
use std::{borrow::Cow, collections::HashMap, str, str::FromStr};

// ─── Public type aliases ───────────────────────────────────────────────────

pub type Rg = (String, u32);

pub type OutPaths = (
    std::path::PathBuf,
    std::path::PathBuf,
    Option<std::path::PathBuf>,
    Option<std::path::PathBuf>,
);

pub type FormattedReadPair = (
    Option<Rg>,
    FqRecord,
    FqRecord,
    Option<FqRecord>,
    Option<FqRecord>,
);

// ─── Core data structures ──────────────────────────────────────────────────

/// A single FASTQ record (header, sequence, quality).
#[derive(Serialize, Deserialize, Debug, PartialEq, Eq, PartialOrd, Ord, Clone)]
pub struct FqRecord {
    #[serde(with = "serde_bytes")]
    pub head: Vec<u8>,
    #[serde(with = "serde_bytes")]
    pub seq: Vec<u8>,
    #[serde(with = "serde_bytes")]
    pub qual: Vec<u8>,
}

/// Whether a BAM record is the original R1 or R2 in a pair.
#[derive(Serialize, Deserialize, Debug, PartialEq, Eq, PartialOrd, Ord, Clone, Copy)]
pub enum ReadNum {
    R1,
    R2,
}

/// Serialised FASTQ read, stored in the shardio shard for paired-end matching.
#[derive(Serialize, Deserialize, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct SerFq {
    pub read_group: Option<Rg>,
    #[serde(with = "serde_bytes")]
    pub header_key: Vec<u8>,
    pub rec: FqRecord,
    pub read_num: ReadNum,
    pub i1: Option<FqRecord>,
    pub i2: Option<FqRecord>,
}

/// Sort key for shardio: sort by QNAME byte string.
pub struct SerFqSort;

impl SortKey<SerFq> for SerFqSort {
    type Key = Vec<u8>;
    fn sort_key(t: &SerFq) -> Cow<'_, Vec<u8>> {
        Cow::Borrowed(&t.header_key)
    }
}

/// BAM library format / reconstruction rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FormatKind {
    CdnaC4,
    CdnaC6,
    OligoC4,
    OligoC6,
    Atac,
    Crispr,
}

/// One entry in a read spec: either BAM tags, a tag slice, N padding, or the raw read sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SpecEntry {
    Tags(String, String),
    /// Both tags must exist and contain matching sequence/quality lengths.
    RequiredTags(String, String),
    /// Slice `[start..end)` of a required tag pair whose total length must equal `expected_len`.
    RequiredTagSlice {
        seq_tag: String,
        qual_tag: String,
        start: usize,
        end: usize,
        expected_len: usize,
    },
    #[allow(dead_code)]
    Ns(usize),
    Read,
}

/// Holds all configuration needed to convert BAM records to FASTQ records.
#[derive(Debug, Clone)]
pub struct FormatBamRecords {
    pub kind: FormatKind,
    pub swap_r1_r2: bool,
    pub reject_c6_cdna: bool,
    pub rg_spec: HashMap<String, Rg>,
    pub r1_spec: Vec<SpecEntry>,
    pub r2_spec: Vec<SpecEntry>,
    pub i1_spec: Vec<SpecEntry>,
    pub i2_spec: Vec<SpecEntry>,
    pub rename: Option<Vec<String>>,
    pub order: [u32; 4],
}

// ─── Complement lookup table ───────────────────────────────────────────────

/// 256-element lookup table for fast nucleotide complement calculation.
static COMPLEMENT_LUT: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b't';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'g';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'c';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'a';
    lut[b'N' as usize] = b'N';
    lut[b'n' as usize] = b'n';
    // BAM also encodes IUPAC ambiguity bases; preserve them on reverse reads.
    let bases = b"MRWSYKVHDBmrwsykvhdb";
    let complements = b"KYWSRMBDHVkywsrmbdhv";
    let mut i = 0;
    while i < bases.len() {
        lut[bases[i] as usize] = complements[i];
        i += 1;
    }
    lut[b'=' as usize] = b'=';
    lut
};

#[inline(always)]
pub fn complement(b: u8) -> u8 {
    COMPLEMENT_LUT[b as usize]
}

/// Regex to parse lane numbers from RG IDs like "SAMPLENAME:1-ABCDEF".
pub static RG_REGEX: Lazy<Regex> = Lazy::new(|| Regex::new(r"^([0-9]+)-[0-9A-F]+$").unwrap());

// ─── FormatBamRecords implementation ──────────────────────────────────────

impl FormatBamRecords {
    /// c4_oligo stores one unpaired R2 record per fragment. Only the raw
    /// cell-barcode segments of R1 are retained in CR/CY; the UMI is not
    /// appended because it can originate from either read.
    pub fn oligohead<R: bam::Read>(reader: &R) -> FormatBamRecords {
        FormatBamRecords {
            kind: FormatKind::OligoC4,
            swap_r1_r2: false,
            reject_c6_cdna: false,
            rg_spec: Self::parse_rgs(reader),
            r1_spec: vec![SpecEntry::RequiredTags("CR".into(), "CY".into())],
            r2_spec: vec![SpecEntry::Read],
            i1_spec: vec![],
            i2_spec: vec![],
            rename: None,
            order: [1, 2, 0, 0],
        }
    }

    pub fn is_unpaired_only(&self) -> bool {
        matches!(
            self.kind,
            FormatKind::CdnaC6 | FormatKind::OligoC4 | FormatKind::OligoC6 | FormatKind::Crispr
        )
    }

    pub fn is_oligo(&self) -> bool {
        matches!(self.kind, FormatKind::OligoC4 | FormatKind::OligoC6)
    }

    /// C6 has three ten-base cell-barcode segments and a ten-base R1 UMI.
    /// R2 is already complete, including its second UMI at bases 1–10.
    pub fn oligo_c6head<R: bam::Read>(reader: &R) -> FormatBamRecords {
        let mut formatter = Self::oligohead(reader);
        formatter.kind = FormatKind::OligoC6;
        formatter
            .r1_spec
            .push(SpecEntry::RequiredTags("UR".into(), "UY".into()));
        formatter
    }

    fn is_c6_oligo(&self) -> bool {
        self.kind == FormatKind::OligoC6
    }

    pub fn with_swap_r1_r2(mut self, swap: bool) -> Self {
        self.swap_r1_r2 = swap;
        self
    }

    fn required_tag_pair<'a>(
        rec: &'a Record,
        seq_tag: &str,
        qual_tag: &str,
    ) -> Result<(&'a [u8], &'a [u8]), Error> {
        let get = |tag: &str| -> Result<&'a [u8], Error> {
            match rec.aux(tag.as_bytes()) {
                Ok(Aux::String(value)) => Ok(value.as_bytes()),
                _ => Err(anyhow!(
                    "Missing or invalid string tag {} on read {}",
                    tag,
                    String::from_utf8_lossy(rec.qname())
                )),
            }
        };
        let seq = get(seq_tag)?;
        let qual = get(qual_tag)?;
        if seq.is_empty() || seq.len() != qual.len() {
            return Err(anyhow!(
                "Invalid tags {}/{} on read {}: sequences and qualities must be nonempty and have equal lengths",
                seq_tag, qual_tag, String::from_utf8_lossy(rec.qname())
            ));
        }
        if qual.iter().any(|&q| !(33..=126).contains(&q)) {
            return Err(anyhow!(
                "Invalid FASTQ quality in tag {} on read {}",
                qual_tag,
                String::from_utf8_lossy(rec.qname())
            ));
        }
        Ok((seq, qual))
    }

    pub fn c4head_with_pairing<R: bam::Read>(reader: &R, paired: bool) -> FormatBamRecords {
        let mut r1_spec = vec![
            SpecEntry::Tags("CR".into(), "CY".into()),
            SpecEntry::Tags("UR".into(), "UY".into()),
        ];
        if paired {
            r1_spec.push(SpecEntry::Read);
        }
        FormatBamRecords {
            kind: FormatKind::CdnaC4,
            swap_r1_r2: false,
            reject_c6_cdna: false,
            rg_spec: Self::parse_rgs(reader),
            r1_spec,
            r2_spec: vec![SpecEntry::Read],
            i1_spec: vec![],
            i2_spec: vec![],
            rename: None,
            order: [1, 2, 0, 0],
        }
    }

    pub fn has_c6_cdna_tags(rec: &Record) -> bool {
        matches!(rec.aux(b"CR"), Ok(Aux::String(s)) if s.len() == 40)
            && matches!(rec.aux(b"UR"), Ok(Aux::String(s)) if s.len() == 10)
    }

    /// C6 cDNA BAM stores CR (30bp CB + 10bp ProbeBC) and UR (10bp UMI);
    /// reconstruct compact C6 darkreaction R1 = CR[0..30] + UR(10) + CR[30..40].
    pub fn c6_cdna_head<R: bam::Read>(reader: &R) -> FormatBamRecords {
        FormatBamRecords {
            kind: FormatKind::CdnaC6,
            swap_r1_r2: false,
            reject_c6_cdna: false,
            rg_spec: Self::parse_rgs(reader),
            r1_spec: vec![
                SpecEntry::RequiredTagSlice {
                    seq_tag: "CR".into(),
                    qual_tag: "CY".into(),
                    start: 0,
                    end: 30,
                    expected_len: 40,
                },
                SpecEntry::RequiredTagSlice {
                    seq_tag: "UR".into(),
                    qual_tag: "UY".into(),
                    start: 0,
                    end: 10,
                    expected_len: 10,
                },
                SpecEntry::RequiredTagSlice {
                    seq_tag: "CR".into(),
                    qual_tag: "CY".into(),
                    start: 30,
                    end: 40,
                    expected_len: 40,
                },
            ],
            r2_spec: vec![SpecEntry::Read],
            i1_spec: vec![],
            i2_spec: vec![],
            rename: None,
            order: [1, 2, 0, 0],
        }
    }

    /// CRISPR BAM stores full original R1 in 1R/1Y and R2 (guide read) in SEQ/QUAL.
    pub fn crispr_head<R: bam::Read>(reader: &R) -> FormatBamRecords {
        FormatBamRecords {
            kind: FormatKind::Crispr,
            swap_r1_r2: false,
            reject_c6_cdna: false,
            rg_spec: Self::parse_rgs(reader),
            r1_spec: vec![SpecEntry::RequiredTags("1R".into(), "1Y".into())],
            r2_spec: vec![SpecEntry::Read],
            i1_spec: vec![],
            i2_spec: vec![],
            rename: None,
            order: [1, 2, 0, 0],
        }
    }

    /// ATAC BAM (custom chromap) is paired-end with CR/CY tags and untrimmed genomic reads.
    pub fn atac_head<R: bam::Read>(reader: &R) -> FormatBamRecords {
        FormatBamRecords {
            kind: FormatKind::Atac,
            swap_r1_r2: false,
            reject_c6_cdna: false,
            rg_spec: Self::parse_rgs(reader),
            r1_spec: vec![
                SpecEntry::RequiredTags("CR".into(), "CY".into()),
                SpecEntry::Read,
            ],
            r2_spec: vec![SpecEntry::Read],
            i1_spec: vec![],
            i2_spec: vec![],
            rename: None,
            order: [1, 2, 0, 0],
        }
    }

    fn parse_rgs<R: bam::Read>(reader: &R) -> HashMap<String, Rg> {
        let text = match std::str::from_utf8(reader.header().as_bytes()) {
            Ok(t) => t,
            Err(_) => return HashMap::new(),
        };

        let mut rg_items = text
            .lines()
            .filter(|l| l.starts_with("@RG"))
            .filter_map(Self::parse_rg_line)
            .collect::<HashMap<_, _>>();

        if rg_items.is_empty() {
            let name = "bam2fastq_output".to_string();
            rg_items.insert(name.clone(), (name, 1));
        }
        rg_items
    }

    fn parse_rg_line(line: &str) -> Option<(String, (String, u32))> {
        let mut entries = line.split('\t');
        entries.next()?; // consume @RG

        let tags = entries
            .map(|entry| {
                entry
                    .split_once(':')
                    .ok_or_else(|| anyhow!("Invalid RG entry format"))
            })
            .collect::<Result<HashMap<_, _>, _>>()
            .ok()?;

        let v = tags.get("ID")?;
        let (rg, lane) = v.rsplit_once(':')?;

        match u32::from_str(lane) {
            Ok(n) => Some((v.to_string(), (rg.to_string(), n))),
            Err(_) => {
                let cap = RG_REGEX.captures(lane)?;
                let lane_u32 = u32::from_str(cap.get(1)?.as_str()).ok()?;
                Some((v.to_string(), (rg.to_string(), lane_u32)))
            }
        }
    }

    fn try_get_rg(&self, rec: &Record) -> Option<Rg> {
        match rec.aux(b"RG") {
            Ok(Aux::String(s)) => self.rg_spec.get(s).cloned(),
            Ok(..) => {
                eprintln!(
                    "invalid type of RG header. record: {}",
                    str::from_utf8(rec.qname()).unwrap_or("invalid UTF-8")
                );
                None
            }
            Err(_) => None,
        }
    }

    pub fn find_rg(&self, rec: &Record) -> Option<Rg> {
        let main_rg_tag = self.try_get_rg(rec);
        if main_rg_tag.is_some() {
            return main_rg_tag;
        }

        let emit = |tag: &[u8]| {
            let corrected_bc = str::from_utf8(tag).ok()?;
            let mut parts = corrected_bc.split('-');
            let _ = parts.next();
            match parts.next() {
                Some(v) if u32::from_str(v).is_ok() => {
                    self.rg_spec.get("bam2fastq_output").cloned()
                }
                _ => None,
            }
        };

        if let Ok(Aux::String(s)) = rec.aux(b"CB") {
            return emit(s.as_bytes());
        }
        if let Ok(Aux::String(s)) = rec.aux(b"BX") {
            return emit(s.as_bytes());
        }
        None
    }

    /// Convert a BAM record to a `SerFq` (for internal paired-end caching).
    pub fn bam_rec_to_ser(&self, rec: &Record) -> Result<SerFq, Error> {
        let (read_num, spec, index) = match (rec.is_first_in_template(), rec.is_last_in_template())
        {
            (true, false) => (ReadNum::R1, &self.r1_spec, 0),
            (false, true) => (ReadNum::R2, &self.r2_spec, 1),
            (first, last) => {
                return Err(anyhow!(
                    "Not a valid read pair: is_first={first}, is_last={last}"
                ));
            }
        };
        let output_index = if self.swap_r1_r2 { 1 - index } else { index };
        let is_r1 = read_num == ReadNum::R1;
        Ok(SerFq {
            header_key: rec.qname().to_vec(),
            read_group: if is_r1 { self.find_rg(rec) } else { None },
            read_num,
            rec: self.bam_rec_to_fq(rec, spec, self.order[output_index])?,
            i1: if is_r1 && !self.i1_spec.is_empty() {
                Some(self.bam_rec_to_fq(rec, &self.i1_spec, self.order[2])?)
            } else {
                None
            },
            i2: if is_r1 && !self.i2_spec.is_empty() {
                Some(self.bam_rec_to_fq(rec, &self.i2_spec, self.order[3])?)
            } else {
                None
            },
        })
    }

    fn fetch_tag(rec: &Record, tag: &str, last_tag: bool, dest: &mut Vec<u8>) -> Result<(), Error> {
        match rec.aux(tag.as_bytes()) {
            Ok(Aux::String(s)) => dest.extend_from_slice(s.as_bytes()),
            Ok(Aux::Char(c)) => dest.push(c),
            Err(_) => {
                if last_tag {
                    return Ok(());
                }
                return Err(anyhow!(
                    "BAM record missing tag: {:?} on read {:?}. \
                     Check that the BAM matches the selected library format.",
                    tag,
                    str::from_utf8(rec.qname())
                        .map_err(|e| anyhow!("Invalid read name UTF-8: {}", e))?
                ));
            }
            Ok(tag_val) => {
                return Err(anyhow!(
                    "Invalid BAM record: read: {:?} unexpected tag type. \
                     Expected string for {:?}, got {:?}.",
                    str::from_utf8(rec.qname()).unwrap_or("?"),
                    tag,
                    tag_val
                ));
            }
        }
        Ok(())
    }

    /// Convert a BAM record to an `FqRecord` ready to be written.
    pub fn bam_rec_to_fq(
        &self,
        rec: &Record,
        spec: &[SpecEntry],
        read_number: u32,
    ) -> Result<FqRecord, Error> {
        if self.is_unpaired_only() && rec.is_paired() {
            if self.is_oligo() {
                return Err(anyhow!(
                    "Oligo mode expects one unpaired R2 BAM record per fragment, but read {} is paired",
                    String::from_utf8_lossy(rec.qname())
                ));
            }
            return Err(anyhow!(
                "{:?} mode expects unpaired BAM records, but read {} is paired",
                self.kind,
                String::from_utf8_lossy(rec.qname())
            ));
        }
        let qname = rec.qname();
        let base_name = qname
            .strip_suffix(b"/1")
            .or_else(|| qname.strip_suffix(b"/2"))
            .unwrap_or(qname);

        // Pre-allocate header: qname + "/" + single digit
        let mut head = Vec::with_capacity(base_name.len() + 2);
        head.extend_from_slice(base_name);
        head.push(b'/');
        head.push(b'0' + (read_number as u8));

        let capacity = if spec.contains(&SpecEntry::Read) {
            rec.seq_len() + 64
        } else {
            64
        };
        let mut read = Vec::with_capacity(capacity);
        let mut qv = Vec::with_capacity(capacity);

        for (idx, item) in spec.iter().enumerate() {
            let last_item = idx == spec.len() - 1;

            match *item {
                SpecEntry::Tags(ref read_tag, ref qv_tag) => {
                    Self::fetch_tag(rec, read_tag, last_item, &mut read)?;
                    Self::fetch_tag(rec, qv_tag, last_item, &mut qv)?;
                }
                SpecEntry::RequiredTags(ref read_tag, ref qv_tag) => {
                    let (seq, qual) = Self::required_tag_pair(rec, read_tag, qv_tag)?;
                    read.extend_from_slice(seq);
                    qv.extend_from_slice(qual);
                }
                SpecEntry::RequiredTagSlice {
                    ref seq_tag,
                    ref qual_tag,
                    start,
                    end,
                    expected_len,
                } => {
                    let (seq, qual) = Self::required_tag_pair(rec, seq_tag, qual_tag)?;
                    if seq.len() != expected_len {
                        return Err(anyhow!(
                            "Tag {} on read {} must have length {}, got {}",
                            seq_tag,
                            String::from_utf8_lossy(rec.qname()),
                            expected_len,
                            seq.len()
                        ));
                    }
                    read.extend_from_slice(&seq[start..end]);
                    qv.extend_from_slice(&qual[start..end]);
                }
                SpecEntry::Ns(len) => {
                    for _ in 0..len {
                        read.push(b'N');
                        qv.push(b'J');
                    }
                }
                SpecEntry::Read => {
                    if rec.seq_len() == 0 || rec.qual().iter().any(|&q| q > 93) {
                        return Err(anyhow!(
                            "R2 sequence or FASTQ quality is missing or invalid on read {}",
                            String::from_utf8_lossy(rec.qname())
                        ));
                    }
                    let seq = rec.seq();
                    let qual = rec.qual();
                    if rec.is_reverse() {
                        read.extend((0..seq.len()).rev().map(|i| complement(seq[i])));
                        qv.extend(qual.iter().rev().map(|&q| q + 33));
                    } else {
                        read.extend((0..seq.len()).map(|i| seq[i]));
                        qv.extend(qual.iter().map(|&q| q + 33));
                    }
                }
            }
        }

        if read.is_empty() || read.len() != qv.len() || qv.iter().any(|&q| !(33..=126).contains(&q))
        {
            return Err(anyhow!(
                "Invalid FASTQ sequence/quality lengths or qualities on read {}",
                String::from_utf8_lossy(rec.qname())
            ));
        }
        Ok(FqRecord {
            head,
            seq: read,
            qual: qv,
        })
    }

    pub fn format_read_pair(
        &self,
        r1_rec: &Record,
        r2_rec: &Record,
    ) -> Result<FormattedReadPair, Error> {
        let r1_num = if self.swap_r1_r2 {
            self.order[1]
        } else {
            self.order[0]
        };
        let r2_num = if self.swap_r1_r2 {
            self.order[0]
        } else {
            self.order[1]
        };
        let logical_r1 = self.bam_rec_to_fq(r1_rec, &self.r1_spec, r1_num)?;
        let logical_r2 = self.bam_rec_to_fq(r2_rec, &self.r2_spec, r2_num)?;
        let (r1, r2) = if self.swap_r1_r2 {
            (logical_r2, logical_r1)
        } else {
            (logical_r1, logical_r2)
        };
        let i1 = if !self.i1_spec.is_empty() {
            Some(self.bam_rec_to_fq(r1_rec, &self.i1_spec, self.order[2])?)
        } else {
            None
        };
        let i2 = if !self.i2_spec.is_empty() {
            Some(self.bam_rec_to_fq(r1_rec, &self.i2_spec, self.order[3])?)
        } else {
            None
        };
        Ok((self.find_rg(r1_rec), r1, r2, i1, i2))
    }

    pub fn format_read(&self, rec: &Record) -> Result<FormattedReadPair, Error> {
        if self.reject_c6_cdna && Self::has_c6_cdna_tags(rec) {
            return Err(anyhow!(
                "Mixed C4 and C6 cDNA records: read {} has C6 tags (CR=40, UR=10) after C4 RNA was auto-detected. Split the BAM by layout or pass --format explicitly",
                String::from_utf8_lossy(rec.qname())
            ));
        }
        if self.is_oligo()
            && !self.is_c6_oligo()
            && (rec.aux(b"U2").is_ok() || rec.aux(b"Y2").is_ok())
        {
            return Err(anyhow!(
                "Double-UMI oligo tags found on read {}. For C6 (UMI1 on R1, UMI2 at R2 bases 1-10), use --format c6-oligo; other layouts need their own reconstruction rules",
                String::from_utf8_lossy(rec.qname())
            ));
        }
        let r1_num = if self.swap_r1_r2 {
            self.order[1]
        } else {
            self.order[0]
        };
        let r2_num = if self.swap_r1_r2 {
            self.order[0]
        } else {
            self.order[1]
        };
        let logical_r1 = self.bam_rec_to_fq(rec, &self.r1_spec, r1_num)?;
        let logical_r2 = self.bam_rec_to_fq(rec, &self.r2_spec, r2_num)?;
        if self.is_c6_oligo() {
            let (barcode, _) = Self::required_tag_pair(rec, "CR", "CY")?;
            let (umi1, _) = Self::required_tag_pair(rec, "UR", "UY")?;
            let (umi2, umi2_qual) = Self::required_tag_pair(rec, "U2", "Y2")?;
            if barcode.len() != 30 || umi1.len() != 10 || umi2.len() != 10 {
                return Err(anyhow!(
                    "C6 oligo requires CR length 30 and UR/U2 lengths 10 on read {}; got {}/{}/{}",
                    String::from_utf8_lossy(rec.qname()),
                    barcode.len(),
                    umi1.len(),
                    umi2.len()
                ));
            }
            if !logical_r2.seq.starts_with(umi2) || !logical_r2.qual.starts_with(umi2_qual) {
                return Err(anyhow!(
                    "C6 oligo U2/Y2 do not match R2 bases/qualities 1-10 on read {}",
                    String::from_utf8_lossy(rec.qname())
                ));
            }
        }
        let (r1, r2) = if self.swap_r1_r2 {
            (logical_r2, logical_r1)
        } else {
            (logical_r1, logical_r2)
        };
        let i1 = if !self.i1_spec.is_empty() {
            Some(self.bam_rec_to_fq(rec, &self.i1_spec, self.order[2])?)
        } else {
            None
        };
        let i2 = if !self.i2_spec.is_empty() {
            Some(self.bam_rec_to_fq(rec, &self.i2_spec, self.order[3])?)
        } else {
            None
        };
        Ok((self.find_rg(rec), r1, r2, i1, i2))
    }

    /// Returns `true` if both R1 and R2 require separate BAM records (paired-end).
    pub fn is_double_ended(&self) -> bool {
        self.r1_spec.contains(&SpecEntry::Read) && self.r2_spec.contains(&SpecEntry::Read)
    }
}
