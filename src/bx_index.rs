use anyhow::{anyhow, Context, Error};
use rust_htslib::bam::{
    record::{Aux, Record},
    Read,
};
use serde::Deserialize;
use std::{
    fs::File,
    path::{Path, PathBuf},
};

#[derive(Deserialize)]
struct BcObs {
    bx: String,
    offset: i64,
}

pub struct BxIndex {
    obs: Vec<BcObs>,
}
impl BxIndex {
    pub fn new<P: AsRef<Path>>(bam_file: P) -> Result<Self, Error> {
        let path = bam_file.as_ref().with_extension("bam.bxi");
        let file = File::open(&path).with_context(|| {
            format!(
                "Could not open BX index {:?}; requires a BX-sorted BAM and bxindex index",
                path
            )
        })?;
        let obs: Vec<BcObs> = csv::ReaderBuilder::new()
            .has_headers(false)
            .delimiter(b'\t')
            .from_reader(file)
            .deserialize()
            .collect::<Result<_, _>>()?;
        if obs.iter().any(|obs| obs.offset < 0)
            || obs.windows(2).any(|pair| pair[0].bx > pair[1].bx)
        {
            return Err(anyhow!(
                "BX index must have nonnegative offsets and sorted barcodes"
            ));
        }
        Ok(Self { obs })
    }
    pub fn get_voffset(&self, bx: &str) -> Option<i64> {
        let pos = match self.obs.binary_search_by(|obs| obs.bx.as_str().cmp(bx)) {
            Ok(pos) => pos,
            Err(pos) => pos.checked_sub(1)?,
        };
        self.obs.get(pos).map(|obs| obs.offset)
    }
    fn get_bx_list<P: AsRef<Path>>(path: P) -> Result<Vec<String>, Error> {
        Ok(csv::ReaderBuilder::new()
            .has_headers(false)
            .delimiter(b'\t')
            .from_reader(File::open(path)?)
            .deserialize()
            .collect::<Result<_, _>>()?)
    }
}

/// Stream matching records rather than materializing an entire cell in a Vec.
pub struct BxListIter<R: Read> {
    index: BxIndex,
    reader: R,
    bx_list: Vec<String>,
    current: usize,
    positioned: bool,
}
impl<R: Read> BxListIter<R> {
    pub fn from_path(path: String, index: BxIndex, reader: R) -> Result<Self, Error> {
        let bx_list = BxIndex::get_bx_list(PathBuf::from(path))?;
        Ok(Self {
            index,
            reader,
            bx_list,
            current: 0,
            positioned: false,
        })
    }
}
impl<R: Read> Iterator for BxListIter<R> {
    type Item = Result<Record, Error>;
    fn next(&mut self) -> Option<Self::Item> {
        while let Some(bx) = self.bx_list.get(self.current) {
            if !self.positioned {
                let Some(offset) = self.index.get_voffset(bx) else {
                    self.current += 1;
                    continue;
                };
                if let Err(error) = self.reader.seek(offset) {
                    self.current = self.bx_list.len();
                    return Some(Err(error.into()));
                }
                self.positioned = true;
            }
            match self.reader.records().next() {
                None => {
                    self.current += 1;
                    self.positioned = false;
                }
                Some(Err(error)) => {
                    self.current = self.bx_list.len();
                    return Some(Err(error.into()));
                }
                Some(Ok(rec)) => {
                    let actual = match rec.aux(b"BX") {
                        Ok(Aux::String(value)) => value,
                        _ => "",
                    };
                    match actual.cmp(bx) {
                        std::cmp::Ordering::Equal => return Some(Ok(rec)),
                        std::cmp::Ordering::Greater => {
                            self.current += 1;
                            self.positioned = false;
                        }
                        std::cmp::Ordering::Less => {}
                    }
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::{self, Format, Header, Writer};

    #[test]
    fn barcode_filter_handles_empty_missing_and_end_of_file() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("input.bam");
        {
            let mut writer = Writer::from_path(&path, &Header::new(), Format::Bam).unwrap();
            for (name, bx) in [("one", "BBB"), ("two", "BBB"), ("three", "DDD")] {
                let mut rec = Record::new();
                rec.set(name.as_bytes(), None, b"AC", &[20, 30]);
                rec.set_flags(4);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.push_aux(b"BX", Aux::String(bx)).unwrap();
                writer.write(&rec).unwrap();
            }
        }
        let mut reader = bam::Reader::from_path(&path).unwrap();
        let mut index = String::new();
        let mut previous = String::new();
        loop {
            let offset = reader.tell();
            let Some(rec) = reader.records().next() else {
                break;
            };
            let rec = rec.unwrap();
            let Aux::String(bx) = rec.aux(b"BX").unwrap() else {
                panic!()
            };
            if bx != previous {
                index.push_str(&format!("{bx}\t{offset}\n"));
                previous = bx.to_owned();
            }
        }
        std::fs::write(path.with_extension("bam.bxi"), index).unwrap();
        let list = temp.path().join("barcodes.txt");
        for (input, expected) in [
            ("", vec![]),
            ("AAA\nCCC\nZZZ\n", vec![]),
            ("BBB\nDDD\n", vec!["one", "two", "three"]),
        ] {
            std::fs::write(&list, input).unwrap();
            let iter = BxListIter::from_path(
                list.to_str().unwrap().into(),
                BxIndex::new(&path).unwrap(),
                bam::Reader::from_path(&path).unwrap(),
            )
            .unwrap();
            let names: Vec<_> = iter
                .map(|rec| String::from_utf8(rec.unwrap().qname().to_vec()).unwrap())
                .collect();
            assert_eq!(names, expected);
        }
    }

    #[test]
    fn invalid_indexes_return_errors() {
        let temp = tempfile::tempdir().unwrap();
        let bam = temp.path().join("input.bam");
        for contents in ["BBB\tnot-an-offset\n", "BBB\t-1\n", "DDD\t0\nBBB\t1\n"] {
            std::fs::write(bam.with_extension("bam.bxi"), contents).unwrap();
            assert!(BxIndex::new(&bam).is_err());
        }
    }
}
