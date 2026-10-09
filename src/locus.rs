use anyhow::{anyhow, Context, Error};
use serde::Deserialize;
use std::{fmt, str::FromStr};

#[derive(Debug, Deserialize, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Locus {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
}
impl fmt::Display for Locus {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}:{}-{}", self.chrom, self.start, self.end)
    }
}
impl FromStr for Locus {
    type Err = Error;
    fn from_str(value: &str) -> Result<Self, Error> {
        let (chrom, region) = value
            .rsplit_once(':')
            .ok_or_else(|| anyhow!("Invalid locus: {}", value))?;
        let (start, end) = region
            .split_once('-')
            .or_else(|| region.split_once(".."))
            .ok_or_else(|| anyhow!("Invalid locus: {}", value))?;
        let start = start
            .replace(',', "")
            .parse::<u32>()
            .context("Invalid locus start")?;
        let end = end
            .replace(',', "")
            .parse::<u32>()
            .context("Invalid locus end")?;
        if chrom.is_empty() || start >= end {
            return Err(anyhow!("Locus requires a chromosome and start < end"));
        }
        Ok(Self {
            chrom: chrom.to_owned(),
            start,
            end,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn malformed_or_overflowing_regions_return_errors() {
        for value in [
            "chr1",
            ":1-2",
            "chr1:2-1",
            "chr1:1-1",
            "chr1:1xx2",
            "chr1:4294967296-5000000000",
        ] {
            assert!(value.parse::<Locus>().is_err(), "{value}");
        }
        assert_eq!(
            "chr1:1,000..2,000".parse::<Locus>().unwrap(),
            Locus {
                chrom: "chr1".into(),
                start: 1000,
                end: 2000
            }
        );
    }
}
