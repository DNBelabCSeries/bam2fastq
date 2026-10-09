use anyhow::{anyhow, Error};
use rust_htslib::bam::record::Record;
use rustc_hash::FxHashMap;

/// Match names in O(1), allocating a name only when storing an unmatched read.
/// Eviction scans the cache once per threshold crossing; no duplicate name index.
pub struct RpCache {
    pub cache_size: usize,
    pub cache: FxHashMap<Vec<u8>, Record>,
    pub relaxed: bool,
    pub skipped_invalid_records: usize,
}

impl RpCache {
    pub fn new(cache_size: usize, relaxed: bool) -> Self {
        let cache_size = cache_size.max(2);
        Self {
            cache_size,
            cache: FxHashMap::with_capacity_and_hasher(cache_size.min(4096), Default::default()),
            relaxed,
            skipped_invalid_records: 0,
        }
    }

    pub fn cache_rec(&mut self, rec: Record) -> Result<Option<(Record, Record)>, Error> {
        if let Some((qname, old)) = self.cache.remove_entry(rec.qname()) {
            if rec.is_first_in_template() && old.is_last_in_template() {
                Ok(Some((rec, old)))
            } else if old.is_first_in_template() && rec.is_last_in_template() {
                Ok(Some((old, rec)))
            } else if self.relaxed {
                self.skipped_invalid_records += 2;
                Ok(None)
            } else {
                Err(anyhow!(
                    "Invalid mate flags for read {}",
                    String::from_utf8_lossy(&qname)
                ))
            }
        } else {
            self.cache.insert(rec.qname().to_vec(), rec);
            Ok(None)
        }
    }

    pub fn clear_orphans(&mut self, current_tid: i32, current_pos: i64) -> Vec<Record> {
        let keys: Vec<_> = self
            .cache
            .iter()
            .filter(|(_, rec)| rec.tid() != current_tid || rec.pos().abs_diff(current_pos) > 10_000)
            .map(|(key, _)| key.clone())
            .collect();
        let mut orphans: Vec<_> = keys
            .into_iter()
            .filter_map(|key| self.cache.remove(&key))
            .collect();
        if self.cache.len() > self.cache_size * 3 / 4 {
            let excess = self.cache.len().saturating_sub(self.cache_size / 2);
            // Collect once: repeatedly starting keys().next() rescans tombstones.
            let keys: Vec<_> = self.cache.keys().take(excess).cloned().collect();
            orphans.extend(keys.into_iter().filter_map(|key| self.cache.remove(&key)));
        }
        orphans
    }

    pub fn len(&self) -> usize {
        self.cache.len()
    }
}
