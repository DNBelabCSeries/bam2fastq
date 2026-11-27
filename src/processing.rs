//! Streaming conversion with bounded queues and explicit writer completion.
use crate::formatter::{FormatBamRecords, FormattedReadPair, OutPaths, ReadNum, SerFq, SerFqSort};
use crate::rpcache::RpCache;
use crate::writer::FastqManager;
use anyhow::{anyhow, Context, Error};
use indicatif::{ProgressBar, ProgressStyle};
use rayon::prelude::*;
use rust_htslib::bam::record::Record;
use shardio::ShardReader;
use std::sync::{mpsc, Arc};
use std::thread;
use std::time::Duration;

const BATCH_SIZE: usize = 5_000;

/// Clear the terminal and stop the tick thread on both success and error.
struct ProcessingProgress {
    bar: ProgressBar,
}

impl ProcessingProgress {
    fn new() -> Result<Self, Error> {
        let bar = ProgressBar::new_spinner();
        bar.set_style(ProgressStyle::default_spinner().template(
            "{spinner:.green} [{elapsed_precise}] {pos} primary records read ({per_sec}) {msg}",
        )?);
        bar.set_message("Reading BAM and formatting FASTQ...");
        bar.enable_steady_tick(Duration::from_millis(100));
        Ok(Self { bar })
    }
}

impl Drop for ProcessingProgress {
    fn drop(&mut self) {
        self.bar.finish_and_clear();
    }
}

fn queue_capacity(memory: usize, threads: usize) -> usize {
    (memory / 16 / (BATCH_SIZE * 1024))
        .max(1)
        .min((threads / 2).clamp(1, 8))
}

fn write_batches(
    rx: mpsc::Receiver<Vec<FormattedReadPair>>,
    mut fq: FastqManager,
) -> Result<FastqManager, Error> {
    let result = (|| {
        while let Ok(batch) = rx.recv() {
            for (rg, r1, r2, i1, i2) in batch {
                fq.write(&rg, &r1, &r2, &i1, &i2)?;
            }
        }
        Ok::<_, Error>(())
    })();
    let finish = fq.finish();
    result?;
    finish?;
    Ok(fq)
}

pub fn proc_single_ended<I, E>(
    records: I,
    formatter: FormatBamRecords,
    fq: FastqManager,
    num_threads: usize,
) -> Result<Vec<OutPaths>, Error>
where
    I: Iterator<Item = Result<Record, E>>,
    Result<Record, E>: Context<Record, E>,
{
    let progress = ProcessingProgress::new()?;
    let (tx, rx) = mpsc::sync_channel(queue_capacity(fq.memory_budget, num_threads));
    let writer = thread::spawn(move || write_batches(rx, fq));
    let mut observed = 0usize;
    let producer = (|| {
        let mut batch = Vec::with_capacity(BATCH_SIZE);
        for result in records {
            let rec = result.context("Error when reading BAM")?;
            if rec.is_secondary() || rec.is_supplementary() {
                continue;
            }
            observed += 1;
            batch.push(rec);
            if batch.len() == BATCH_SIZE {
                let formatted = batch
                    .par_iter()
                    .map(|rec| formatter.format_read(rec))
                    .collect::<Result<Vec<_>, _>>()?;
                tx.send(formatted)
                    .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
                progress.bar.set_position(observed as u64);
                batch.clear();
            }
        }
        if !batch.is_empty() {
            let formatted = batch
                .par_iter()
                .map(|rec| formatter.format_read(rec))
                .collect::<Result<Vec<_>, _>>()?;
            tx.send(formatted)
                .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
        }
        Ok::<_, Error>(())
    })();
    progress.bar.set_position(observed as u64);
    progress
        .bar
        .set_message("Closing FASTQ outputs and finishing compression...");
    drop(tx);
    let fq = writer
        .join()
        .map_err(|_| anyhow!("FASTQ write thread panicked"))??;
    producer?;
    drop(progress);
    println!("Observed {} primary records; wrote {} FASTQ pairs. Invalid records are errors, not silently discarded.", observed, fq.total_written());
    Ok(fq.paths())
}

pub fn proc_double_ended<I, E>(
    records: I,
    formatter: FormatBamRecords,
    fq: FastqManager,
    cache_size: usize,
    restricted_locus: bool,
    relaxed: bool,
    num_threads: usize,
) -> Result<Vec<OutPaths>, Error>
where
    I: Iterator<Item = Result<Record, E>>,
    Result<Record, E>: Context<Record, E>,
{
    let progress = ProcessingProgress::new()?;
    let memory = fq.memory_budget;
    let temporary = tempfile::NamedTempFile::new_in(&fq.out_dir)?;
    let temporary_path = temporary.path().to_owned();
    let formatter = Arc::new(formatter);
    let (tx, rx) = mpsc::sync_channel(queue_capacity(memory, num_threads));
    let writer = thread::spawn(move || write_batches(rx, fq));
    let (orphan_tx, orphan_rx) = mpsc::sync_channel::<Record>((memory / 32 / 1024).clamp(32, 4096));
    let orphan_formatter = Arc::clone(&formatter);
    let orphan_worker = thread::spawn(move || -> Result<usize, Error> {
        // Allocate sorting buffers only when the first orphan actually arrives.
        let mut shard_writer: Option<shardio::ShardWriter<SerFq, SerFqSort>> = None;
        let mut sender: Option<shardio::ShardSender<SerFq, SerFqSort>> = None;
        let mut count = 0;
        let result = (|| {
            while let Ok(record) = orphan_rx.recv() {
                if shard_writer.is_none() {
                    let item_buffer = (memory / 8 / 512).clamp(32, 65_536);
                    let shard = shardio::ShardWriter::new(
                        &temporary_path,
                        32,
                        item_buffer.min(1024),
                        item_buffer,
                    )?;
                    sender = Some(shard.get_sender());
                    shard_writer = Some(shard);
                }
                let record = orphan_formatter
                    .bam_rec_to_ser(&record)
                    .context("Failed to serialize orphaned read")?;
                sender
                    .as_mut()
                    .ok_or_else(|| anyhow!("Missing shard sender"))?
                    .send(record)?;
                count += 1;
            }
            Ok::<_, Error>(())
        })();
        // Close senders before the writer, including when serialization failed.
        let sender_result = sender.as_mut().map(|sender| sender.finished()).transpose();
        drop(sender);
        let shard_result = shard_writer
            .as_mut()
            .map(|writer| writer.finish())
            .transpose();
        result?;
        sender_result?;
        shard_result?;
        Ok(count)
    });

    let producer = (|| -> Result<(usize, usize, usize, usize), Error> {
        let mut cache = RpCache::new(cache_size, relaxed);
        let mut batch: Vec<(Record, Record)> = Vec::with_capacity(BATCH_SIZE);
        let mut observed = 0;
        let scan_result = (|| {
            for result in records {
                let rec = result.context("Error when reading BAM")?;
                if rec.is_secondary() || rec.is_supplementary() {
                    continue;
                }
                observed += 1;
                if observed % 10_000 == 0 {
                    progress.bar.set_position(observed as u64);
                }
                if !rec.is_paired() || rec.is_first_in_template() == rec.is_last_in_template() {
                    return Err(anyhow!(
                        "Invalid paired-end flags on read {}",
                        String::from_utf8_lossy(rec.qname())
                    ));
                }
                let tid = rec.tid();
                let pos = rec.pos();
                if let Some(pair) = cache.cache_rec(rec)? {
                    batch.push(pair);
                }
                if batch.len() == BATCH_SIZE {
                    let formatted = batch
                        .par_iter()
                        .map(|(r1, r2)| formatter.format_read_pair(r1, r2))
                        .collect::<Result<Vec<_>, _>>()?;
                    tx.send(formatted)
                        .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
                    batch.clear();
                }
                if cache.len() > cache.cache_size * 3 / 4 {
                    for orphan in cache.clear_orphans(tid, pos) {
                        orphan_tx
                            .send(orphan)
                            .map_err(|_| anyhow!("Orphan serialization thread stopped"))?;
                    }
                }
            }
            if !batch.is_empty() {
                let formatted = batch
                    .par_iter()
                    .map(|(r1, r2)| formatter.format_read_pair(r1, r2))
                    .collect::<Result<Vec<_>, _>>()?;
                tx.send(formatted)
                    .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
            }
            progress.bar.set_position(observed as u64);
            progress
                .bar
                .set_message("Sorting remaining orphaned reads...");
            for (_, orphan) in cache.cache.drain() {
                orphan_tx
                    .send(orphan)
                    .map_err(|_| anyhow!("Orphan serialization thread stopped"))?;
            }
            Ok::<_, Error>(())
        })();
        drop(batch);
        drop(orphan_tx);
        let orphan_count = orphan_worker
            .join()
            .map_err(|_| anyhow!("Orphan serialization thread panicked"))??;
        scan_result?;
        let invalid = cache.skipped_invalid_records;
        drop(cache);
        let mut cached_pairs = 0;
        let mut skipped_unpaired = 0;
        if orphan_count != 0 {
            progress
                .bar
                .set_message("Recovering orphaned read pairs...");
            let reader = ShardReader::<SerFq, SerFqSort>::open(temporary.path())?;
            let mut iter = reader.iter()?.peekable();
            let mut batch = Vec::with_capacity(BATCH_SIZE);
            while let Some(first) = iter.next() {
                let first = first?;
                let mut second = None;
                let mut count = 1;
                while iter.peek().is_some_and(|record| {
                    record
                        .as_ref()
                        .map_or(true, |rec| rec.header_key == first.header_key)
                }) {
                    let rec = iter
                        .next()
                        .ok_or_else(|| anyhow!("Missing sorted record"))??;
                    count += 1;
                    if count == 2 {
                        second = Some(rec);
                    }
                }
                let valid_pair = count == 2
                    && second
                        .as_ref()
                        .is_some_and(|second| second.read_num != first.read_num);
                if !valid_pair {
                    if !relaxed && !restricted_locus {
                        return Err(anyhow!(
                            "Did not find exactly one R1 and R2 for read {} ({} records)",
                            String::from_utf8_lossy(&first.header_key),
                            count
                        ));
                    }
                    skipped_unpaired += count;
                    continue;
                }
                let second = second.ok_or_else(|| anyhow!("Missing mate"))?;
                let (r1, r2) = if first.read_num == ReadNum::R1 {
                    (first, second)
                } else {
                    (second, first)
                };
                let (out_r1, out_r2) = if formatter.swap_r1_r2 {
                    (r2.rec, r1.rec)
                } else {
                    (r1.rec, r2.rec)
                };
                batch.push((r1.read_group, out_r1, out_r2, r1.i1, r1.i2));
                cached_pairs += 1;
                if batch.len() == BATCH_SIZE {
                    tx.send(std::mem::replace(
                        &mut batch,
                        Vec::with_capacity(BATCH_SIZE),
                    ))
                    .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
                    progress.bar.set_message(format!(
                        "Recovering orphaned reads: {} pairs recovered...",
                        cached_pairs
                    ));
                }
            }
            if !batch.is_empty() {
                tx.send(batch)
                    .map_err(|_| anyhow!("FASTQ write thread stopped"))?;
            }
        }
        Ok((observed, cached_pairs, skipped_unpaired, invalid))
    })();
    progress
        .bar
        .set_message("Closing FASTQ outputs and finishing compression...");
    drop(tx);
    let fq = writer
        .join()
        .map_err(|_| anyhow!("FASTQ write thread panicked"))??;
    let (observed, cached, unpaired, invalid) = producer?;
    drop(progress);
    println!("Observed {} primary records; wrote {} read pairs ({} recovered from temporary sorting); skipped {} unmatched records and {} invalid mate records.", observed, fq.total_written(), cached, unpaired, invalid);
    Ok(fq.paths())
}
