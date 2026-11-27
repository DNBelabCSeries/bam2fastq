# bam2fastq

A BAM to FASTQ converter for **C4/C6 RNA (`cDNA` & `oligo`), ATAC, and CRISPR** BAM files (DNBelab C4/C6 / DNBC4tools). It converts coordinate-sorted or name-sorted BAMs into compressed or uncompressed FASTQ outputs.

---

## Features

- 🚀 **Parallel processing** — Rayon-based batch formatting + gzp parallel gzip compression
- 🔄 **Paired-end support** — RpCache-based read pair matching with orphan handling
- 🧵 **Thread budgeting** — per-run Rayon pools and compression workers shared across output streams
- 🔍 **Auto-detection** — Detects C4 RNA vs. oligo, oligo layout, and RNA single-end vs. paired-end BAM
- 🗺️ **Region filtering** — Process only a specific genomic locus
- 📦 **chunked FASTQ** — Optional splitting into fixed-size FASTQ files

---

## Installation

### Requirements

- Rust ≥ 1.80 (required by locked Rayon dependencies; verified here with Rust 1.92)
- `htslib` (for BAM reading; usually installed via the `rust-htslib` crate automatically)

### Build

```bash
git clone https://github.com/lishuangshuang0616/bam2fastq.git
cd bam2fastq
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

The binary will be at `target/release/bam2fastq`.

---

## Usage

```
bam2fastq [OPTIONS] <BAM> <OUTPUT>
```

### Positional arguments

| Argument | Description |
|----------|-------------|
| `<BAM>`  | Path to the input BAM file |
| `<OUTPUT>` | Output directory for FASTQ files |

### Options

| Flag | Short | Default | Description |
|------|-------|---------|-------------|
| `--format` | — | `auto` | BAM format preset: `auto`, `c4-rna`, `c6-rna`, `c4-oligo`, `c6-oligo`, `atac`, or `crispr` |
| `--read-order` | — | `auto` | Output mate order: `auto` (`R2R1` for `c6-rna`/`c6-oligo`/`crispr`, `R1R2` for `c4-rna`/`c4-oligo`/`atac`), `R1R2`, or `R2R1` |
| `--locus` | `-r` | — | Process a zero-based, half-open genomic region, e.g. `chr1:1000-2000` |
| `--bx-list` | — | — | Filter cDNA/ATAC by a barcode list; requires BX-sorted BAM and a `.bam.bxi` index produced by bxindex; cannot be combined with `--locus` |
| `--reads-per-fastq` | `-n` | — | Maximum reads per output FASTQ file |
| `--no-compress` | — | off | Disable gzip compression (outputs `.fastq` instead of `.fastq.gz`) |
| `--threads` | `-t` | `auto` | Number of CPU threads for parallel processing (default: all available cores) |
| `--strict` | — | off | Error on unmatched/duplicate mate records instead of skipping them |

### Examples

**Basic conversion (paired-end, auto-detected):**
```bash
bam2fastq -t 16 sample.bam ./output/
```

**Specific locus (requires BAM index):**
```bash
bam2fastq -t 8 -r chr1:1000000-2000000 sample.bam ./output_chr1/
```

**Uncompressed output:**
```bash
bam2fastq -t 8 --no-compress sample.bam ./output/
```

**Split into 500M-read chunks:**
```bash
bam2fastq -t 16 -n 500000000 sample.bam ./output/
```

### Oligo BAM conversion

```bash
bam2fastq -t 16 oligo.records.bam ./output_oligo/
```

The two format options normally do not need to be supplied. Before creating
output, the converter inspects the BAM header and up to the first 1,000
primary records (secondary/supplementary records do not count toward this
limit). Library, layout, and cDNA pairing detection share this sample. For
whole-file conversion, sampled records are replayed and processing continues
with the same reader, so the BAM is opened once. Region conversion additionally
opens an indexed reader for the requested locus.

- `@PG` identifying `c4_oligo`, or `OR`/`OY`/`OB`/`U2`/`Y2` tags, selects
  oligo mode. `CR`/`CY`/`UR` alone cannot distinguish RNA from oligo. For an
  oligo BAM lacking its program header and oligo-specific tags, explicitly
  select `--format c4-oligo` or `--format c6-oligo`.
- Oligo records without second-UMI tags select `c4`.
- Double-UMI records select `c6` only when all sampled fragments
  have 30-base `CR`, ten-base `UR` and `U2`, valid matching quality tags,
  and `U2`/`Y2` equal R2 bases/qualities 1–10 in sequencing orientation.
- Mixed single/double-UMI samples and unsupported double-UMI structures
  stop before output is created. Later records are also validated against
  the selected layout, so an incompatible record beyond the sample stops
  conversion rather than silently losing its second UMI.

The command prints its selected library/layout. Explicit options override
the corresponding detection step and still enforce that format's checks.

This mode supports the BAM written by `c4_oligo`: one unpaired, unmapped R2
record per input fragment. The single-UMI `c4` layout produces:

| Output | Sequence | Quality |
|--------|----------|---------|
| R1 | Raw cell-barcode segments concatenated in `CR` | `CY` |
| R2 | Complete sequence stored in the BAM record | BAM base qualities, encoded as Phred+33 |

R1 is a **barcode-only reconstructed read**, not the complete original R1.
`c4_oligo` does not store R1's intervening linkers, other bases, or their
qualities, so this converter cannot recover them. A pipeline using fixed
raw-read positions must be configured for the compact R1 layout (or supplied
with the original R1 FASTQ instead). R2 is retained as stored, including any
UMI and oligo-barcode segments present in its sequence. In the
`c4` layout, `UR`/`UY` are not appended to R1. When that layout is
explicitly selected, records with `U2` or `Y2` are rejected to avoid discarding
a UMI stored only in an R1 tag. No corrected `CB`/`OB` substitution is made;
these corrected tags are not required, so QC-failed records with raw barcodes
are retained as well.

The mode rejects paired BAM records, missing/empty `CR` or `CY`, unequal
barcode sequence/quality lengths, and missing or invalid R2 qualities.
Conversion errors stop the command with a nonzero exit status; output from
earlier batches may already have been written and is incomplete.
`--locus` and `--bx-list` are unavailable in oligo mode.
Compression, thread selection, and FASTQ chunking work as in C4 mode.
For RNA, an unpaired sample with 40-base `CR` and 10-base `UR` on every record
selects C6. Auto-detected single-end C4 conversion stops if a later record
has those C6 tags. Use `--format c4-rna` to select C4 explicitly.

### C6 double-UMI oligo BAM

```bash
bam2fastq -t 16 oligo.records.bam ./output_c6_oligo/
```

To explicitly select C6, add `--format c6-oligo`.
By default (`--read-order auto` -> `R2R1`), C6 oligo writes logical R2 to
`_1.fastq.gz` and reconstructed logical R1 to `_2.fastq.gz`; pass
`--read-order R1R2` to emit logical R1 in `_1` and logical R2 in `_2`.
This layout matches the C6 rules with three ten-base R1 barcode
segments, UMI1 on R1, and UMI2 at R2 bases 1–10. The BAM writer stores UMI1
in `UR`/`UY` and UMI2 in `U2`/`Y2`:

| Logical Read | Sequence | Quality |
|--------------|----------|---------|
| R1 (40 bp, default `_2`) | `CR` (30 bp) + `UR` (10 bp) | `CY` + `UY` |
| R2 (default `_1`) | Complete stored R2, including UMI2 and oligo barcodes | BAM qualities as Phred+33 |

UMI2 is **not appended again**: `U2`/`Y2` must match the first ten bases and
qualities of R2 in sequencing orientation. Both UMI tag pairs are required;
missing, malformed, incorrectly sized, or inconsistent tags stop conversion.
Automatic C6 selection is an **inference using the supported C6 convention**,
not a recovery of original UMI coordinates from metadata. The current
`c4_oligo` BAM header/tags do not record where UMI1 was extracted; the
converter assumes `UR`/`UY` came from R1. A custom rule with both UMIs on
R2 could satisfy the same length/prefix checks and is not supported by this
inference. Explicit format flags do not reconstruct arbitrary custom rules.

R1 is still reconstructed without the original linkers. Its three barcode
segments occupy bases 1–10, 11–20, and 21–30, and UMI1 occupies bases 31–40,
even when the input used a non-dark R1 layout with UMI1 at bases 43–52.
Configure downstream R1 extraction for these compact positions. R2's raw
positions remain intact; use the R2 rule matching the input's dark-cycle
setting. Other double-UMI arrangements (such as both UMIs on R2) are not
covered by this C6 preset.

### C6 RNA (`c6-rna`), CRISPR (`crispr`), and ATAC (`atac`) BAMs

- **C6 RNA (`--format c6-rna`)**: Unpaired BAM records with 40-base `CR`/`CY` (`CB` 30 bp + `ProbeBC` 10 bp) and 10-base `UR`/`UY`. Logical R1 is reconstructed as `CR[0..30] + UR(10) + CR[30..40]` (50 bp, matching C6 `darkreaction`), and logical R2 is the stored BAM sequence. Default `--read-order` is `R2R1` (`_1` = cDNA R2, `_2` = reconstructed R1).
- **CRISPR (`--format crispr`)**: Unpaired, unmapped BAM records (including `QCFAIL` records) carrying full original R1 in `1R`/`1Y` and R2 in BAM `SEQ`/`QUAL`. Default `--read-order` is `R2R1` (`_1` = guide R2, `_2` = full R1 from `1R`/`1Y`). `--locus` and `--bx-list` are unavailable.
- **ATAC (`--format atac`)**: Paired-end BAM records (including unmapped pairs) carrying `CR`/`CY` tags and untrimmed genomic R1/R2 sequences. Reconstructs `R1 = CR + R1_seq` (`CY + R1_qual`) and `R2 = R2_seq` (`R2_qual`), matching `ATACFORMAT["R1R2"]`. Default `--read-order` is `R1R2`.

---

## Output

Files are written to `<OUTPUT>/<sample>/` using the naming convention:

```
<sample>_L<lane>_<chunk>_1.fastq.gz   # R1
<sample>_L<lane>_<chunk>_2.fastq.gz   # R2
<sample>_L<lane>_<chunk>_I1.fastq.gz  # Index 1 (if present)
<sample>_L<lane>_<chunk>_I2.fastq.gz  # Index 2 (if present)
```

---

## Architecture

The codebase is organized into focused modules:

| Module | Responsibility |
|--------|----------------|
| `formatter.rs` | BAM record → `FqRecord` conversion, complement LUT, tag parsing |
| `writer.rs` | `GenWriter` (gzip/raw), `FastqWriter` (file handles), `FastqManager` (dispatch by RG) |
| `processing.rs` | `proc_single_ended` and `proc_double_ended` pipeline implementations |
| `detection.rs` | Shared primary-record sampling, library/layout and pairing detection |
| `rpcache.rs` | Name-based mate matching and bounded-cache eviction |
| `bx_index.rs` | Index-based streaming barcode filtering |
| `locus.rs` | Validated region parsing |
| `main.rs` | CLI args (`Args`), `go()` / `inner()` orchestration, entry point |

### Processing Pipeline

**Single-ended:**
```
BAM records → [batch] → Rayon par_iter (format) → bounded channel → write thread → disk
```

**Paired-end:**
```
Phase 1: BAM records → RpCache → matched-pair batches → Rayon format → bounded write queue
                             → bounded orphan queue → lazy shardio temp sorting
Phase 2: sorted orphan stream → name-based re-pairing → same bounded write queue
```

### Thread Budget

With `--threads N`, formatting uses a local Rayon pool of `N` threads and
BAM BGZF decompression uses `max(1, N/4)` workers. Gzip has a total compression
worker budget of `max(1, N/2)`, divided among all configured output streams.
When a stream's share is zero, it uses synchronous gzip in the output thread.
This prevents multiplying the compression budget by the number of lanes.
The process also has reader/writer, sorting, and backend coordination threads;
`--threads` is not a hard limit on the OS thread count.

### Memory and error behavior

Interactive terminals show an animated spinner, elapsed time, the number of
primary BAM records read, and the current processing phase. The spinner keeps
running while recovering orphaned pairs and closing/compressing FASTQ output.
Counters update in batches; redirected/non-terminal output omits the animation
and retains the final statistics.

The working-memory target is half the available system memory, with a minimum
of 1 MiB. It sizes the mate cache, bounded queues, sorting buffers, and output
buffers. The mate cache grows on demand; sorting buffers are allocated
only when unmatched reads must be spilled. Whole-cell barcode filtering streams
records instead of collecting every record for a barcode in memory.

Record lengths, batch contents, allocators, htslib, and compression backends add
memory outside these budgets. Peak RSS can exceed the working-memory target,
particularly with unusually long reads or many output streams. macOS sizing uses the actual
VM page size and sums free, inactive, and speculative pages. Linux uses
`MemAvailable`; container/cgroup limits are not currently detected.

Malformed required tags, invalid sequences/qualities, BAM read failures, and
FASTQ write/finish failures stop conversion with a nonzero exit status. Earlier
output may already exist and is incomplete. Unmatched cDNA mates are skipped
and counted by default. Use `--strict` to fail on unmatched or duplicate mate
records. Region filtering intentionally allows missing mates outside
the requested region. Output chunks open lazily, avoiding an extra empty chunk
at an exact splitting boundary. Separate lanes have separate output files.

---

## Performance Tips

Measure on representative BAMs: throughput depends on mate distance, read
length, lane count, compression, and storage. `--no-compress` removes gzip CPU
work but increases disk traffic. Name-sorted or adjacent-mate input reduces
temporary sorting, if that ordering is already available. Creating a new sorted
BAM solely for conversion adds its own time and disk cost.

The reproducible synthetic comparison and its limitations are described in
[PERFORMANCE_REVIEW.md](PERFORMANCE_REVIEW.md).

---

## License

MIT
