"""Compare two release binaries on deterministic BAMs (macOS time -l).

Usage: python3 examples/compare_performance.py BASELINE CANDIDATE GENERATOR WORKDIR
Outputs timing/RSS samples and checks every decompressed FASTQ record. Input
generation and output verification are excluded from the timed interval.
"""
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


def fingerprint(directory):
    result = {}
    for path in sorted(directory.rglob("*.fastq.gz")):
        total, count = 0, 0
        with gzip.open(path, "rb") as stream:
            while header := stream.readline():
                sequence, plus, quality = (stream.readline() for _ in range(3))
                assert header.startswith(b"@") and plus == b"+\n"
                assert len(sequence) == len(quality) and quality.endswith(b"\n")
                total += int.from_bytes(hashlib.sha256(header + sequence + plus + quality).digest(), "big")
                count += 1
        result[str(path.relative_to(directory))] = [count, hex(total % (1 << 256))]
    assert result, "No FASTQ output"
    return result


def main():
    baseline, candidate, generator, work = sys.argv[1:]
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    result_path = work / "comparison.json"
    results = json.loads(result_path.read_text()) if result_path.exists() else []
    for mode, fragments in [("single", 1000000), ("paired", 1000000), ("distant", 100000), ("c6", 1000000)]:
        bam = work / f"{mode}-{fragments}.bam"
        if not bam.exists():
            subprocess.run([generator, str(bam), mode, str(fragments)], check=True)
        print(f"Generated {mode}: {fragments:,} fragments", flush=True)
        expected = None
        for repetition in range(3):
            binaries = [("baseline", baseline), ("candidate", candidate)]
            if repetition % 2:
                binaries.reverse()
            for label, binary in binaries:
                if any(item["mode"] == mode and item["binary"] == label and item["repetition"] == repetition for item in results):
                    continue
                output = work / f"{mode}-{label}-{repetition}"
                log = work / f"{mode}-{label}-{repetition}.log"
                start = time.monotonic()
                with log.open("w") as stream:
                    run = subprocess.run(["/usr/bin/time", "-l", binary, "-t", "8", "--max-memory", "128", str(bam), str(output)], stdout=stream, stderr=stream, timeout=60)
                elapsed = time.monotonic() - start
                content = log.read_text()
                rss = int(re.search(r"(\d+)\s+maximum resident set size", content)[1]) / 2**20
                item = dict(mode=mode, fragments=fragments, binary=label, repetition=repetition, seconds=elapsed, rss_mib=rss, bam_bytes=bam.stat().st_size, exit_code=run.returncode)
                results.append(item)
                result_path.write_text(json.dumps(results, indent=2))
                print(json.dumps(item), flush=True)
                if run.returncode != 0:
                    print(f"Run failed; retained logs and output: {log}", flush=True)
                    continue
                if repetition == 0:
                    actual = fingerprint(output)
                    assert all(count == fragments for count, digest in actual.values())
                    if expected is None:
                        expected = actual
                    else:
                        assert actual == expected, f"FASTQ content differs: {mode}"
                    print(f"Verified {label} FASTQ content and count", flush=True)
                shutil.rmtree(output)


if __name__ == "__main__":
    main()
