#!/usr/bin/env python3
"""Compare two ingest_bench builds in alternating fresh processes."""
import argparse
import json
from pathlib import Path
import re
import statistics
import subprocess
import sys


def sample(binary, case, dimensions):
    cmd = [binary, "measure", case, *dimensions]
    if sys.platform == "darwin":
        cmd = ["/usr/bin/time", "-l", *cmd]
    result = subprocess.run(cmd, text=True, capture_output=True)
    if result.returncode or "oracle=pass" not in result.stdout:
        raise RuntimeError(f"{case} did not pass verification: {result.stderr}")
    seconds = float(re.search(r"read_all_seconds=([\d.]+)", result.stdout)[1])
    nnz = int(re.search(r"nnz=(\d+)", result.stdout)[1])
    if sys.platform == "darwin":
        rss = int(re.search(r"(\d+)\s+maximum resident set size", result.stderr)[1])
    else:
        rss = 1024 * int(re.search(r"peak_rss_kib=(\d+)", result.stdout)[1])
    return {"seconds": seconds, "peak_bytes": rss, "nnz": nnz}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("dimensions", nargs="*", help="cells genes entries_per_cell")
    parser.add_argument("--runs", type=int, default=6)
    args = parser.parse_args()
    if args.runs < 1 or len(args.dimensions) not in (0, 3):
        parser.error("provide a positive run count and zero or three dimensions")
    if sys.platform not in ("darwin", "linux"):
        parser.error("RSS collection requires macOS or Linux")
    builds = [("baseline", args.baseline.resolve()), ("candidate", args.candidate.resolve())]
    for name in ("mtx-sorted", "mtx-unsorted", "mtx-gzip", "tenx.h5",
                 "csr.h5ad", "csc.h5ad", "dense.h5ad"):
        case = args.fixtures / name
        if not case.exists():
            print(json.dumps({"case": name, "status": "NOT_RUN"}))
            continue
        samples = {key: [] for key, _ in builds}
        for i in range(args.runs + 1):
            for key, path in builds[::1 if i % 2 == 0 else -1]:
                result = sample(path, case, args.dimensions)
                if i:
                    samples[key].append(result)
        for key, values in samples.items():
            elapsed = statistics.median(item["seconds"] for item in values)
            peak = statistics.median(item["peak_bytes"] for item in values)
            print(json.dumps({"case": name, "build": key, "median_seconds": elapsed,
                              "median_peak_bytes": peak, "samples": values}), flush=True)


if __name__ == "__main__":
    main()
