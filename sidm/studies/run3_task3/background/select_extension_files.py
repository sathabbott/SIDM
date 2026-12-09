#!/usr/bin/env python3
# =============================================================================
# select_extension_files.py
# Choose independent 2024 simulation files across ten DAS blocks per process.
# =============================================================================
import argparse
import csv
import hashlib
import json
from pathlib import Path


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("pilot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    for sample in ("DY", "TT"):
        dataset = (args.pilot / f"{sample}.datasets").read_text().splitlines()[0]
        previous = set((args.pilot / f"{sample}.mini.files").read_text().splitlines())
        inputs = json.loads((args.pilot / "extension_catalog" / f"{sample}.json").read_text())
        sequence = sorted((file for row in inputs for file in row["file"]),
                          key=lambda file: hashlib.sha256(file["name"].encode()).hexdigest())
        blocks = set()
        for file in sequence:
            lfn, block = file["name"], file["block_name"]
            if (lfn in previous or block in blocks or file.get("dataset") != dataset
                    or file["is_file_valid"] != 1 or file["nevents"] < 10000):
                continue
            blocks.add(block)
            rows.append(dict(sample=sample, name=f"{sample}_prefilter_{len(blocks):02d}", lfn=lfn,
                             raw_events=10000, dataset=dataset, block=block,
                             catalog_events=file["nevents"], catalog_adler32=file["adler32"]))
            if len(blocks) == 10:
                break
        if len(blocks) != 10:
            raise ValueError(f"Fewer than ten valid 10,000-event files in distinct blocks for {dataset}")
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
