#!/usr/bin/env python3
# =============================================================================
# verify_prefilter_batch.py
# Account for all simulation events and signed weights across HLT-first chunks.
# =============================================================================
import argparse
from collections import defaultdict
import csv
import gzip
import json
from pathlib import Path

from verify_hlt_replay import read, totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    parser.add_argument("--unfiltered-reference", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    with (work / "manifest.csv").open() as manifest:
        rows = list(csv.DictReader(manifest))
    if args.unfiltered_reference and len(rows) != 1:
        raise ValueError("Use the exact same unfiltered reference only in the single-file pilot")
    all_ids = defaultdict(set)
    all_weights = defaultdict(list)
    kept_weights = defaultdict(list)
    receipts = work / "verified"
    receipts.mkdir(exist_ok=True)
    for row in rows:
        name = row["name"]
        source = work / "out" / f"{name}_ledger.root"
        skim = work / "out" / f"{name}.root"
        if (work / "out" / f"{name}.failed").exists() or not source.is_file() or not skim.is_file():
            raise ValueError(f"Missing or failed outputs for {name}")
        raw, trigger, raw_runs = read(source)
        accepted, accepted_trigger, accepted_runs = read(skim)
        expected = {key: weight for key, weight in raw.items() if trigger[key]}
        if len(raw) != int(row["raw_events"]) or sum(raw_runs.get("genEventCount", [])) != len(raw):
            raise ValueError(f"The prefilter ROOT coverage disagrees with the submitted cap for {name}")
        if expected != accepted or not all(accepted_trigger.values()):
            raise ValueError(f"Simulation IDs or signed generator weights changed for {name}")
        if args.unfiltered_reference:
            reference, reference_trigger, _ = read(args.unfiltered_reference)
            if reference != raw or reference_trigger != trigger:
                raise ValueError(f"Prefilter identities or weights disagree with the unfiltered reference for {name}")
        ids = all_ids[row["sample"]]
        if ids.intersection(raw):
            raise ValueError(f"Found reused simulation identities in {name}")
        ids.update(raw)
        all_weights[row["sample"]].extend(raw.values())
        kept_weights[row["sample"]].extend(accepted.values())
        log = work / "out" / f"{name}.log.gz"
        with gzip.open(log, "rt", errors="replace") as handle:
            counts = [line.strip() for line in handle
                      if line.startswith(("events read ", "prefilter events written ", "exit="))]
        if counts != [f"events read {len(raw)} written {len(accepted)}",
                      f"prefilter events written {len(raw)}", "exit=0"]:
            raise ValueError(f"The framework event accounting disagrees with the ROOT trees for {name}: {counts}")
        timing_fields = ("User time (seconds)", "System time (seconds)",
                         "Elapsed (wall clock) time", "Maximum resident set size", "Exit status")
        timing = []
        with (work / "out" / f"{name}.time").open(errors="replace") as handle:
            timing = [line.strip() for line in handle if line.lstrip().startswith(timing_fields)]
        receipt = dict(**row, input=totals(raw.values()), retained=totals(accepted.values()),
                       prefilter_runs=raw_runs, retained_runs=accepted_runs, framework_counts=counts,
                       timing=timing, output_bytes=skim.stat().st_size, ledger_bytes=source.stat().st_size,
                       exact_unfiltered_reference=bool(args.unfiltered_reference))
        (receipts / f"{name}.json").write_text(json.dumps(receipt, indent=2) + "\n")
        print(f"{name}: {len(raw)} unique input events, {len(accepted)} exact HLT-pass events", flush=True)
    summary = {sample: {"input": totals(all_weights[sample]), "retained": totals(kept_weights[sample])}
               for sample in sorted(all_ids)}
    (receipts / "totals.json").write_text(json.dumps(summary, indent=2) + "\n")
