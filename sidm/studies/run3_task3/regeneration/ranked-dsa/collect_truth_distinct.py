#!/usr/bin/env python3
"""Aggregate signed retention and join changes to the eventwise selection tables."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

from collect_objects import save_csv


def retention(counts):
    """Compute the paired ratio and its event-cluster standard error."""
    n = counts["denominator"]
    m = counts["eligible_events"]
    reference = counts["both_kept"] + counts["reference_only"]
    rebuilt = counts["both_kept"] + counts["rebuilt_only"]
    assert n == reference + counts["rebuilt_only"] + counts["both_removed"]
    delta = (rebuilt - reference) / n if n else None
    error = None
    if m > 1:
        score2 = counts["sum_change2"] - 2 * delta * counts["sum_n_change"] + delta**2 * counts["sum_n2"]
        error = math.sqrt(max(0, m / (m - 1) * score2)) / n
    return dict(counts, retained_reference=reference, retained_rebuilt=rebuilt, retention_delta=delta,
                retention_delta_event_cluster_se=error,
                observed_guard="not_evaluated" if delta is None else ("met" if delta >= -0.01 else "not_met"))


def migration_rows(args, batch):
    """Yield the paired selection and mass migrations for one ranked batch."""
    if args.paired_results:
        with (args.paired_results / batch / "selected-id-migrations.csv").open(newline="") as handle:
            for row in csv.DictReader(handle):
                fmt = row["format"]
                assert fmt in ("EXONanoAOD", "MiniAOD_made")
                reference = "selected" if fmt == "EXONanoAOD" else "absent"
                rebuilt = "selected" if fmt == "MiniAOD_made" else "absent"
                yield row, row["selection"], reference, rebuilt
    if args.mass_migrations:
        with args.mass_migrations.open(newline="") as handle:
            for row in csv.DictReader(handle):
                if row["cohort"] != batch:
                    continue
                reference = f"{row['EXO_region']} {row['EXO_bin_low_GeV']}".strip()
                rebuilt = f"{row['Mini_region']} {row['Mini_bin_low_GeV']}".strip()
                yield row, row["plane"], reference, rebuilt


def main():
    """Reproduce the per-batch truth-distinct decisions and join paired migrations."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", nargs="+", choices=("batch01", "batch02"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--directory", type=Path, required=True, help="Work directory with the checked DSA batch directories")
    parser.add_argument("--paired-results", type=Path, help="Parent containing paired selection results in batch01 and batch02")
    parser.add_argument("--mass-migrations", type=Path, help="mass-migrations.csv from summary/mass_migrations.py")
    args = parser.parse_args()
    directory = args.directory
    result = defaultdict(Counter)
    by_event = defaultdict(list)
    seen = set()
    for batch in args.batch:
        primary = directory / batch
        with (primary / "verified-manifest.csv").open(newline="") as file:
            for row in csv.DictReader(file):
                tag = row["tag"]
                assert tag not in seen
                seen.add(tag)
                old = json.loads((primary / "chunks" / f"{tag}.json").read_text())
                extra = json.loads((primary / "truth-chunks" / f"{tag}.json").read_text())
                assert extra.keys() - old.keys() == {"truth_distinct"}
                assert all(old[key] == extra[key] for key in old)
                for convention, value in extra["truth_distinct"].items():
                    counts = value["counts"]
                    assert counts["denominator"] == old["summary"][convention]["distinct"]
                    assert counts["both_kept"] + counts["reference_only"] == old["summary"][convention]["distinct_kept_reference"]
                    assert counts["both_kept"] + counts["rebuilt_only"] == old["summary"][convention]["distinct_kept_rebuilt"]
                    result[row["sample"], convention].update(counts)
                    for change in value["changes"]:
                        identity = tuple(str(change[k]) for k in ("run", "luminosityBlock", "event"))
                        by_event[row["sample"], row["chunk"], *identity].append(
                            dict(batch=batch, sample=row["sample"], chunk=row["chunk"], convention=convention, **change))

    args.output.mkdir(parents=True, exist_ok=True)
    save_csv(args.output / "truth-distinct-retention.csv", [dict(sample=sample, convention=convention, **retention(counts))
             for (sample, convention), counts in sorted(result.items())])
    save_csv(args.output / "truth-distinct-flips.csv", [change for key in sorted(by_event) for change in by_event[key]])
    migrations = []
    for batch in args.batch:
        for migration, label, reference, rebuilt in migration_rows(args, batch):
            key = tuple(migration[k] for k in ("point", "chunk", "run", "luminosityBlock", "event"))
            changes = by_event.get(key, [])
            row = {k: migration[k] for k in ("point", "channel", "chunk", "run", "luminosityBlock", "event")}
            row.update(batch=batch, migration=label, reference=reference, rebuilt=rebuilt)
            for convention in ("analysis", "frozen_noveto"):
                row[convention + "_distinct_dsa_flips"] = " ".join(
                    f"{c['dsa_index']}:{c['direction']}" for c in changes if c["convention"] == convention)
            migrations.append(row)
    if migrations:
        save_csv(args.output / "truth-distinct-migration-overlap.csv", migrations)
    print(f"Verified unchanged original decisions for {len(seen)} chunks and joined {len(migrations)} migration rows.")


if __name__ == "__main__":
    main()
