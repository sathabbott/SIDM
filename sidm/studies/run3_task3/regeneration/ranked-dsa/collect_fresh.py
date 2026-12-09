#!/usr/bin/env python3
# Assemble only the two verified fresh ranked batches for the existing collector.
import argparse
import csv
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description="Collect both checked 2024 DSA batches")
    parser.add_argument("directory", type=Path, help="Work directory with batch01 and batch02 outputs")
    directory = parser.parse_args().directory
    fresh = directory / "fresh"
    rows = []
    fieldnames = None
    for batch, pairs in (("batch01", 39), ("batch02", 10)):
        with (directory / batch / "verified-manifest.csv").open(newline="") as source:
            reader = csv.DictReader(source)
            batch_rows = list(reader)
        if fieldnames is None:
            fieldnames = reader.fieldnames
        assert fieldnames == reader.fieldnames
        assert len(batch_rows) == pairs
        rows.extend(batch_rows)
    assert len({row["tag"] for row in rows}) == 49
    assert len({row["sample"] for row in rows}) == 14
    assert len({row["gen_momenta_sha256"] for row in rows}) == 49
    assert all(row["chunk"] != "s900" and int(row["expected"]) == 200 for row in rows)

    chunks = fresh / "chunks"
    chunks.mkdir(parents=True, exist_ok=True)
    for batch in ("batch01", "batch02"):
        for source in (directory / batch / "chunks").glob("*.json"):
            target = chunks / source.name
            relative_source = Path("../..") / batch / "chunks" / source.name
            if target.is_symlink():
                assert target.readlink() == relative_source
            else:
                target.symlink_to(relative_source)
    manifest = fresh / "verified-manifest.csv"
    with manifest.open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    subprocess.run([sys.executable, str(Path(__file__).with_name("collect_objects.py")), str(manifest),
                    str(fresh), "--pairs", "49", "--events", "9800"], check=True)


if __name__ == "__main__":
    main()
