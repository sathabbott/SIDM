#!/usr/bin/env python3
# =============================================================================
# check_tables.py Run 3 SIDM electron-ID study
# Verify the electron-by-electron cross-format agreement and summarize coverage.
# =============================================================================
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path


def key(row):
    """Identify the electron within a matched file pair; event numbers can repeat across chunks."""
    return tuple(row[x] for x in ("point", "chunk", "run", "lumi", "event", "electron_index"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    with gzip.open(args.directory / "preselected.csv.gz", "rt") as source:
        rows = list(csv.DictReader(source))
    with gzip.open(args.directory / "electrons.csv.gz", "rt") as source:
        signal = list(csv.DictReader(source))
    assert signal == [r for r in rows if r["match_class"] == "signal"]
    for pt in sorted({r["point"] for r in rows}):
        by_format = {}
        for fmt in ("reference", "rebuilt"):
            group = [r for r in rows if r["point"] == pt and r["format"] == fmt]
            by_format[fmt] = {key(r): r for r in group}
            assert len(group) == len(by_format[fmt])
            selected = [r for r in signal if r["point"] == pt and r["format"] == fmt]
            assert all(r["lxy_cm"] != "" for r in selected)
            assert all((r["wpl"] != "") == (fmt == "rebuilt") for r in group)
            print(pt, fmt, len(group), dict(Counter(r["match_class"] for r in group)),
                  "signal charge disagrees:", sum(r["charge_ok"] == "0" for r in selected),
                  "multiple geometric candidates:", sum(int(r["geo_candidates"]) > 1 for r in group),
                  "signal nano+geometric:", sum(r["geo_gen"] != "" for r in selected),
                  "other/no link with geometric candidate:", sum(r["geo_gen"] != "" and r["match_class"] != "signal" for r in group),
                  "N with different geometric vs linked dark parent:", sum(r["geo_dark"] not in ("", r["dark_index"]) for r in selected))
        ref, rb = by_format["reference"], by_format["rebuilt"]
        print("cross-format exclusive electron keys:", len(set(ref) - set(rb)), len(set(rb) - set(ref)))
        changed = Counter()
        for k in ref.keys() & rb.keys():
            for field in ref[k]:
                if field not in ("wpl", "format") and ref[k][field] != rb[k][field]:
                    changed[field] += 1
        print("differences in shared preselected rows:", dict(changed))
