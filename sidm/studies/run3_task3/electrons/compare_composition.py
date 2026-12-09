#!/usr/bin/env python3
# --------------------------------------------------------------------------
# compare_composition.py | Match the selected electromagnetic jet across IDs.
# Count transitions only among events passing region A with both WPL and WP90.
# --------------------------------------------------------------------------
import argparse
from collections import Counter
import csv
from pathlib import Path


def compare(rows_path, previous_path, output):
    """Check region-A IDs and count composition changes within their intersection."""
    key_fields = ["point", "chunk", "run", "lumi", "event"]
    samples = {}
    with rows_path.open() as file:
        for row in csv.DictReader(file):
            key = tuple(row[k] for k in key_fields)
            ele, pho = int(row["n_electrons"]), int(row["n_photons"])
            assert ele + pho >= 1
            label = "both" if ele and pho else "electron_only" if ele else "photon_only"
            assert label == row["composition"]
            sample = samples.setdefault((row["format"],row["choice"]), {})
            assert key not in sample
            sample[key] = (ele, pho, label)

    previous = {}
    with previous_path.open() as file:
        for row in csv.DictReader(file):
            if row["selection"] == "region_A":
                previous.setdefault((row["format"],row["choice"]), set()).add(tuple(row[k] for k in key_fields))
    assert samples.keys() == previous.keys()
    for sample, jets in samples.items():
        assert jets.keys() == previous[sample]
        fmt, choice = sample
        if fmt == "reference":
            other = samples["rebuilt",choice]
            same = jets.keys() & other.keys()
            differences = sum(jets[k] != other[k] for k in same)
            print(choice, "cross-format common region-A events", len(same),
                  "with different electron or photon counts", differences)
    wpl = samples["rebuilt","Fall17V2_WPL"]
    wp90 = samples["rebuilt","Winter22_WP90"]
    counts = Counter()
    for key in wpl.keys() | wp90.keys():
        before = wpl[key][2] if key in wpl else "outside_A"
        after = wp90[key][2] if key in wp90 else "outside_A"
        counts[key[0], before, after] += 1
        counts["all", before, after] += 1
    with output.open("w",newline="") as file:
        table = csv.writer(file)
        table.writerow(["point","wpl_em_jet","wp90_em_jet","events"])
        for k,count in sorted(counts.items()):
            table.writerow([*k,count])


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    for column in ("composition_rows","previous_event_ids","output"):
        parser.add_argument(column,type=Path)
    args=parser.parse_args()
    compare(args.composition_rows,args.previous_event_ids,args.output)
