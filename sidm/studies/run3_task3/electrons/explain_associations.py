# -----------------------------------------------------------------------------
# explain_associations.py
# Count failed photon cuts, shared associations, and changes in region-A yields.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def read_table(path):
    """Read one results table into a list of plain records."""
    with path.open() as source:
        return list(csv.DictReader(source))


def main(args):
    """Summarize overlaps using distinct electron, photon and event identities."""
    pairs = [r for r in read_table(args.folder / "associations.csv") if r["format"] == "rebuilt"]
    probes = [r for r in read_table(args.folder / "electrons.csv") if r["format"] == "rebuilt"]
    decisions = defaultdict(set)
    for row in read_table(args.selected):
        if row["selection"] == "region_A" and row["format"] == "rebuilt":
            decisions[row["choice"]].add(tuple(row[k] for k in ("point", "chunk", "run", "lumi", "event")))
    fields = ("point", "chunk", "run", "lumi", "event")
    for point in ["0p2", "2p0", "19p0", "all"]:
        subset = [r for r in pairs if point in ("all", r["point"])]
        den = [r for r in probes if point in ("all", r["point"])]
        print(point)
        for flag in ("raw", "clustered"):
            these = [r for r in subset if int(r[flag])]
            phs = {tuple(r[k] for k in (*fields, "photon_index")): r for r in these}
            print(flag, "unique photons", len(phs), "near multiple probes",
                  sum(int(r["n_probe_within_dr"]) > 1 for r in phs.values()),
                  "near multiple preselected signal electrons",
                  sum(int(r["n_signal_e_within_dr"]) > 1 for r in phs.values()),
                  "near multiple stored electrons", sum(int(r["n_raw_e_within_dr"]) > 1 for r in phs.values()))
        print("Distinct failed-cut combinations, by electron–photon pair", Counter(
            tuple(k.removeprefix("cut_") for k, v in r.items() if k.startswith("cut_") and v == "0")
            for r in subset))
        print("Distinct failed-cut combinations, by electron with a nearby photon", Counter(
            tuple(sorted({k.removeprefix("cut_") for r in candidates for k, v in r.items()
                          if k.startswith("cut_") and v == "0"}))
            for e in den if int(e["raw"]) and not int(e["passed"])
            for candidates in [[r for r in subset if all(r[k] == e[k] for k in (*fields, "electron_index"))]]))
        for flag in ("clustered", "region_a_em"):
            events = {tuple(r[k] for k in fields) for r in subset if int(r[flag])}
            print(flag, "WPL, WP90 region-A membership among associated events", Counter(
                (key in decisions["Fall17V2_WPL"], key in decisions["Winter22_WP90"]) for key in events))
        print("Events with denominator probe WPL, WP90 region-A membership", Counter(
            (key in decisions["Fall17V2_WPL"], key in decisions["Winter22_WP90"]) for key in
            {tuple(r[k] for k in fields) for r in den}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("selected", type=Path)
    main(parser.parse_args())
