# -----------------------------------------------------------------------------
# export_raw.py
# Export raw counts and event IDs from paired uncorrected histograms and traces.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import defaultdict
from pathlib import Path

FORMATS = {"EXONanoAOD": "reference", "MiniAOD_made": "rebuilt"}


def read_table(path):
    """Read a paired campaign table or its coverage manifest."""
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_table(path, columns, rows):
    """Write the schema even when a study finds zero migrations."""
    with path.open("w", encoding="utf8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)


def main():
    """Write the raw-benchmark table schema used in normalization and comparisons."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("paired", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    inputs = defaultdict(int)
    coverage = read_table(args.coverage)
    for row in coverage:
        inputs[row["point"]] += int(row["events"])
    write_table(args.out / "coverage.csv", coverage[0].keys(), (row.values() for row in coverage))

    selected = defaultdict(set)
    for row in read_table(args.paired / "selected-ids.csv"):
        point, channel, fmt = row["point"], row["channel"], FORMATS[row["format"]]
        event = tuple(row[key] for key in ("chunk", "run", "luminosityBlock", "event"))
        selected[point, channel, "category", fmt].add(event)
        if row["region_A"] == "True":
            selected[point, channel, "region_A", fmt].add(event)

    flow = defaultdict(dict)
    for row in read_table(args.paired / "cutflows.csv"):
        key = tuple(row[key] for key in ("point", "channel", "cut_index", "cut"))
        flow[key][row["format"]] = row["raw"]
    columns = ["point", "channel", "cut_index", "cut", *FORMATS]
    write_table(args.out / "cutflows.csv", columns,
                ((*key, *(row[fmt] for fmt in FORMATS)) for key, row in flow.items()))

    yields, event_rows, migrations = [], [], []
    for point, channel in sorted({key[:2] for key in flow}):
        for stage in ("category", "region_A"):
            exo, mini = (selected[point, channel, stage, fmt] for fmt in FORMATS.values())
            only_exo, only_mini = exo - mini, mini - exo
            yields.append((point, channel, stage, inputs[point], len(exo), len(mini),
                           len(only_exo), len(only_mini)))
            for fmt, events in (("reference", exo), ("rebuilt", mini)):
                event_rows.extend((point, chunk, channel, stage, fmt, run, lumi, event)
                                  for chunk, run, lumi, event in sorted(events))
            for fmt, events in (("EXO only", only_exo), ("Mini only", only_mini)):
                migrations.extend((point, chunk, channel, stage, fmt, run, lumi, event)
                                  for chunk, run, lumi, event in sorted(events))

    columns = ["point", "channel", "selection", "inputs", *FORMATS, "EXO_only", "Mini_only"]
    write_table(args.out / "raw-yields.csv", columns, yields)
    columns = ["point", "chunk", "channel", "selection", "format", "run", "luminosityBlock", "event"]
    write_table(args.out / "selected-event-ids.csv", columns, event_rows)
    write_table(args.out / "differing-event-ids.csv", columns, migrations)
    print(f"Wrote {len(yields)} raw yield rows and {len(migrations)} stage-specific migrations.")


if __name__ == "__main__":
    main()
