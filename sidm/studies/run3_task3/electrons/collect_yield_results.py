# -----------------------------------------------------------------------------
# collect_yield_results.py
# Verify all matched input rows were processed, then compare selected event IDs.
# -----------------------------------------------------------------------------
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from coffea.util import load


ROUTES = ("reference", "rebuilt")
SELECTIONS = ("category", "region_A")
COMMON_CHOICES = ("off", "Winter22_WP80", "Winter22_WP90", "Winter22_tuned")
WPL = "Fall17V2_WPL"


def lfn(path):
    """Get the EOS LFN so the mount and xrootd URLs compare equal."""
    return path[path.index("/store/"):] if "/store/" in path else path


def write_csv(output, headers, rows):
    """Write rows under their explicit column names."""
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(headers)
        writer.writerows(rows)


def collect(manifest, reference, rebuilt, output, thresholds):
    """Verify campaign coverage and save raw yields, cutflows, and event sets."""
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or len({(r["point"], r["chunk"]) for r in rows}) != len(rows):
        raise ValueError(f"Expected a nonempty manifest without duplicate chunk names: {manifest}")
    counts = Counter()
    chunk_counts = Counter()
    for row in rows:
        counts[row["point"]] += int(row["events"])
        chunk_counts[row["point"]] += 1

    input_ids = {}
    selected = defaultdict(set)
    cutflows = Counter()
    choices_present = {}
    for route, directory in zip(ROUTES, (reference, rebuilt)):
        lookup = {lfn(row[route]): row for row in rows}
        expected_choices = set(COMMON_CHOICES) if thresholds is not None else set(COMMON_CHOICES[:-1])
        if route == "rebuilt":
            expected_choices.add(WPL)
        choices_present[route] = expected_choices
        seen = set()
        for batch in sorted(directory.glob("*.coffea")):
            receipt = load(str(batch))
            if receipt["thresholds"] != thresholds:
                raise ValueError(f"{batch} used thresholds {receipt['thresholds']}, expected {thresholds}")
            for chunk in receipt["chunks"]:
                path = lfn(chunk["path"])
                if path in seen or path not in lookup or chunk["route"] != route:
                    raise ValueError(f"Unexpected or duplicate {route} chunk: {path}")
                seen.add(path)
                row = lookup[path]
                point = row["point"]
                chunk_name = row["chunk"]
                chunk_key = (point, chunk_name)
                keys = {tuple(key) for key in chunk["input_ids"]}
                if len(keys) != int(row["events"]) or len(keys) != chunk["n_events"]:
                    raise ValueError(f"Input coverage disagrees with the manifest in {route} {chunk_name}")
                if route == "reference":
                    input_ids[chunk_key] = keys
                elif keys != input_ids[chunk_key]:
                    raise ValueError(f"The two input formats have different event IDs in {chunk_name}")
                if set(chunk["results"]) != expected_choices:
                    raise ValueError(f"{route} {chunk_name} did not process exactly {expected_choices}")
                for choice, result in chunk["results"].items():
                    for selection in SELECTIONS:
                        events = {(chunk_name, *key) for key in result[selection]}
                        selected[point, selection, route, choice].update(events)
                    for cut_name, n_raw in result["cutflow"].items():
                        cutflows[point, route, choice, cut_name] += n_raw
        if seen != set(lookup):
            raise ValueError(f"Missing {route} results for {sorted(set(lookup) - seen)}")

    yields = []
    selected_rows = []
    for key, events in sorted(selected.items()):
        yields.append((*key, chunk_counts[key[0]], counts[key[0]], len(events)))
        selected_rows.extend((*key, *event) for event in sorted(events))

    comparison_choices = [(("reference", choice), ("rebuilt", choice))
                          for choice in COMMON_CHOICES if choice in choices_present["reference"]]
    comparison_choices.extend((("rebuilt", WPL), (route, choice)) for route in ROUTES
                              for choice in COMMON_CHOICES if choice in choices_present[route])
    comparison_choices.extend(((route, "off"), (route, choice)) for route in ROUTES
                              for choice in COMMON_CHOICES[1:] if choice in choices_present[route])
    paired = []
    migrations = []
    for point in sorted(counts):
        for selection in SELECTIONS:
            for left, right in comparison_choices:
                left_ids = selected[point, selection, *left]
                right_ids = selected[point, selection, *right]
                left_only = left_ids - right_ids
                right_only = right_ids - left_ids
                paired.append((point, selection, *left, *right, counts[point], len(left_ids),
                               len(right_ids), len(left_ids & right_ids), len(left_only), len(right_only)))
                for kind, events in (("left_only", left_only), ("right_only", right_only)):
                    migrations.extend((point, selection, *left, *right, kind, *event)
                                      for event in sorted(events))

    yield_headers = ("point", "selection", "format", "choice")
    pair_headers = ("point", "selection", "left_format", "left_choice", "right_format", "right_choice")
    ids = ("chunk", "run", "lumi", "event")
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "raw_yields.csv", (*yield_headers, "n_chunks", "n_events", "n_selected"), yields)
    write_csv(output / "selected_event_ids.csv", (*yield_headers, *ids), selected_rows)
    write_csv(output / "paired_yields.csv",
              (*pair_headers, "n_events", "n_left", "n_right", "n_both", "left_only", "right_only"), paired)
    write_csv(output / "event_migrations.csv", (*pair_headers, "selected_only_on", *ids), migrations)
    write_csv(output / "raw_cutflows.csv", ("point", "format", "choice", "cut", "n_pass"),
              ((*key, count) for key, count in cutflows.items()))
    (output / "coverage.json").write_text(json.dumps(dict(matched_events=counts, matched_chunks=chunk_counts,
                                                         thresholds=thresholds), indent=2) + "\n")
    print(f"Verified paired coverage of {dict(counts)} events across {dict(chunk_counts)} chunks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("manifest", "reference", "rebuilt", "output"):
        parser.add_argument(argument, type=Path)
    parser.add_argument("--thresholds", type=Path)
    args = parser.parse_args()
    cuts = json.loads(args.thresholds.read_text())["cuts"] if args.thresholds else None
    collect(args.manifest, args.reference, args.rebuilt, args.output, cuts)
