# -----------------------------------------------------------------------------
# collect_composition.py
# Verify the electromagnetic composition and compare matched region-A event IDs.
# -----------------------------------------------------------------------------
import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from coffea.util import load

from sidm.studies.run3_task3.electrons.collect_yield_results import COMMON_CHOICES, ROUTES, WPL, collect, lfn, write_csv


GROUP_FIELDS = ("point", "format", "choice")
EVENT_FIELDS = ("chunk", "run", "lumi", "event")
COMPOSITIONS = ("electron_only", "photon_only", "both")


def read_csv(path):
    """Read one study CSV as rows with named columns."""
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def file_keys(path):
    """Return the category and region-A identities from a yield study."""
    rows = read_csv(path)
    keys = {(row["selection"], *(row[field] for field in GROUP_FIELDS + EVENT_FIELDS))
            for row in rows}
    if len(keys) != len(rows):
        raise ValueError(f"Duplicate event rows in {path}")
    return keys


def composition_name(n_electrons, n_photons):
    """Name the three electromagnetic constituent categories."""
    if n_electrons and n_photons:
        return "both"
    if n_electrons:
        return "electron_only"
    return "photon_only"


def save_composition(manifest, reference, rebuilt, thresholds, previous, output):
    """Validate the previous cutflows and IDs, then save the new composition results."""
    cuts = json.loads(thresholds.read_text())["cuts"]
    collect(manifest, reference, rebuilt, output, cuts)

    ids_file = "selected_event_ids.csv"
    current_ids = file_keys(output / ids_file)
    previous_ids = file_keys(previous / ids_file)
    if current_ids != previous_ids:
        raise ValueError(
            f"Previous event identities did not reproduce: {len(previous_ids - current_ids)} "
            f"lost, {len(current_ids - previous_ids)} gained"
        )
    if (output / "raw_cutflows.csv").read_bytes() != (previous / "raw_cutflows.csv").read_bytes():
        # Batch order can change when Condor retries a group of chunks.
        if sorted(read_csv(output / "raw_cutflows.csv"), key=lambda row: sorted(row.items())) != sorted(
            read_csv(previous / "raw_cutflows.csv"), key=lambda row: sorted(row.items())
        ):
            raise ValueError("Previous cutflow totals did not reproduce")

    manifest_rows = read_csv(manifest)
    points = list(dict.fromkeys(row["point"] for row in manifest_rows))
    input_counts = Counter()
    for row in manifest_rows:
        input_counts[row["point"]] += int(row["events"])
    input_counts["total"] = sum(input_counts.values())

    composition_by_event = {}
    counts = Counter()
    for route, directory in zip(ROUTES, (reference, rebuilt)):
        manifest_by_path = {lfn(row[route]): row for row in manifest_rows}
        for batch in sorted(directory.glob("*.coffea")):
            for chunk in load(str(batch))["chunks"]:
                row = manifest_by_path[lfn(chunk["path"])]
                point = row["point"]
                for choice, result in chunk["results"].items():
                    for jet in result["composition"]:
                        n_electrons, n_photons = jet["n_electrons"], jet["n_photons"]
                        if min(n_electrons, n_photons) < 0 or n_electrons + n_photons < 1:
                            raise ValueError(f"Invalid constituent counts in {row['chunk']}: {jet}")
                        key = (point, route, choice, row["chunk"],
                               str(jet["run"]), str(jet["lumi"]), str(jet["event"]))
                        if key in composition_by_event:
                            raise ValueError(f"Duplicate jet composition for {key}")
                        kind = composition_name(n_electrons, n_photons)
                        composition_by_event[key] = (n_electrons, n_photons, kind)
                        counts[point, route, choice, kind] += 1
                        counts["total", route, choice, kind] += 1

    expected_ids = {key[1:] for key in current_ids if key[0] == "region_A"}
    if composition_by_event.keys() != expected_ids:
        raise ValueError("Expected exactly one electromagnetic lepton jet per region-A event")

    write_csv(output / "composition_event_ids.csv",
              (*GROUP_FIELDS, *EVENT_FIELDS, "n_electrons", "n_photons", "composition"),
              ((*key, *values) for key, values in sorted(composition_by_event.items())))
    summary = []
    for point in (*points, "total"):
        for route in ROUTES:
            choices = (*COMMON_CHOICES, WPL) if route == "rebuilt" else COMMON_CHOICES
            for choice in choices:
                composition_counts = [counts[point, route, choice, kind] for kind in COMPOSITIONS]
                summary.append((point, route, choice,
                                input_counts[point], sum(composition_counts), *composition_counts))
    write_csv(output / "composition_counts.csv",
              (*GROUP_FIELDS, "n_events", "region_A", *COMPOSITIONS), summary)

    comparison_rows = []
    for point in points:
        for choice in COMMON_CHOICES:
            comparison_rows.extend(format_differences(composition_by_event, point, choice))
    write_csv(output / "paired_format_differences.csv",
              ("point", "choice", *EVENT_FIELDS, "reference_n_electrons", "reference_n_photons",
               "reference_composition", "rebuilt_n_electrons", "rebuilt_n_photons",
               "rebuilt_composition"), comparison_rows)
    print(f"Reproduced {len(previous_ids)} selected ID rows and all cutflows")
    print(f"Classified {len(composition_by_event)} selected electromagnetic lepton jets")
    print(f"Found {len(comparison_rows)} constituent count differences between formats")


def format_differences(composition_by_event, point, choice):
    """Return matched jets whose constituent counts differ between formats."""
    reference = {key[3:]: value for key, value in composition_by_event.items()
                 if key[:3] == (point, "reference", choice)}
    rebuilt = {key[3:]: value for key, value in composition_by_event.items()
               if key[:3] == (point, "rebuilt", choice)}
    return [(point, choice, *key, *reference[key], *rebuilt[key])
            for key in sorted(reference.keys() & rebuilt.keys()) if reference[key] != rebuilt[key]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Collect matched region-A jet composition")
    for argument in ("manifest", "reference", "rebuilt", "thresholds", "previous", "output"):
        parser.add_argument(argument, type=Path)
    options = parser.parse_args()
    save_composition(options.manifest, options.reference, options.rebuilt, options.thresholds,
                     options.previous, options.output)
