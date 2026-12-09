# -----------------------------------------------------------------------------
# registered_coverage.py
# Describe the matched registered simulation pairs used by both campaign YAMLs.
# -----------------------------------------------------------------------------
import argparse
import csv
import re
from pathlib import Path

import yaml

from sidm import BASE_DIR

PILOT_POINTS = {"Ob", "Od"}
CATALOG = "signal_run3_matched_2024.yaml"


def coverage(catalog, pilot=False):
    """Yield matched chunk paths and expected entry counts from the catalog."""
    sections = yaml.safe_load(catalog.read_text(encoding="utf8"))
    reference = sections["exoNanoAOD_v2"]
    rebuilt = sections["miniaod_ws20"]
    assert set(reference["samples"]) == set(rebuilt["samples"])

    def file_url(section, entry, file):
        """Use the same redirector as the campaign filelist on LPC."""
        url = section["path"] + entry["path"] + file
        return url.replace("root://xcache//", "root://cmseos.fnal.gov//", 1)

    for sample, ref in reference["samples"].items():
        mini = rebuilt["samples"][sample]
        for before, after in zip(ref["files"], mini["files"], strict=True):
            match = re.fullmatch(r"(O[a-h])_([hs]\d{3})\.root", after)
            if not match or not before.endswith(f"_{match[2]}.root"):
                raise ValueError(f"Catalog files do not identify the same chunk: {before}, {after}")
            point, chunk = match.groups()
            if pilot and (point not in PILOT_POINTS or chunk != "s000"):
                continue
            yield {
                "point": point,
                "sample": sample,
                "chunk": chunk,
                "events": 200 if chunk.startswith("h") else 500,
                "EXONanoAOD": file_url(reference, ref, before),
                "MiniAOD_made": file_url(rebuilt, mini, after),
            }


def main():
    """Write the coverage CSV consumed by the paired collectors."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--catalog", type=Path, default=Path(BASE_DIR) / "configs/ntuples" / CATALOG)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    rows = list(coverage(args.catalog, args.pilot))
    expected_pairs = 2 if args.pilot else 52
    if len(rows) != expected_pairs:
        raise ValueError(f"Expected {expected_pairs} pairs; found {len(rows)}.")
    with args.output.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
