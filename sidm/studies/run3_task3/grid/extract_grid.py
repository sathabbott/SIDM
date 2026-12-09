# -----------------------------------------------------------------------------
# extract_grid.py
# Validate merged 2024 v2 signal coverage and extract the nominal ABCD yields.
# -----------------------------------------------------------------------------

import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path
import sys

from coffea.util import load

from sidm import BASE_DIR

sys.path.insert(0, str(Path(BASE_DIR) / "studies" / "limit_plotting"))
from sidm.studies.limit_plotting import shape_tools


LUMI_PB = 109288.88952828577
SIGMA_REF_PB = 0.001
CHANNELS = ("SR_4mu", "SR_2mu2e")
WEIGHTS = ("uncorrected", "nominal", "pileupUp", "pileupDown")


def store_path(url):
    """Return a logical file name for comparing files listed via different redirectors."""
    return "/store/" + str(url).split("/store/", 1)[1]


def wilson_68(count, denominator):
    """Return the one-standard-deviation Wilson interval for a binomial efficiency."""
    rate = count / denominator
    scale = 1 + 1 / denominator
    center = (rate + 0.5 / denominator) / scale
    half_width = math.sqrt(rate * (1 - rate) / denominator
                           + 0.25 / denominator**2) / scale
    return max(0, center - half_width), min(1, center + half_width)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("merged", type=Path, help="EOS-mounted directory of merged signal files")
parser.add_argument("census", type=Path, help="Pinned gzip-compressed v2 census CSV")
parser.add_argument("inventory", type=Path, help="Output of inventory.py")
parser.add_argument("output", type=Path, help="Output directory for the grid tables")
parser.add_argument("--batch", choices=("pilot", "small", "large"),
                    help="Extract one complete campaign batch")
args = parser.parse_args()

with args.inventory.open(newline="") as source:
    inventory = {row["sample"]: row for row in csv.DictReader(source)}

pilot_points = {"4Mu_500GeV_1p2GeV_1p9mm", "2Mu2E_500GeV_1p2GeV_1p9mm"}
is_pilot = args.batch == "pilot"
expected = pilot_points if is_pilot else set(inventory)
if args.batch in ("small", "large"):
    files_per_point = {"small": 4, "large": 120}[args.batch]
    expected = {name for name, row in inventory.items()
                if int(row["nano_files"]) == files_per_point}
available = {path.stem for path in args.merged.glob("*.coffea")}
if expected != available:
    raise ValueError(f"Merge coverage differs. Missing {sorted(expected - available)}, "
                     f"extra {sorted(available - expected)}")

census_by_point = defaultdict(dict)
with gzip.open(args.census, "rt", newline="") as source:
    for row in csv.DictReader(source):
        if row["era"] != "2024" or (is_pilot and row["chunk"] != "j000"):
            continue
        census_by_point[row["sample"]][store_path(row["url"])] = row

shape_tools.dt.use_campaign("systematics_v4")
regions = shape_tools.dt.ABCD_REGIONS
results = []
coverage = []
for name in sorted(expected):
    point = inventory[name]
    eos_sample = point["gridpack"].removesuffix("_gridpack.tar.xz")
    eos_sample += "_ctau-" + point["ctau_mm"].replace(".", "p")
    census_files = census_by_point[eos_sample]
    if not census_files:
        raise ValueError(f"Missing census entries for {name} ({eos_sample})")

    merged = load(str(args.merged / f"{name}.coffea"))
    if set(merged["out"]) != {name} or merged["exception"]:
        raise ValueError(f"Unexpected samples or Runner exception for {name}")
    sample = merged["out"][name]
    metadata = sample["metadata"]
    for key, expected_value in (("is_data", False), ("year", "2024"),
                                ("production", "run3_v2"), ("gen_filter_eff", 1.0),
                                ("unweighted_hist", False), ("corrections", "pileup")):
        if set(metadata[key]) != {expected_value}:
            raise ValueError(f"Expected {key}={expected_value!r} for {name}: {metadata[key]}")

    processed = {store_path(item.filename): item for item in merged["processed"]}
    if set(processed) != set(census_files) or len(processed) != len(merged["processed"]):
        raise ValueError(f"Missing, unexpected or repeated processed files for {name}")
    for file, item in processed.items():
        counts = census_files[file]
        entries = int(counts["events"])
        # Positive unit weights imply both generator moments equal the event count.
        if (item.entrystart != 0 or item.entrystop != entries
                or float(counts["genEventSumw"]) != entries
                or float(counts["genEventSumw2"]) != entries):
            raise ValueError(f"Unexpected file coverage or generator counts for {file}")
    n_generated = sum(int(census_row["events"]) for census_row in census_files.values())
    if metadata["n_evts"] != n_generated or metadata["scaled_sum_weights"] != n_generated:
        raise ValueError(f"Unexpected generated event total or weight sum for {name}: {metadata}")

    # The standard campaign postprocess and merge apply L × 1 fb / full sumw.
    # Undo this once to recover the selected weight sum and its MC variance.
    scale = LUMI_PB * SIGMA_REF_PB / n_generated
    corrected_total = metadata["scaled_sum_weights_corrected"]["pileup"]
    if not math.isfinite(corrected_total) or corrected_total <= 0:
        raise ValueError(f"Invalid pileup-corrected generator yield for {name}")
    coverage.append((name, len(processed), n_generated, corrected_total,
                     corrected_total / n_generated))

    for channel in CHANNELS:
        h = sample["hists"][shape_tools.SIXD_HISTS[channel]]
        if not set(WEIGHTS) <= set(h.axes["syst"]):
            raise ValueError(f"Missing weight categories in {name} ({channel})")
        for weight in WEIGHTS:
            by_plane = {
                plane: shape_tools.region_shapes_6d(sample, channel, plane,
                                                    sample_name=name, syst=weight)
                for plane in shape_tools.PLANES
            }
            if not math.isclose(by_plane["iso_iso"][0].sumw.sum(),
                                by_plane["iso_dphi"][0].sumw.sum(), abs_tol=1e-12):
                raise ValueError(f"ABCD planes disagree in region A for {name} ({channel})")
            for region, shape in by_plane["iso_dphi"].items():
                projected = float(shape.sumw.sum())
                sumw = projected / scale
                sumw2 = float(shape.sumw2.sum()) / scale**2
                if not math.isfinite(sumw + sumw2) or min(sumw, sumw2) < 0:
                    raise ValueError(f"Invalid {weight} yield in {name} {channel} {regions[region]}")
                raw, lower, upper = "", "", ""
                if weight == "uncorrected":
                    raw = round(sumw)
                    if not (math.isclose(sumw, raw, abs_tol=1e-6)
                            and math.isclose(sumw2, raw, abs_tol=1e-6)
                            and 0 <= raw <= n_generated):
                        raise ValueError(f"Uncorrected yield disagrees with unit weights in {name}")
                    lower, upper = wilson_68(raw, n_generated)
                results.append((name, point["generated_channel"], point["mB_GeV"],
                                point["mZd_GeV"], point["ctau_mm"], channel, regions[region],
                                weight, n_generated, raw, sumw, sumw2,
                                sumw / n_generated, lower, upper, projected))
    print(f"{name}: {len(processed)} files, {n_generated} generated events", flush=True)

args.output.mkdir(parents=True, exist_ok=True)
with (args.output / "grid-coverage.csv").open("w", newline="") as output:
    writer = csv.writer(output)
    writer.writerow(["sample", "files", "generated_events", "sumw_pileup", "mean_pileup"])
    writer.writerows(coverage)
with (args.output / "grid-yields.csv").open("w", newline="") as output:
    writer = csv.writer(output)
    writer.writerow(["sample", "generated_channel", "mB_GeV", "mZd_GeV", "ctau_mm",
                     "reconstructed_channel", "region", "weight", "generated_events",
                     "count", "pre_lumi_sumw", "pre_lumi_sumw2", "yield_over_generated",
                     "raw_68_low", "raw_68_high", "events_per_fb"])
    writer.writerows(results)
