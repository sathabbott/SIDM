# -----------------------------------------------------------------------------
# export_mass_shapes.py
# Retrieve the old-v2 mass bins needed for the paired MiniAOD comparison.
# -----------------------------------------------------------------------------

import argparse
import csv
from decimal import Decimal
import math
from pathlib import Path
import sys

from coffea.util import load
import numpy as np

from sidm import BASE_DIR

sys.path.insert(0, str(Path(BASE_DIR) / "studies" / "limit_plotting"))
from sidm.studies.limit_plotting import shape_tools


COORDINATES = ("mB_GeV", "mZd_GeV", "ctau_mm")
CHANNELS = ("SR_4mu", "SR_2mu2e")
WEIGHTS = ("uncorrected", "nominal", "pileupUp", "pileupDown")
LUMI_TIMES_XS = 109288.88952828577 * 0.001


def read_rows(path):
    """Read a saved campaign table."""
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def point_key(row):
    """Identify a mass and lifetime hypothesis without formatting dependence."""
    return tuple(Decimal(row[key]) for key in COORDINATES)


def table_key(row):
    """Identify a yield checked against the full grid export."""
    return tuple(row[key] for key in ("sample", "reconstructed_channel", "region", "weight"))


def iso_iso_integral(histogram, channel, weight, region):
    """Independently integrate the nominal iso-iso quadrant over all accepted mass bins."""
    selection = shape_tools.NOMINAL
    if (not selection.apply_disp or selection.disp_legs != "both" or selection.invert_disp
            or selection.iso_floor is not None or selection.mass_ceiling is not None):
        raise ValueError("The independent check expects the pinned nominal selection")
    control = (region in (1, 3), region in (2, 3))
    channel_value = shape_tools.dt.CHANNELS[channel].selection
    indexes = []
    for axis in histogram.axes:
        if axis.name in ("channel", "syst"):
            indexes.append([list(axis).index(channel_value if axis.name == "channel" else weight)])
            continue
        # A lower/upper edge for each bin, including the ROOT-style flow bins.
        lower = np.r_[-np.inf, axis.edges]
        upper = np.r_[axis.edges, np.inf]
        if axis.name in ("iso0", "iso1"):
            mask = lower >= selection.iso_control if control[int(axis.name[-1])] else upper <= selection.iso_cut
        elif axis.name == "abs_dphi":
            mask = lower >= selection.dphi_cut
        elif axis.name == "ljlj_mass":
            mask = lower >= selection.mass_floor
        elif axis.name == "disp1" and channel == "SR_2mu2e":
            mask = lower >= selection.lost_hit_min
        elif axis.name in ("disp0", "disp1"):
            mask = upper <= selection.pixel_hit_max
        else:
            raise ValueError(f"Unknown histogram axis {axis.name}")
        indexes.append(np.flatnonzero(mask))
    view = histogram.view(flow=True)
    indices = np.ix_(*indexes)
    return view["value"][indices].sum(), view["variance"][indices].sum()


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("grid_work", type=Path, help="CMSLPC v2 workspace holding the checked yield exports")
parser.add_argument("eos_base", type=Path, help="EOS mount path to the common campaign prefix")
parser.add_argument("requests", type=Path, help="Directory containing the ranked, pilot and retained request CSVs")
parser.add_argument("output", type=Path, help="Destination directory for CSVs")
parser.add_argument("--samples", type=Path, help="Text file of exact v2 sample names for a custom export")
args = parser.parse_args()

inventory = {row["sample"]: row for row in read_rows(args.grid_work / "sample-inventory.csv")}
if args.samples:
    names = set(args.samples.read_text().split())
    if not names or names - inventory.keys():
        raise ValueError(f"Expected nonempty list of known v2 samples, unknown {sorted(names - inventory.keys())}")
    samples = {name: inventory[name] for name in names}
else:
    choices = {
        point_key(row)
        for manifest in ("batch01.csv", "batch02.csv", "pilot.csv", "retained.csv")
        for row in read_rows(args.requests / manifest)
    }
    if len(choices) != 9:
        raise ValueError(f"Expected nine mass/lifetime hypotheses, found {len(choices)}")
    samples = {name: row for name, row in inventory.items() if point_key(row) in choices}
    for hypothesis in choices:
        generated = {row["generated_channel"] for row in samples.values() if point_key(row) == hypothesis}
        if generated != {"4Mu", "2Mu2E"}:
            raise ValueError(f"Missing a generated topology at {hypothesis}")

shape_tools.dt.use_campaign("systematics_v4")
yields = {}
for batch in ("small", "large"):
    for row in read_rows(args.grid_work / f"{batch}-results" / "grid-yields.csv"):
        if row["sample"] in samples:
            key = table_key(row)
            if key in yields:
                raise ValueError(f"Repeated verified yield {key}")
            yields[key] = row

shape_rows = []
check_rows = []
for name, point in sorted(samples.items()):
    batch = {4: "small", 120: "large"}[int(point["nano_files"])]
    sample_file = args.eos_base.parent / f"{args.eos_base.name}_{batch}" / "merged" / f"{name}.coffea"
    merged = load(str(sample_file))
    if set(merged["out"]) != {name} or merged["exception"]:
        raise ValueError(f"Unexpected sample contents or Runner exception: {sample_file}")
    sample = merged["out"][name]
    metadata = sample["metadata"]
    n_generated = int(point["nano_events"])
    if (set(metadata["is_data"]) != {False} or set(metadata["year"]) != {"2024"}
            or set(metadata["production"]) != {"run3_v2"} or set(metadata["corrections"]) != {"pileup"}
            or set(metadata["gen_filter_eff"]) != {1.0} or set(metadata["unweighted_hist"]) != {False}
            or metadata["n_evts"] != n_generated or metadata["scaled_sum_weights"] != n_generated
            or len(merged["processed"]) != int(point["nano_files"])):
        raise ValueError(f"Unexpected sample coverage or normalization: {sample_file}")
    scale = LUMI_TIMES_XS / n_generated
    for channel in CHANNELS:
        histogram = sample["hists"][shape_tools.SIXD_HISTS[channel]]
        for weight in WEIGHTS:
            by_plane = {plane: shape_tools.region_shapes_6d(
                sample, channel, plane, sample_name=name, syst=weight
            ) for plane in shape_tools.PLANES}
            for region, symbol in shape_tools.dt.ABCD_REGIONS.items():
                for plane, shapes in by_plane.items():
                    shape = shapes[region]
                    sumw, sumw2 = shape.sumw / scale, shape.sumw2 / scale**2
                    if (not np.isfinite(sumw).all() or not np.isfinite(sumw2).all()
                            or np.any(sumw < 0) or np.any(sumw2 < 0)):
                        raise ValueError(f"Invalid MC weights: {name}, {channel}, {plane}, {symbol}, {weight}")
                    comparison = "grid_yields" if plane == "iso_dphi" else "independent_histogram_integral"
                    if plane == "iso_dphi":
                        row = yields[(name, channel, symbol, weight)]
                        if int(row["generated_events"]) != n_generated:
                            raise ValueError(f"Unexpected checked yield denominator for {name}")
                        check_sumw, check_sumw2 = (float(row[k]) for k in ("pre_lumi_sumw", "pre_lumi_sumw2"))
                    else:
                        integrated, variance = iso_iso_integral(histogram, channel, weight, region)
                        check_sumw, check_sumw2 = integrated / scale, variance / scale**2
                    if not (math.isclose(sumw.sum(), check_sumw, abs_tol=1e-10)
                            and math.isclose(sumw2.sum(), check_sumw2, abs_tol=1e-10)):
                        raise ValueError(f"Integral differs: {name}, {channel}, {plane}, {symbol}, {weight}")
                    if weight == "uncorrected" and not (
                        np.allclose(sumw, np.round(sumw), atol=1e-9, rtol=0)
                        and np.allclose(sumw, sumw2, atol=1e-9, rtol=1e-10)
                    ):
                        raise ValueError(f"Unit generator weights disagree in {name}, {channel}, {plane}, {symbol}")
                    if region in (0, 1) and plane == "iso_iso":
                        same = by_plane["iso_dphi"][region]
                        for field in ("edges", "sumw", "sumw2"):
                            np.testing.assert_allclose(getattr(shape, field), getattr(same, field),
                                                       rtol=1e-10, atol=1e-12)
                        comparison += "+shared_region_bins"
                    common = (name, point["generated_channel"], *[point[key] for key in COORDINATES],
                              channel, plane, symbol, weight, n_generated)
                    for low, high, value, error2 in zip(shape.edges[:-1], shape.edges[1:], sumw, sumw2):
                        shape_rows.append((*common, low, high, value, error2))
                    check_rows.append((*common, sumw.sum(), sumw2.sum(), check_sumw,
                                       check_sumw2, comparison, bool(np.all(sumw == 0))))
    print(f"{name}: {n_generated} generated events; both planes checked", flush=True)

if len(yields) * 2 != len(check_rows):
    raise ValueError("Missing integrated rows from the old-v2 cross-check")
args.output.mkdir(parents=True, exist_ok=True)
header = ("sample", "generated_channel", *COORDINATES, "reconstructed_channel",
          "plane", "region", "weight", "generated_events")
for file_name, fields, rows in (
    ("old-v2-mass-shapes.csv", ("mass_low_GeV", "mass_high_GeV", "pre_lumi_sumw", "pre_lumi_sumw2"), shape_rows),
    ("old-v2-mass-shape-checks.csv", ("pre_lumi_sumw", "pre_lumi_sumw2", "check_sumw",
                                   "check_sumw2", "comparison", "all_bins_zero"), check_rows),
):
    with (args.output / file_name).open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow((*header, *fields))
        writer.writerows(rows)
print(f"Exported {len(shape_rows)} mass bins and {len(check_rows)} integral checks.")
