# -----------------------------------------------------------------------------
# rank_grid.py
# Rank region-A projections in each reconstructed channel, for stated inputs.
# -----------------------------------------------------------------------------

import argparse
import csv
from collections import defaultdict
import math
from pathlib import Path


def read_csv(path):
    """Read a CSV of checked inputs or derived results."""
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def write_csv(path, rows):
    """Write a table using the shared keys of the result rows."""
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def ranked(rows, measure, key):
    """Rank highest first, assigning the same rank to exactly tied yields."""
    previous = None
    rank = 0
    for index, row in enumerate(sorted(rows, key=lambda value: -value[measure]), start=1):
        if row[measure] != previous:
            rank = index
        row[key] = rank
        previous = row[measure]


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("inventory", type=Path)
parser.add_argument("model_poles", type=Path)
parser.add_argument("channel_factors", type=Path)
parser.add_argument("output", type=Path)
parser.add_argument("yield_tables", nargs="+", type=Path)
args = parser.parse_args()

inventory = {row["sample"]: row for row in read_csv(args.inventory)}
poles = {int(row["mB_GeV"]): row for row in read_csv(args.model_poles)}
branching = {}
for row in read_csv(args.channel_factors):
    mass = float(row["mZd_GeV"])
    be = float(row["DarkCast_Be"])
    bmu = float(row["DarkCast_Bmu"])
    branching[mass] = {"4Mu": bmu**2, "2Mu2E": 2 * be * bmu}

by_point = defaultdict(dict)
for path in args.yield_tables:
    for row in read_csv(path):
        if row["region"] != "A":
            continue
        key = row["sample"], row["reconstructed_channel"]
        if row["weight"] in by_point[key]:
            raise ValueError(f"Duplicate weight {row['weight']} for {key}")
        by_point[key][row["weight"]] = row

channels = ("SR_4mu", "SR_2mu2e")
if set(by_point) != {(name, channel) for name in inventory for channel in channels}:
    raise ValueError("Ranking requires a complete grid in both reconstructed channels")

reference = []
combined = defaultdict(dict)
for (sample, channel), weights in sorted(by_point.items()):
    point = inventory[sample]
    gen_channel = point["generated_channel"]
    mass = int(point["mB_GeV"])
    dark_mass = float(point["mZd_GeV"])
    ctau = float(point["ctau_mm"])
    raw, nominal = weights["uncorrected"], weights["nominal"]
    n_generated, count = int(raw["generated_events"]), int(raw["count"])
    if n_generated != int(point["nano_events"]):
        raise ValueError(f"Expected full-grid statistics in {sample}: {n_generated} events")
    efficiency = count / n_generated
    expected_selected = 2500 * efficiency
    nominal_yield = float(nominal["events_per_fb"])
    nominal_sumw = float(nominal["pre_lumi_sumw"])
    nominal_mc_error = (nominal_yield * math.sqrt(float(nominal["pre_lumi_sumw2"]))
                        / nominal_sumw if nominal_sumw else 0)
    ref = {
        "sample": sample,
        "generated_channel": gen_channel,
        "reconstructed_channel": channel,
        "mB_GeV": mass,
        "mZd_GeV": dark_mass,
        "ctau_mm": ctau,
        "generated_events": n_generated,
        "selected_count": count,
        "raw_efficiency": efficiency,
        "raw_eff_68_low": float(raw["raw_68_low"]),
        "raw_eff_68_high": float(raw["raw_68_high"]),
        "raw_events_per_fb": float(raw["events_per_fb"]),
        "nominal_events_per_fb": nominal_yield,
        "nominal_events_per_fb_mc_error": nominal_mc_error,
        "pileup_up_events_per_fb": float(weights["pileupUp"]["events_per_fb"]),
        "pileup_down_events_per_fb": float(weights["pileupDown"]["events_per_fb"]),
        "group_retained_chunks": len(point["retained_complete_chunks"].split()),
        "expected_raw_selected_in_2500": expected_selected,
        "projected_fractional_counting_error_in_2500": (
            math.sqrt((1 - efficiency) / expected_selected) if expected_selected else ""
        ),
        "rank_raw": 0,
        "rank_nominal": 0,
    }
    reference.append(ref)
    combined[(channel, mass, dark_mass, ctau)][gen_channel] = ref

for reco_channel in channels:
    for gen_channel in ("4Mu", "2Mu2E"):
        points = [row for row in reference if row["reconstructed_channel"] == reco_channel
                  and row["generated_channel"] == gen_channel]
        ranked(points, "raw_efficiency", "rank_raw")
        ranked(points, "nominal_events_per_fb", "rank_nominal")

# Multiply the 1 fb projections by the probability of each forced decay.
# Applying the inclusive cross section and BR(B -> Zd Zd) then gives the
# predicted contributions of the two simulated generated final states.
model = []
for (reco_channel, mass, dark_mass, ctau), modes in sorted(combined.items()):
    if set(modes) != {"4Mu", "2Mu2E"}:
        raise ValueError(f"Missing forced decay at {(reco_channel, mass, dark_mass, ctau)}")
    pole = poles[mass]
    sigma_written = float(pole["analysis_13p6TeV_fb"])
    sigma_swapped = float(pole["overlap_assignment_only_13p6TeV_fb"])
    contribution = {mode: row["nominal_events_per_fb"] * branching[dark_mass][mode]
                    for mode, row in modes.items()}
    per_sigma = sum(contribution.values())
    raw_per_sigma = sum(row["raw_events_per_fb"] * branching[dark_mass][mode]
                        for mode, row in modes.items())
    direct_mode = {"SR_4mu": "4Mu", "SR_2mu2e": "2Mu2E"}[reco_channel]
    direct = contribution[direct_mode]
    direct_mc_error = (modes[direct_mode]["nominal_events_per_fb_mc_error"]
                       * branching[dark_mass][direct_mode])
    model.append({
        "reconstructed_channel": reco_channel,
        "mB_GeV": mass,
        "mZd_GeV": dark_mass,
        "ctau_mm": ctau,
        "weighted_4Mu_events_per_inclusive_fb_per_beta": contribution["4Mu"],
        "weighted_2Mu2E_events_per_inclusive_fb_per_beta": contribution["2Mu2E"],
        "weighted_events_per_inclusive_fb_per_beta": per_sigma,
        "raw_events_per_inclusive_fb_per_beta": raw_per_sigma,
        "events_per_beta_as_written": per_sigma * sigma_written,
        "events_per_beta_overlap_assignment": per_sigma * sigma_swapped,
        "direct_events_per_beta_as_written": direct * sigma_written,
        "direct_events_per_beta_overlap_assignment": direct * sigma_swapped,
        "direct_mc_error_per_beta_as_written": direct_mc_error * sigma_written,
        "direct_mc_error_per_beta_overlap_assignment": direct_mc_error * sigma_swapped,
        "analysis_bound_pole_assignment": pole["bound_pole_assignment"],
        "inclusive_fb_to_match_highest_bound_pole_yield": "",
        "rank_as_written": 0,
        "rank_overlap_assignment": 0,
        "rank_bound_pole_only": "",
        "rank_direct_as_written": 0,
        "rank_direct_overlap_assignment": 0,
        "rank_direct_bound_pole_only": "",
    })

for channel in channels:
    points = [row for row in model if row["reconstructed_channel"] == channel]
    ranked(points, "events_per_beta_as_written", "rank_as_written")
    ranked(points, "events_per_beta_overlap_assignment", "rank_overlap_assignment")
    ranked(points, "direct_events_per_beta_as_written", "rank_direct_as_written")
    ranked(points, "direct_events_per_beta_overlap_assignment", "rank_direct_overlap_assignment")
    established_pole = [row for row in points if row["analysis_bound_pole_assignment"] == "bound"]
    ranked(established_pole, "events_per_beta_as_written", "rank_bound_pole_only")
    ranked(established_pole, "direct_events_per_beta_as_written", "rank_direct_bound_pole_only")
    best = max(row["events_per_beta_as_written"] for row in established_pole)
    for row in points:
        rate = row["weighted_events_per_inclusive_fb_per_beta"]
        if rate:
            row["inclusive_fb_to_match_highest_bound_pole_yield"] = best / rate

args.output.mkdir(parents=True, exist_ok=True)
write_csv(args.output / "grid-reference-ranking.csv", reference)
write_csv(args.output / "grid-conditional-model-ranking.csv", model)
