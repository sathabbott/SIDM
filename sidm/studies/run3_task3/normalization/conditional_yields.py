# =============================================================================
# conditional_yields.py | Fold the measured raw efficiencies with exposure.
# These projections use the same frozen-menu efficiency in every era. The
# model column is per unit branching fraction for B → Zd Zd; see README.md.
# =============================================================================
import argparse
import csv
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("by_era", type=Path)
parser.add_argument("channel_factors", type=Path)
parser.add_argument("efficiencies", type=Path)
parser.add_argument("output", type=Path)
args = parser.parse_args()
with args.by_era.open() as stream:
    eras = list(csv.DictReader(stream))
with args.channel_factors.open() as stream:
    production = {row["point"]: row for row in csv.DictReader(stream)}
with args.efficiencies.open() as stream:
    measurements = [row for row in csv.DictReader(stream) if row["stage"] == "region_A"]

assert len(eras) == 9 and len(measurements) == 32 and len(production) == 8
assert abs(sum(float(e["active_pb"]) for e in eras if e["era"] != "all")
           - float(next(e["active_pb"] for e in eras if e["era"] == "all"))) < 1e-8
with args.output.open("w") as stream:
    writer = csv.writer(stream)
    writer.writerow(["era", "point", "generated", "reconstructed", "format", "mB_GeV", "mZd_GeV",
                     "ctau_mm", "verified_OR_fb_inv", "sum_genWeight", "filter_eff", "selected_A",
                     "MC_A_eff", "eff_wilson68_low", "eff_wilson68_high",
                     "A_events_for_1_fb_visible_frozen_menu",
                     "channel_probability_visible_DarkCast", "supported_sigma_prod_fb",
                     "sigma_channel_fb_per_parent_BF", "A_events_per_parent_BF_frozen_menu",
                     "production_pole_check"])
    for era in eras:
        exposure = float(era["active_pb"]) / 1000
        for row in measurements:
            model = production[row["point"]]
            assert row["generated"] == model["generated_channel"]
            for observed, expected in [("mB_GeV", "nominal_mB_GeV"), ("mZd_GeV", "mZd_GeV"),
                                       ("ctau_mm", "ctau_mm")]:
                assert float(row[observed]) == float(model[expected])
            channel_rate = model["conditional_channel_sigma_fb_per_B_to_2Zd"]
            reference_yield = exposure * float(row["eff"])
            model_yield = reference_yield * float(channel_rate) if channel_rate else ""
            production_rate = model["analysis_13p6TeV_fb"] if channel_rate else ""
            writer.writerow([era["era"], row["point"], row["generated"], row["reconstructed"], row["format"],
                             row["mB_GeV"], row["mZd_GeV"], row["ctau_mm"], exposure, row["sum_genWeight"],
                             row["filter_eff"], row["selected"], row["eff"], row["wilson68_low"],
                             row["wilson68_high"], reference_yield, model["channel_probability"],
                             production_rate, channel_rate, model_yield, model["production_pole_check"]])
