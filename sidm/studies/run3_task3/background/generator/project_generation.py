# -----------------------------------------------------------------------------
# project_generation.py
# Apply the exact sample-generation normalization to the existing region-A MC.
# -----------------------------------------------------------------------------

import argparse
import csv
import json
from pathlib import Path
import re


parser = argparse.ArgumentParser(description="Apply the production POWHEG cross sections to the region-A projections.")
parser.add_argument("projection", type=Path, help="nominal-A-projection.csv from project_nominal_background.py")
parser.add_argument("gridpack_inputs", type=Path, help="Directory with the production cards and integration statistics")
parser.add_argument("output", type=Path, help="Directory for the generation rates and projections")
args = parser.parse_args()
args.output.mkdir(exist_ok=True)

# POWHEG writes the central value and one integration error for the shared grid.
cross_sections = {}
for sample in ("DY", "TT"):
    stats = (args.gridpack_inputs / f"gridpack-{sample}-pwg-stat.dat").read_text()
    match = re.search(
        r"total \(btilde\+remnants\) cross section in pb\s+(\S+)\s+\+-\s+(\S+)", stats
    )
    central_pb, integration_pb = map(float, match.groups())
    cross_sections[sample] = {
        "lhe_xsec_pb": central_pb,
        "grid_integration_error_pb": integration_pb,
    }

dy_card = (args.gridpack_inputs / "gridpack-DY-powheg.input").read_text()
for setting in ("vdecaymode 2", "mass_low 50", "mass_high 120"):
    if not re.search(rf"^{setting}(?:\s|$)", dy_card, re.MULTILINE):
        raise ValueError(f"Unexpected DY gridpack card: {setting}")

tt_card = (args.gridpack_inputs / "gridpack-TT-powheg.input").read_text()
for setting in ("topdecaymode 22200", "semileptonic 0"):
    if not re.search(rf"^{setting}(?:\s|$)", tt_card, re.MULTILINE):
        raise ValueError(f"Unexpected TT gridpack card: {setting}")
w_electronic_branching = float(re.search(r"^tdec/elbranching\s+(\S+)", tt_card, re.MULTILINE).group(1))
tt_dilepton_fraction = (3 * w_electronic_branching) ** 2
for sample, decay_fraction in (("DY", 1.0), ("TT", tt_dilepton_fraction)):
    record = cross_sections[sample]
    record["additional_decay_factor"] = decay_fraction
    record["sample_generation_xsec_pb"] = record["lhe_xsec_pb"] * decay_fraction
    record["sample_generation_integration_error_pb"] = record["grid_integration_error_pb"] * decay_fraction

with args.projection.open(newline="") as source:
    rows = list(csv.DictReader(source))
if len(rows) != 16 or len({(row["sample"], row["channel"], row["variation"]) for row in rows}) != 16:
    raise ValueError("Expected exactly two samples, two channels and four variations")

for row in rows:
    record = cross_sections[row["sample"]]
    rate = float(row["yield_per_pb"])
    rate_error = float(row["template_mc_stat_per_pb"])
    row["sample_generation_xsec_pb"] = record["sample_generation_xsec_pb"]
    row["expected_events_generation_xsec"] = rate * record["sample_generation_xsec_pb"]
    row["template_mc_stat_events"] = rate_error * record["sample_generation_xsec_pb"]
    row["grid_integration_error_events"] = abs(rate) * record["sample_generation_integration_error_pb"]

with (args.output / "nominal-A-generation-projection.csv").open("x", newline="") as destination:
    writer = csv.DictWriter(destination, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
with (args.output / "generation-xsec.json").open("x") as destination:
    destination.write(json.dumps(cross_sections, indent=2) + "\n")
