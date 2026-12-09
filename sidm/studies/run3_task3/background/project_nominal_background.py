#!/usr/bin/env python3
# =============================================================================
# project_nominal_background.py
# Project nominal region-A simulation rates per pb of source cross section.
# =============================================================================
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import awkward as ak
from coffea import util
import uproot

from sidm.tools.corrections import Corrections


KEY = ("run", "luminosityBlock", "event")
CHANNELS = ("SR_4mu", "SR_2mu2e")
VARIATIONS = ("generator_only", "pileup_nominal", "pileup_up", "pileup_down")


def selected_weights(path, channels, raw_weights, corrections):
    """Read only needed selected-event branches and apply production pileup factors."""
    if not any(channels.values()):
        return
    with uproot.open(path) as source:
        values = source["Events"].arrays([*KEY, "genWeight", "Pileup_nTrueInt"], library="ak")
    keys = list(zip(*(ak.to_list(values[field]) for field in KEY)))
    if len(keys) != len(set(keys)):
        raise ValueError(f"Duplicate event key in {path}")
    index = {key: idx for idx, key in enumerate(keys)}
    for channel, selected in channels.items():
        if not selected:
            continue
        subset = values[[index[key] for key in selected]]
        nominal, up, down = corrections.event_factor("pileup", subset)
        for key, weight, ntrue, *pu in zip(selected, subset.genWeight, subset.Pileup_nTrueInt, nominal, up, down):
            expected = raw_weights[key]
            if float(weight) != expected or not all(math.isfinite(p) for p in pu):
                raise ValueError(f"Unexpected selected weight or invalid pileup in {path}: {key}")
            yield dict(channel=channel, run=key[0], lumi=key[1], event=key[2], n_true_int=float(ntrue),
                       generator_only=expected, pileup_nominal=expected * float(pu[0]),
                       pileup_up=expected * float(pu[1]), pileup_down=expected * float(pu[2]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    parser.add_argument("--exposure-pb", required=True, type=float)
    args = parser.parse_args()
    if not math.isfinite(args.exposure_pb) or args.exposure_pb <= 0:
        parser.error("--exposure-pb must be a positive finite number")
    work = args.work.resolve()
    source_totals = json.loads((work / "verified/totals.json").read_text())
    schemes = Corrections("2024", ["pileup"])
    selections = []
    found = set()
    for path in sorted((work / "analysis_chunks").glob("*.coffea")):
        for chunk in util.load(str(path))["chunks"]:
            name = Path(chunk["path"]).stem
            if name in found:
                raise ValueError(f"Duplicate analysis chunk: {name}")
            found.add(name)
            sample = chunk["sample"].split("_", 1)[0]
            channels = {name: list(map(tuple, chunk["default_channels"][name]["region_A"])) for name in CHANNELS}
            if any(set(map(tuple, result["region_A"])) != set(channels["SR_2mu2e"])
                   for result in chunk["full_selection"]["results"].values()):
                raise ValueError(f"A nondefault electron ID has different nominal-A events in {name}")
            raw_weights = dict(zip(map(tuple, chunk["event_ids"]), chunk["event_weights"]))
            for row in selected_weights(work / "out" / f"{name}.root", channels, raw_weights, schemes):
                selections.append(dict(sample=sample, file=name, **row))
    expected_files = {row.stem for row in (work / "verified").glob("*.json") if row.stem != "totals"}
    if found != expected_files:
        raise ValueError(f"Incomplete analysis coverage: {sorted(expected_files - found)}")

    projected = []
    for sample, counts in sorted(source_totals.items()):
        source_sumw = counts["input"]["sumw"]
        source_events = counts["input"]["count"]
        if source_sumw <= 0 or not math.isfinite(source_sumw):
            raise ValueError(f"Expected a positive finite full signed denominator in {sample}")
        scale = args.exposure_pb / source_sumw
        for channel in CHANNELS:
            kept = [row for row in selections if row["sample"] == sample and row["channel"] == channel]
            for variation in VARIATIONS:
                weights = [row[variation] for row in kept]
                sumw = math.fsum(weights)
                sumw2 = math.fsum(weight * weight for weight in weights)
                projected.append(dict(sample=sample, channel=channel, variation=variation, source_events=source_events,
                                      source_sumw=source_sumw, events=len(kept), selected_sumw=sumw, selected_sumw2=sumw2,
                                      yield_per_pb=scale * sumw, template_mc_stat_per_pb=scale * math.sqrt(sumw2),
                                      raw_zero_upper95=1 - 0.05 ** (1 / source_events) if not kept else None))

    for filename, table in (("nominal-A-projection.csv", projected), ("nominal-A-events.csv", selections)):
        if not table:
            continue
        with (work / "analysis_results" / filename).open("x", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    entry = schemes.entry("pileup")
    path = Path(schemes.path(entry["file"]))
    receipt = dict(exposure_pb_inverse=args.exposure_pb, pileup=entry, payload_path=str(path),
                   sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (work / "analysis_results/nominal-A-normalization.json").write_text(json.dumps(receipt, indent=2) + "\n")
