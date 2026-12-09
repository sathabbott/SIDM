#!/usr/bin/env python3
# =============================================================================
# check_background.py
# Measure electron IDs and electromagnetic lepton jets in 2024 background MC.
# =============================================================================
import argparse
from collections import Counter
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import awkward as ak
import numpy as np
import uproot


WORKING_POINTS = {
    "WP80": "mvaNoIso_WP80",
    "WP90": "mvaNoIso_WP90",
    "WPL": "mvaFall17V2noIso_WPL",
}


def electron_counts(tree, limits, entry_stop):
    """Apply the saved pre-ID cuts and count paired decisions by truth category."""
    fields = ["pt", "eta", "phi", "deltaEtaSC", "mvaNoIso", "genPartFlav"]
    points = {name: field for name, field in WORKING_POINTS.items() if f"Electron_{field}" in tree}
    fields = [f"Electron_{field}" for field in fields + list(points.values())]
    arrays = tree.arrays(fields, entry_stop=entry_stop, library="ak")
    pt, eta, phi = (arrays[f"Electron_{field}"] for field in ("pt", "eta", "phi"))
    eligible = (pt > 10) & (abs(eta) < 2.4) & ~((eta >= -0.1) & (eta <= 1.4) & (phi >= 0.4) & (phi <= 0.8))
    eta_sc = abs(ak.values_astype(eta, np.float64) + ak.values_astype(arrays.Electron_deltaEtaSC, np.float64))
    score = ak.values_astype(arrays.Electron_mvaNoIso, np.float64)
    cut = ak.where(eta_sc < 0.8, limits[0], ak.where(eta_sc < 1.479, limits[1], limits[2]))
    decisions = {name: arrays[f"Electron_{field}"] != 0 for name, field in points.items()}
    decisions["tuned"] = np.isfinite(eta_sc) & np.isfinite(score) & (score > cut)
    groups = {"all": eligible}
    for flavor in sorted(int(val) for val in set(ak.to_list(ak.flatten(arrays.Electron_genPartFlav[eligible])))):
        groups[f"genPartFlav_{flavor}"] = eligible & (arrays.Electron_genPartFlav == flavor)
    summary = {}
    for group, mask in groups.items():
        summary[group] = {"denominator": ak.to_list(ak.sum(mask, axis=1)), "pass": {}, "paired": {}}
        for name, passed in decisions.items():
            summary[group]["pass"][name] = ak.to_list(ak.sum(mask & passed, axis=1))
            if name != "tuned":
                tuned = decisions["tuned"]
                summary[group]["paired"][name] = {
                    "gain": ak.to_list(ak.sum(mask & tuned & ~passed, axis=1)),
                    "loss": ak.to_list(ak.sum(mask & ~tuned & passed, axis=1)),
                }
    return summary, eligible


def full_selection(path, sample, limits, eligible, electron_rates, keys):
    """Use the frozen signal-study driver and follow photons through actual jet membership."""
    from sidm.studies.run3_task3.electrons import membership_worker
    previous = membership_worker.previous
    processors = {}
    preselection_cuts = ("pass triggers", "PV filter", "pass flags",
                         ">=2 muons (pf or dsa) pT > 26 GeV", "all cosAlpha(mu, mu) > -0.99")

    class BackgroundProcessor(membership_worker.MembershipProcessor):
        """Keep electromagnetic jet composition through the production LJ cuts."""

        def __init__(self, choice, **kwargs):
            super().__init__(choice, **kwargs)
            processors[choice] = self

        def select_lepton_jets(self, objs, cuts, is_data, **kwargs):
            """Record surviving EM constituents, including jets before final event cuts."""
            selected = super().select_lepton_jets(objs, cuts, is_data, **kwargs)
            self.trace["em_constituents"] = {
                name: ak.to_list(ak.zip({"e": selected[name].electron_n, "g": selected[name].photon_n}))
                for name in ("egm_ljs", "candidate_egm_ljs")
            }
            if tuple(cuts["evt"][:len(preselection_cuts)]) != preselection_cuts:
                raise ValueError(f"Expected the pinned trigger and offline preselection: {cuts['evt']}")
            masks = [previous.selection.evt_cut_defs[cut](selected) for cut in preselection_cuts]
            keep = ak.fill_none(masks[0], False)
            self.trace["trigger"] = ak.to_list(keep)
            for mask in masks[1:]:
                keep = keep & ak.fill_none(mask, False)
            self.trace["preselection"] = ak.to_list(keep)
            return selected

    metadata = dict(year="2024", is_data=False, skim_factor=1.0, ntuple_format="MiniAOD")
    choices = ["Winter22_tuned", "Winter22_WP80", "Winter22_WP90", "Fall17V2_WPL"]
    with patch.object(previous, "ElectronIDProcessor", BackgroundProcessor):
        result = previous.analyze_file(path, sample, metadata, choices, limits)
    wpl_trace = processors["Fall17V2_WPL"].trace
    eligible = ak.to_list(eligible)
    exclusive_composition = {}
    recovery = {}
    for choice, processor in processors.items():
        trace = processor.trace
        if trace["id"] != wpl_trace["id"] or len(eligible) != len(trace["id"]):
            raise ValueError(f"Mismatched event order for {choice}")
        trace_keys = [(row["run"], row["lumi"], row["event"]) for row in trace["id"]]
        short_choice = choice.rsplit("_", 1)[1]
        if trace_keys != keys or [len(passed) for passed in trace["passed_electrons"]] != electron_rates["pass"][short_choice]:
            raise ValueError(f"Processor electron cut disagrees with independent object measurement for {choice}")
        cutflow = result["results"][choice]["cutflow"]
        if (sum(trace["trigger"]) != cutflow[preselection_cuts[0]]
                or sum(trace["preselection"]) != cutflow[preselection_cuts[-1]]
                or trace["preselection"] != wpl_trace["preselection"]
                or trace["trigger"] != wpl_trace["trigger"]):
            raise ValueError(f"The diagnostic preselection changed under {choice}")
        exclusive_composition[choice] = {}
        for stage, events in trace["em_constituents"].items():
            counts = Counter()
            for jets in events:
                counts["events_with_jet"] += bool(jets)
                for jet in jets:
                    counts[("both" if jet["e"] and jet["g"] else "electron_only" if jet["e"] else "photon_only")] += 1
            exclusive_composition[choice][stage] = counts
        if choice == "Fall17V2_WPL":
            continue
        region_a = set(map(tuple, result["results"][choice]["region_A"]))
        recovery[choice] = []
        for idx, passed in enumerate(wpl_trace["passed_electrons"]):
            wpl_only = set(passed) - set(trace["passed_electrons"][idx])
            key = trace["id"][idx]
            key_tuple = key["run"], key["lumi"], key["event"]
            selected_photons = set(trace["passed_photons"][idx])
            clustered = {ph for jet in trace["clustered"][idx] for ph in jet["photons"]}
            em = {ph for jet in trace["egm_ljs"][idx] for ph in jet["photons"]}
            candidate_em = {ph for jet in trace["candidate_egm_ljs"][idx] for ph in jet["photons"]}
            for electron_index in sorted(wpl_only):
                if not eligible[idx][electron_index]:
                    raise ValueError(f"WPL electron outside pre-ID denominator: {key}, {electron_index}")
                electron = trace["raw_electrons"][idx][electron_index]
                nearby = set()
                for photon_index, photon in enumerate(trace["raw_photons"][idx]):
                    distance = math.hypot(electron["eta"] - photon["eta"],
                                          math.remainder(electron["phi"] - photon["phi"], 2 * math.pi))
                    if distance < 0.025:
                        nearby.add(photon_index)
                recovery[choice].append(dict(**key, index=electron_index, raw=bool(nearby),
                                             selected=bool(nearby & selected_photons),
                                             clustered=bool(nearby & clustered),
                                             em=bool(nearby & em), candidate_em=bool(nearby & candidate_em),
                                             nominal_a=bool(nearby & candidate_em) and key_tuple in region_a))
    preselection = wpl_trace["preselection"]
    result["preselection"] = [key for key, keep in zip(keys, preselection) if keep]
    for choice, processor in processors.items():
        trace = processor.trace
        row = result["results"][choice]
        for name, jets in trace["em_constituents"].items():
            row[f"{name}_preselection"] = [key for key, keep, stage in zip(keys, preselection, jets) if keep and stage]
        expected = set(result["preselection"])
        if not set(row["category"]) <= expected:
            raise ValueError(f"Selected event outside the trigger and offline preselection for {choice}")
    return result, exclusive_composition, recovery


def read_background(sample, path, limits, entry_stop, process_all):
    """Measure one simulation input and verify identity and full entry coverage."""
    print(f"2024 simulation test: {sample} {path}", flush=True)
    with uproot.open(path) as source:
        tree = source["Events"]
        if "genWeight" not in tree or not tree.num_entries:
            raise ValueError(f"Expected nonempty simulation: {path}")
        stop = tree.num_entries if process_all else min(entry_stop, tree.num_entries)
        ids = tree.arrays(["run", "luminosityBlock", "event", "genWeight"], entry_stop=stop, library="np")
        keys = list(zip(*(ids[name].tolist() for name in ("run", "luminosityBlock", "event"))))
        weights = ids["genWeight"].tolist()
        if len(keys) != len(set(keys)) or len(keys) != stop or not all(math.isfinite(w) for w in weights):
            raise ValueError(f"Event coverage mismatch in {path}")
        counts, eligible = electron_counts(tree, limits, stop)
        output = dict(sample=sample, path=path, events_total=tree.num_entries,
                      events_read=stop, event_ids=keys, event_weights=weights,
                      thresholds=limits, electron_counts=counts)
    if process_all:
        selected, composition, recovery = full_selection(path, sample, limits, eligible, counts["all"], keys)
        output.update(full_selection=selected, em_composition=composition, photon_recovery=recovery)
    return output


def run_worker(sample, files, metadata, output, limits):
    """Run the existing four-ID and default-channel diagnostics in the campaign worker."""
    from coffea import util
    from raw_worker_background import run_file

    if (not metadata or metadata["is_data"] or str(metadata["year"]) != "2024"
            or sample not in ("DY_2024", "TT_2024")):
        raise ValueError(f"Expected explicitly registered 2024 background simulation: {sample}")
    chunks = []
    for path in files:
        receipt = read_background(sample, path, limits, None, True)
        default = run_file(path, sample, metadata, expected_events=receipt["events_read"])
        tuned = receipt["full_selection"]["results"]["Winter22_tuned"]
        for stage in ("category", "region_A"):
            if tuned[stage] != default["selections"]["SR_2mu2e"][stage]:
                raise ValueError(f"The production tuned and study tuned {stage} differ in {path}")
        receipt["default_channels"] = default["selections"]
        chunks.append(receipt)
    processed = [SimpleNamespace(filename=chunk["path"]) for chunk in chunks]
    util.save(dict(sample=sample, chunks=chunks, processed=processed, exception=0), output)


# -----------------------------------------------------------------------------
# Run a bounded CMSLPC diagnostic and leave a receipt per file.
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample")
    parser.add_argument("input")
    parser.add_argument("thresholds", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--entry-stop", type=int, default=20000)
    parser.add_argument("--full-selection", action="store_true")
    parser.add_argument("--coffea", action="store_true",
                        help="Save both final channels and electron-ID checks for a filtered MiniAOD-made file")
    args = parser.parse_args()
    limits = json.loads(args.thresholds.read_text())["cuts"]
    if args.coffea:
        if args.output.exists():
            parser.error(f"Output already exists: {args.output}")
        metadata = dict(year="2024", is_data=False, skim_factor=1.0, ntuple_format="MiniAOD")
        run_worker(args.sample, [args.input], metadata, str(args.output), limits)
        sys.exit(0)
    output = read_background(args.sample, args.input, limits, args.entry_stop, args.full_selection)
    with args.output.open("x") as receipt:
        json.dump(output, receipt)
    print(f"Saved {output['events_read']} simulation events to {args.output}", flush=True)
