#!/usr/bin/env python3
# =============================================================================
# collect_prefilter_analysis.py
# Reconcile the HLT-first analysis with the raw event records and count migrations.
# =============================================================================
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

from coffea import util

from summarize_background import fraction, photon_rates
from verify_hlt_replay import read


WPL = "Fall17V2_WPL"
STAGES = ("egm_ljs_preselection", "candidate_egm_ljs_preselection", "category", "region_A")


def write_table(path, rows):
    """Save one explicit row per file, selection and working point."""
    if not rows:
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def statistics(passed, reference, population):
    """Return the rate, paired difference and exact upper bound for zero migrations."""
    plus, minus = len(passed - reference), len(reference - passed)
    changed = plus + minus
    if len(passed) > population or changed > population:
        raise ValueError("Selection population is smaller than its selected or changed IDs")
    rate, error = fraction([1] * len(passed) + [0] * (population - len(passed)), [1] * population)
    delta, paired_error = fraction([1] * plus + [-1] * minus + [0] * (population - changed), [1] * population)
    nonzero_upper = 1 - 0.05 ** (1 / population) if population else None
    return dict(events=population, selected=len(passed), wpl_selected=len(reference),
                fraction=rate, standard_error=error, choice_only=plus, wpl_only=minus,
                difference=delta, paired_se=paired_error,
                zero_selected_upper95=nonzero_upper if not passed else None,
                zero_migration_upper95=nonzero_upper if not changed else None)


def summarize_group(sample, label, chunks):
    """Count four-ID diagnostics and default four-muon membership over one cohort."""
    weights = {}
    captures = defaultdict(set)
    electrons = defaultdict(list)
    photon_probes = defaultdict(list)
    jet_types = defaultdict(Counter)
    raw_total = 0
    raw_sumw = 0.0
    for chunk, maker in chunks:
        raw_total += maker["input"]["count"]
        raw_sumw += maker["input"]["sumw"]
        keys = list(map(tuple, chunk["event_ids"]))
        if weights.keys() & set(keys):
            raise ValueError(f"Overlapping retained events in {sample} {label}")
        weights.update(zip(keys, chunk["event_weights"]))
        selection = chunk["full_selection"]
        captures["preselection"].update(map(tuple, selection["preselection"]))
        for choice, result in selection["results"].items():
            for stage in STAGES:
                captures[choice, stage].update(map(tuple, result[stage]))
        for stage in ("category", "region_A"):
            captures["SR_4mu", stage].update(map(tuple, chunk["default_channels"]["SR_4mu"][stage]))
        electrons["denominator"].extend(chunk["electron_counts"]["all"]["denominator"])
        for choice, counts in chunk["electron_counts"]["all"]["pass"].items():
            electrons[choice].extend(counts)
        for choice, probes in chunk["photon_recovery"].items():
            photon_probes[choice].extend(probes)
        for choice, stages in chunk["em_composition"].items():
            for stage, types in stages.items():
                jet_types[choice, stage].update(types)

    rates, migrations, electron_rates = [], [], []
    for (choice, stage), passed in [(k, val) for k, val in captures.items() if isinstance(k, tuple)]:
        ref = captures[WPL, stage] if choice != "SR_4mu" else passed
        for population, size in (("offline_preselection", len(captures["preselection"])), ("source_input", raw_total)):
            values = statistics(passed, ref, size)
            if choice in (WPL, "SR_4mu"):
                for field in ("zero_migration_upper95", "difference", "paired_se", "choice_only", "wpl_only", "wpl_selected"):
                    values[field] = None
            rate = dict(sample=sample, file=label, stage=stage, choice=choice, population=population, **values)
            selected_sumw = math.fsum(weights[key] for key in passed)
            rate.update(selected_sumw=selected_sumw,
                        source_sumw=raw_sumw, fraction_signed_selected_over_source=selected_sumw / raw_sumw if raw_sumw else None)
            rates.append(rate)
        if label != "all":
            for direction, ids in (("choice_only", passed - ref), ("wpl_only", ref - passed)):
                for run, lumi, event in sorted(ids):
                    migrations.append(dict(sample=sample, file=label, choice=choice, stage=stage,
                                           direction=direction, run=run, lumi=lumi, event=event))
    denominator = electrons.pop("denominator")
    for choice, counts in electrons.items():
        rate, error = fraction(counts, denominator)
        electron_rates.append(dict(sample=sample, file=label, choice=choice, retained_events=len(weights),
                                   electrons=sum(denominator), passing=sum(counts), fraction=rate, cluster_se=error))
    recovery = [dict(file=label, **row) for row in photon_rates(dict(sample=sample, photon_recovery=photon_probes))]
    composition = []
    for (choice, stage), types in sorted(jet_types.items()):
        e, g, both = (types[key] for key in ("electron_only", "photon_only", "both"))
        composition.append(dict(sample=sample, file=label, choice=choice, stage=stage,
                                retained_events=len(weights), events_with_jet=types["events_with_jet"],
                                jets=e + g + both, electron_only=e, photon_only=g, both=both))
    return rates, migrations, electron_rates, recovery, composition


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    parser.add_argument("chunks", nargs="+", type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    maker = {path.stem: json.loads(path.read_text()) for path in (work / "verified").glob("*.json")
             if path.stem != "totals"}
    found = set()
    cohorts = defaultdict(list)
    for path in args.chunks:
        receipt = util.load(str(path))
        for chunk in receipt["chunks"]:
            name = Path(chunk["path"]).stem
            if name in found or name not in maker:
                raise ValueError(f"Duplicate or unregistered analysis output for {name}")
            entry = maker[name]
            if chunk["sample"] != f"{entry['sample']}_2024":
                raise ValueError(f"Simulation process misrouted for {name}")
            keys = list(map(tuple, chunk["event_ids"]))
            weights, _, _ = read(work / "out" / f"{name}.root")
            if len(keys) != len(weights) or dict(zip(keys, chunk["event_weights"])) != weights:
                raise ValueError(f"Analysis event and signed-weight coverage failed for {name}")
            cohorts[entry["sample"]].append((chunk, entry))
            found.add(name)
    if found != set(maker):
        raise ValueError(f"Missing analysis outputs: {sorted(set(maker) - found)}")
    output = work / "analysis_results"
    output.mkdir(exist_ok=True)
    rates, migrations, electrons, photons, composition = [], [], [], [], []
    for sample, chunks in sorted(cohorts.items()):
        groups = [(entry["name"], [(chunk, entry)]) for chunk, entry in chunks] + [("all", chunks)]
        for label, group in groups:
            r, m, e, p, c = summarize_group(sample, label, group)
            rates.extend(r)
            migrations.extend(m)
            electrons.extend(e)
            photons.extend(p)
            composition.extend(c)
    write_table(output / "stage-rates.csv", rates)
    write_table(output / "stage-migrations.csv", migrations)
    write_table(output / "electron-rates.csv", electrons)
    write_table(output / "photon-rates.csv", photons)
    write_table(output / "em-composition.csv", composition)
    print(f"Reconciled {len(found)} analysis chunks with maker identities and signed weights", flush=True)
