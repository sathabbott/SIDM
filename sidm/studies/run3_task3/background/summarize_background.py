#!/usr/bin/env python3
# =============================================================================
# summarize_background.py
# Combine simulation receipts and keep electron uncertainties clustered by event.
# =============================================================================
import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path


def fraction(numerator, denominator):
    """Return the fraction and its event-cluster standard error."""
    total = sum(denominator)
    if not total:
        return None, None
    value = sum(numerator) / total
    clusters = sum(bool(n) for n in denominator)
    if clusters < 2:
        return value, None
    variance = sum((y - value * n) ** 2 for y, n in zip(numerator, denominator))
    return value, math.sqrt(clusters / (clusters - 1) * variance) / total


def preselection_rates(data):
    """Compute paired event-rate changes on the common trigger and offline denominator."""
    selection = data["full_selection"]
    preselected = set(map(tuple, selection["preselection"]))
    all_events = set(map(tuple, selection["input_ids"]))
    wpl = selection["results"]["Fall17V2_WPL"]
    for name, choice in selection["results"].items():
        for stage in ("egm_ljs_preselection", "candidate_egm_ljs_preselection", "category", "region_A"):
            current = set(map(tuple, choice[stage]))
            baseline = set(map(tuple, wpl[stage]))
            if not (current | baseline) <= preselected <= all_events:
                raise ValueError(f"Event outside preselection for {data['sample']} {name} {stage}")
            for population, denominator in (("preselection", preselected), ("all", all_events)):
                if population == "all" and stage.endswith("preselection"):
                    continue
                gained = len(current - baseline)
                lost = len(baseline - current)
                n = len(denominator)
                changes = gained + lost
                delta, paired_error = fraction([1] * gained + [-1] * lost + [0] * (n - changes), [1] * n)
                bound = 1 - 0.05 ** (1 / n) if n and changes == 0 and name != "Fall17V2_WPL" else None
                yield dict(sample=data["sample"], choice=name, stage=stage, population=population,
                           events=n, selected=len(current), wpl_selected=len(baseline),
                           choice_only=gained, wpl_only=lost, difference=delta, paired_se=paired_error,
                           zero_migration_upper95=bound)


def photon_rates(data):
    """Cluster photon-recovery uncertainty by the source event."""
    for name, probes in data["photon_recovery"].items():
        events = defaultdict(list)
        for probe in probes:
            events[tuple(probe[k] for k in ("run", "lumi", "event"))].append(probe)
        denominator = [len(rows) for rows in events.values()]
        for stage in ("raw", "selected", "clustered", "em", "candidate_em", "nominal_a"):
            numerator = [sum(row[stage] for row in group) for group in events.values()]
            rate, error = fraction(numerator, denominator)
            bound = 1 - 0.05 ** (1 / len(events)) if events and sum(numerator) == 0 else None
            yield dict(sample=data["sample"], choice=name, stage=stage, electrons=len(probes),
                       events_with_probe=len(events), electrons_with_recovery=sum(numerator), fraction=rate,
                       cluster_se=error, zero_per_event_upper95=bound)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("outdir", type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    groups = defaultdict(list)
    manifest = []
    jet_and_final_rates = []
    recovery_rates = []
    for path in args.inputs:
        with path.open() as file:
            data = json.load(file)
        groups[data["sample"]].append(data)
        manifest.append({field: data[field] for field in ["sample", "path", "events_read", "events_total"]})
        if "full_selection" in data:
            for field in ("full_selection", "em_composition", "photon_recovery"):
                (args.outdir / f"{path.stem}-{field}.json").write_text(json.dumps(data[field], indent=2) + "\n")
            if "preselection" in data["full_selection"]:
                jet_and_final_rates.extend(preselection_rates(data))
            recovery_rates.extend(photon_rates(data))
    rows = []
    for sample, inputs in groups.items():
        keys = [tuple(key) for data in inputs for key in data["event_ids"]]
        if len(keys) != len(set(keys)):
            raise ValueError(f"Event identity overlaps in {sample}")
        if any(data["thresholds"] != inputs[0]["thresholds"] for data in inputs):
            raise ValueError(f"Thresholds disagree in {sample}")
        by_group = defaultdict(list)
        for data in inputs:
            for name, subset in data["electron_counts"].items():
                by_group[name].append(subset)
        for group, subsets in sorted(by_group.items()):
            denominator = [n for subset in subsets for n in subset["denominator"]]
            choice_names = set(subsets[0]["pass"])
            if any(set(subset["pass"]) != choice_names for subset in subsets):
                raise ValueError(f"Available choices disagree in {sample} {group}")
            for choice in sorted(choice_names):
                counts = [y for subset in subsets for y in subset["pass"][choice]]
                rate, error = fraction(counts, denominator)
                gained, lost, delta, delta_error = None, None, None, None
                if choice != "tuned":
                    gain = [y for subset in subsets for y in subset["paired"][choice]["gain"]]
                    loss = [y for subset in subsets for y in subset["paired"][choice]["loss"]]
                    gained, lost = sum(gain), sum(loss)
                    delta, delta_error = fraction([g - l for g, l in zip(gain, loss)], denominator)
                rows.append(dict(sample=sample, group=group, choice=choice, events=len(keys),
                                 events_with_eligible=sum(bool(n) for n in denominator),
                                 electrons=sum(denominator), passing=sum(counts), fraction=rate,
                                 cluster_se=error, tuned_only=gained, choice_only=lost,
                                 tuned_minus_choice=delta, paired_se=delta_error))
    tables = (("electron-rates", rows), ("input-manifest", manifest),
              ("preselection-rates", jet_and_final_rates), ("photon-rates", recovery_rates))
    for name, table in tables:
        if not table:
            continue
        with (args.outdir / f"{name}.csv").open("w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
