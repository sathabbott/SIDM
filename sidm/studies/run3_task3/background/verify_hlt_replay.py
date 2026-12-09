#!/usr/bin/env python3
# =============================================================================
# verify_hlt_replay.py
# Reconcile HLT-first and unfiltered DY events and signed generator weights.
# =============================================================================
import argparse
import json
import math
from pathlib import Path

import numpy as np
import uproot


HLT = ("HLT_DoubleL2Mu23NoVtx_2Cha", "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
       "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4", "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4")
KEY = ("run", "luminosityBlock", "event")


def read(path):
    """Read unique event weights and trigger decisions plus the saved Runs counters."""
    with uproot.open(path) as source:
        tree = source["Events"]
        arrays = tree.arrays([*KEY, "genWeight", *HLT], library="np")
        runs = source["Runs"]
        counters = {name: runs[name].array(library="np").tolist()
                    for name in ("genEventCount", "genEventSumw", "genEventSumw2") if name in runs}
    keys = list(zip(*(arrays[name].tolist() for name in KEY)))
    weights = arrays["genWeight"].tolist()
    flags = np.logical_or.reduce([arrays[name] for name in HLT]).tolist()
    if len(keys) != len(set(keys)) or not keys or not all(math.isfinite(w) for w in weights):
        raise ValueError(f"Invalid event identity or generator weight in {path}")
    return dict(zip(keys, weights)), dict(zip(keys, flags)), counters


def totals(weights):
    """Summarize the signed generator normalization and its quadratic sum."""
    return dict(count=len(weights), sumw=math.fsum(weights), sumw2=math.fsum(w * w for w in weights),
                negative=sum(w < 0 for w in weights), positive=sum(w > 0 for w in weights))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("unfiltered")
    parser.add_argument("replay")
    parser.add_argument("output", type=Path)
    parser.add_argument("--expected", type=int, required=True)
    args = parser.parse_args()
    unfiltered, trigger, unfiltered_runs = read(args.unfiltered)
    replay, replay_trigger, replay_runs = read(args.replay)
    selected = {key: weight for key, weight in unfiltered.items() if trigger[key]}
    if len(unfiltered) != 5000 or len(selected) != args.expected:
        raise ValueError(f"Unfiltered expectation changed: {len(unfiltered)=}, {len(selected)=}")
    if selected != replay or not all(replay_trigger.values()):
        raise ValueError(f"Replay event IDs or generator weights disagree: {len(selected)=}, {len(replay)=}")
    details = dict(unfiltered=totals(unfiltered.values()), expected_trigger_pass=totals(selected.values()),
                   replay=totals(replay.values()), unfiltered_runs=unfiltered_runs, replay_runs=replay_runs,
                   event_ids_match=True, generator_weights_match=True)
    with args.output.open("x") as out:
        json.dump(details, out, indent=2)
