#!/usr/bin/env python3
# =============================================================================
# compare_central_child.py
# Compare electron rows in one Mini-made simulation pilot and its central child.
# =============================================================================
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


EVENT = ("run", "luminosityBlock", "event")
ELECTRONS = ("pt", "eta", "phi", "deltaEtaSC", "charge", "genPartFlav",
             "mvaNoIso", "mvaNoIso_WP80", "mvaNoIso_WP90")


def rows(tree):
    """Return run, luminosity block and event arrays for a ROOT tree."""
    ids = tree.arrays(EVENT, library="np")
    return list(zip(*(ids[name].tolist() for name in EVENT)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mini_made")
    parser.add_argument("central")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    columns = [f"Electron_{name}" for name in ELECTRONS]
    with uproot.open(args.mini_made) as mini_file, uproot.open(args.central) as central_file:
        mini = mini_file["Events"]
        central = central_file["Events"]
        mini_keys = rows(mini)
        target = set(mini_keys)
        if len(mini_keys) != len(target) or not target:
            raise ValueError(f"Expected unique nonempty Mini-made pilot IDs in {args.mini_made}")
        if "genWeight" not in mini or "genWeight" not in central:
            raise ValueError("Both inputs must be simulation")
        filtered = [(key, index) for index, key in enumerate(rows(central)) if key in target]
        index = dict(filtered)
        if len(filtered) != len(index):
            raise ValueError(f"Found duplicate pilot IDs in the central child {args.central}")
        match_order = [i for i, key in enumerate(mini_keys) if key in index]
        central_order = [index[key] for key in mini_keys if key in index]
        if not match_order:
            raise ValueError(f"No matching event identities in {args.central}")
        lo, hi = min(central_order), max(central_order) + 1
        central_arrays = central.arrays(columns, entry_start=lo, entry_stop=hi)[np.array(central_order) - lo]
        mini_arrays = mini.arrays(columns)[np.array(match_order)]
        same_size = ak.num(mini_arrays.Electron_pt) == ak.num(central_arrays.Electron_pt)
        mini_same_size = mini_arrays[same_size]
        central_same_size = central_arrays[same_size]
        equal_fields = {}
        for branch in columns:
            data = mini_same_size[branch] == central_same_size[branch]
            equal_fields[branch] = int(ak.sum(data))
        receipt = dict(mini=args.mini_made, central=args.central, pilot_events=len(mini_keys),
                       matched_events=len(match_order), equal_electron_multiplicity=int(ak.sum(same_size)),
                       compared_electron_rows=int(ak.sum(ak.num(mini_same_size.Electron_pt))),
                       equal_rows=equal_fields)
    with args.output.open("x") as out:
        json.dump(receipt, out, indent=2)
