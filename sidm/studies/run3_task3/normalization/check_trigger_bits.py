# =============================================================================
# check_trigger_bits.py | Check the stored four-path OR and genWeights.
# Pass the raw study's tables directory. All inputs must be matched simulation.
# =============================================================================
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import uproot

tables = Path(sys.argv[1])
paths = [
    "HLT_DoubleL2Mu23NoVtx_2Cha",
    "HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
    "HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4",
    "HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4",
]
region_a = defaultdict(set)
with (tables / "selected-event-ids.csv").open() as stream:
    for row in csv.DictReader(stream):
        if row["selection"] == "region_A":
            key = (row["point"], row["chunk"], row["format"], row["channel"])
            region_a[key].add(tuple(int(row[k]) for k in ("run", "luminosityBlock", "event")))

with (tables / "coverage.csv").open() as stream:
    for row in csv.DictReader(stream):
        point, chunk = row["point"], row["chunk"]
        matched_bits = {}
        for tag, column in [("reference", "EXONanoAOD"), ("rebuilt", "MiniAOD_made")]:
            path = row[column]
            if "/SIDM/Data/" in path:
                raise ValueError("This study requires simulation files.")
            with uproot.open(path) as handle:
                data = handle["Events"].arrays(["run", "luminosityBlock", "event", "genWeight"] + paths,
                                                library="np")
            assert len(data["event"]) == int(row["events"]), path
            assert np.all(data["genWeight"] == 1.0), path
            ids = list(zip(data["run"], data["luminosityBlock"], data["event"]))
            bits = sum(data[name].astype(np.uint8) << i for i, name in enumerate(paths))
            assert len(set(ids)) == len(ids), path
            matched_bits[tag] = dict(zip(ids, bits))
            counts = {"generated": np.bincount(bits, minlength=16).tolist()}
            for channel in ("SR_4mu", "SR_2mu2e"):
                selected = region_a[point, chunk, tag, channel]
                assert selected <= matched_bits[tag].keys()
                selected_bits = [matched_bits[tag][key] for key in selected]
                counts[channel] = np.bincount(np.asarray(selected_bits, dtype=int), minlength=16).tolist()
                assert counts[channel][0] == 0, (path, channel)
            print(json.dumps(dict(point=point, chunk=chunk, format=tag, masks=counts)), flush=True)
        assert matched_bits["reference"] == matched_bits["rebuilt"], (point, chunk)
