"""Replay Od_s000 event 378 and change only DSA row 4's cross-cleaning decision."""
import argparse
import csv
import json
from pathlib import Path
from unittest.mock import patch

import awkward as ak
import numpy as np
import uproot
from coffea.nanoevents import NanoEventsFactory

from sidm.tools import selection
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.tools.sidm_processor import SidmProcessor


def jet_pair(objs, events):
    """Save the actual four-vectors used by the ABCD mass histogram."""
    jets = objs["candidate_ljs"]
    return ak.zip({"mass": jets.sum().mass, "jet_pt": jets.pt, "jet_eta": jets.eta,
                   "jet_phi": jets.phi}, depth_limit=1)


def run_one(path, fmt, restore):
    """Rebuild one simulated event with the native or restored track decision."""
    with uproot.open(path) as handle:
        tree = handle["Events"]
        assert "genWeight" in tree
        keys = tree.arrays(["run", "luminosityBlock", "event"], library="np")
        idx, = np.where((keys["run"] == 1) & (keys["luminosityBlock"] == 1) & (keys["event"] == 378))
        entry, = idx.tolist()
    sample = "4Mu_1000GeV_1p2GeV_0p96mm"
    meta = dict(dataset=sample, is_data=False, year="2024", skim_factor=1., production="run3_v2",
                ntuple_format=fmt, filename=path, entrystart=entry, entrystop=entry+1)
    events = NanoEventsFactory.from_root({path:"Events"}, entry_start=entry, entry_stop=entry+1,
                metadata=meta, schemaclass=LLPNanoAODSchema, mode="virtual").events()
    events["DSAMuon", "originalIndex"] = ak.local_index(events.DSAMuon.pt)
    cuts = selection.obj_cut_defs["dsaMuons"]
    native = cuts["all"]
    observed = []

    def decision(objs, tracks):
        """Apply the native cut and optionally return the selected row to its jet."""
        keep = native(objs, tracks)
        row = tracks.originalIndex == 4
        observed.extend(ak.to_list(ak.flatten(keep[row])))
        return (keep | row) if restore else keep

    proc = SidmProcessor(["SR_4mu"], ["abcd_limits_data"], corrections=None, unweighted_hist=True,
                         debug=True, include_default_debug_branches=False, debug_suppress_failures=False,
                         debug_branches={"pair": jet_pair})
    with patch.dict(cuts, all=decision):
        out = proc.process(events)[sample]
    pair, = ak.to_list(out["debug"]["0.4"]["SR_4mu"]["pair"].value)
    assert observed and all(value == (fmt == "exoNanoAOD_v2") for value in observed)
    return dict(row4_native_keep=observed[0], row4_restored=restore, **pair)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    args = parser.parse_args()
    with args.coverage.open(encoding="utf8", newline="") as handle:
        sample, = [r for r in csv.DictReader(handle) if r["point"] == "Od" and r["chunk"] == "s000"]
    records = {}
    for name, label, fmt, restore in [("exo","EXONanoAOD","exoNanoAOD_v2",False),
                                      ("mini","MiniAOD_made","miniaod_ws20",False),
                                      ("mini_restore_4","MiniAOD_made","miniaod_ws20",True)]:
        records[name] = run_one(sample[label], fmt, restore)
    for field in ("mass","jet_pt","jet_eta","jet_phi"):
        np.testing.assert_allclose(records["exo"][field], records["mini_restore_4"][field], rtol=1e-6)
    np.testing.assert_allclose([records[k]["mass"] for k in ("exo","mini")],
                               [1630.501000634315,812.6583540640246], rtol=1e-8)
    print(json.dumps(records, indent=2))
