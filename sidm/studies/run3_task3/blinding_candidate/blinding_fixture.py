# -----------------------------------------------------------------------------
# blinding_fixture.py
# Check the pinned worker using simulated objects and synthetic routing records.
# -----------------------------------------------------------------------------
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np
from coffea.nanoevents import NanoEventsFactory

from sidm import BASE_DIR
from sidm.definitions.hists import hist_defs
from sidm.tools import sidm_processor, utilities
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema

REPO = Path(BASE_DIR).parent
sys.path.insert(0, str(REPO / "condor"))
sys.path.insert(0, str(Path(BASE_DIR) / "studies/limit_plotting"))
import run_sidm_chunk
from sidm.studies.limit_plotting import shape_tools  # pylint: disable=wrong-import-position

TRIGGERS = (
    "DoubleL2Mu23NoVtx_2Cha", "DoubleL2Mu23NoVtx_2Cha_CosmicSeed",
    "DoubleL2Mu25NoVtx_2Cha_Eta2p4", "DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4",
)
SAMPLES = (
    ("SR_2mu2e", "2Mu2E_500GeV_1p2GeV_19p0mm", 17),
    ("SR_4mu", "4Mu_1000GeV_1p2GeV_0p96mm", 3),
)


def region_yields(sample_out, channel, plane, **kwargs):
    """Get the pinned ABCD helper's public bins for this toy sample."""
    shapes = shape_tools.region_shapes_6d(sample_out, channel, plane, sample_name="SyntheticFixture", **kwargs)
    return {shape_tools.ABCD_REGIONS[key]: float(shape.sumw.sum()) for key, shape in shapes.items()}


def boundary_probe(channel):
    """Fill exact coordinates in the normal six-dimensional histogram layout."""
    hist_name = shape_tools.SIXD_HISTS[channel]
    default = dict(iso0=0.05, iso1=0.05, disp0=2, disp1=1 if channel == "SR_2mu2e" else 2,
                   abs_dphi=2.0, ljlj_mass=150.0)
    cases = (
        ("nominal equal mass and angle edges", {}, True),
        ("first isolation just below edge", {"iso0": np.nextafter(0.25, 0)}, True),
        ("first isolation at edge", {"iso0": 0.25}, False),
        ("other isolation just below edge", {"iso1": np.nextafter(0.25, 0)}, True),
        ("other isolation at edge", {"iso1": 0.25}, False),
        ("mass immediately below", {"ljlj_mass": np.nextafter(150.0, 0)}, False),
        ("angle immediately below", {"abs_dphi": np.nextafter(2.0, 0)}, False),
        ("muon pixel hits at three", {"disp0": 3}, False),
        ("second leg fails displacement", {"disp1": 0 if channel == "SR_2mu2e" else 3}, False),
        ("pixel hit sentinel underflow", {"disp0": -1}, True),
        ("isolation sentinel underflow", {"iso0": -1}, True),
    )
    if channel == "SR_2mu2e":
        cases += (("photon-only missing hit sentinel", {"disp1": 999}, True),)
    result = {}
    for title, changes, expected in cases:
        hist = deepcopy(hist_defs[hist_name])
        hist.make_hist(hist_name, [channel])
        hist.hist.fill(channel=channel, **dict(default, **changes), weight=1)
        fixture = dict(hists={hist_name: hist.hist}, metadata={"is_data": {True}})
        observed = {}
        for plane in shape_tools.PLANES:
            full = region_yields(fixture, channel, plane, allow_data_sr=True)
            default_view = region_yields(fixture, channel, plane)
            assert full["A"] == int(expected), (channel, title, plane, full)
            assert "A" not in default_view
            observed[plane] = {"fixture_truth": full, "default_data_view": default_view}
        if not changes:
            alt = replace(shape_tools.NOMINAL, dphi_cut=2.4)
            view = region_yields(fixture, channel, "iso_dphi", selection=alt)
            assert view["C"] == 1 and "A" not in view
            observed["alternate_delta_phi_2p4_data_view"] = view
        result[title] = observed
    return result
