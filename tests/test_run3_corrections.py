"""Regression checks of the CMS correction inputs using synthetic events."""

import os
from pathlib import Path

import awkward as ak
import numpy as np
import pytest

from sidm.tools.corrections import Corrections, import_correctionlib


CVMFS = Path("/cvmfs/cms-griddata.cern.ch/cat/metadata")
RUN3 = "Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15"
RUN2 = "Run2-2018-UL-NanoAODv9"
RUN2_PAYLOADS = Path(__file__).parent / "data" / "corrections"
SHIFTS = (None, "Up", "Down")
EGM_VARIATIONS = ("sf", "sfup", "sfdown")


def payload(year, group, date, filename):
    """Open an official correctionlib payload independently of the SIDM registry."""
    if year == "2024":
        root = Path(os.environ.get("SIDM_CORRECTIONS_ROOT", CVMFS))
        path = root / group / RUN3 / date / filename
        if not path.is_file():
            pytest.skip(f"CMS CVMFS payload unavailable: {path}")
    else:
        path = RUN2_PAYLOADS / group / RUN2 / date / filename
    return import_correctionlib().CorrectionSet.from_file(str(path))


def test_2024_jet_correction_uses_phi_and_raw_pt():
    jets = ak.zip({"area": [[0.48, 0.51]], "eta": [[-1.4, 1.4]], "phi": [[-2.3, 1.1]],
                   "pt": [[35., 240.]], "rawFactor": [[0.1, 0.12]]})
    rho = ak.Array([23.])
    reference = payload("2024", "JME", "2026-07-16", "jet_jerc.json.gz").compound[
        "Summer24Prompt24_V5_MC_L1L2L3Res_AK4PFPuppi"]
    expected = [reference.evaluate(jet.area, jet.eta, jet.pt * (1 - jet.rawFactor),
                                   float(rho[0]), jet.phi) for jet in jets[0]]
    weights = Corrections("2024", []).jec_factor(jets, rho)
    np.testing.assert_allclose(ak.to_numpy(ak.flatten(weights)), expected, rtol=1e-12)


def test_2024_pileup_weights():
    """Multiply the C–I pileup variation by each event's own generator weight."""
    corrector = Corrections("2024", ["pileup"])
    reference = payload("2024", "LUM", "2026-04-15", "puWeights_CDEFGHI.json.gz")[
        "Collisions24_CDEFGHI_goldenJSON"]
    interactions = np.array([24.0, 41.0, 66.0])
    gen_weight = np.array([1.0, -1.0, 2.0])
    events = ak.Array({"genWeight": gen_weight, "Pileup": {"nTrueInt": interactions}})
    weights = corrector.event_weights(events)
    for shift, variation in zip(SHIFTS, ("nominal", "up", "down")):
        category = "nominal" if shift is None else f"pileup{shift}"
        expected = gen_weight * reference.evaluate(interactions, variation)
        np.testing.assert_allclose(weights.category(category), expected, rtol=1e-12)


def test_2024_loose_muon_id_weights():
    """Choose J/psi below 20 GeV and preserve the sign of eta for the Z payload."""
    corrector = Corrections("2024", ["muon_id"])
    key = "NUM_LooseID_DEN_TrackerMuons"
    jpsi = payload("2024", "MUO", "2026-06-18", "muon_JPsi.json.gz")[key]
    z = payload("2024", "MUO", "2026-06-18", "muon_Z.json.gz")[key]
    muons = ak.zip({"pt": [[2.99, 3.0, 19.99], [20.0, 20.0], []],
                    "eta": [[0.3, -0.7, 0.7], [-0.7, 0.7], []]})
    sources = corrector.sf_sources({"muons": ["looseID"]}, {"muons"})
    assert sources == {"muon_id": ("looseID", "muons")}
    weights = corrector.event_weights(ak.Array({"genWeight": [1.0, 1.0, 1.0]}))
    corrector.add_object_weights(weights, {"muons": muons}, sources)
    for shift, variation in zip(SHIFTS, ("nominal", "systup", "systdown")):
        expected = [jpsi.evaluate(-0.7, 3.0, variation) * jpsi.evaluate(0.7, 19.99, variation),
                    z.evaluate(-0.7, 20.0, variation) * z.evaluate(0.7, 20.0, variation),
                    1.0]
        np.testing.assert_allclose(weights.factor("muon_id", shift), expected, rtol=1e-12)


def test_2024_electron_reconstruction_weights():
    """Use signed supercluster eta and switch working points at 20 and 75 GeV."""
    corrector = Corrections("2024", ["electron_reco"])
    reference = payload("2024", "EGM", "2026-12-07", "electron.json.gz")["Electron-ID-SF"]
    # Deliberately omit phi: this Electron-ID-SF payload has no phi input.
    electrons = ak.zip({"pt": [[9.99, 10.0, 19.99], [], [20.0, 74.99, 75.0]],
                        "eta": [[0.2, -0.98, 1.02], [], [-1.02, 0.97, -0.97]],
                        "deltaEtaSC": [[0.1, -0.08, -0.07], [], [0.08, 0.08, -0.08]]})
    for which, variation in zip(("nominal", "up", "down"), EGM_VARIATIONS):
        expected = [1.0,
                    reference.evaluate("2024Prompt", variation, "RecoBelow20", -1.06, 10.0),
                    reference.evaluate("2024Prompt", variation, "RecoBelow20", 0.95, 19.99),
                    reference.evaluate("2024Prompt", variation, "Reco20to75", -0.94, 20.0),
                    reference.evaluate("2024Prompt", variation, "Reco20to75", 1.05, 74.99),
                    reference.evaluate("2024Prompt", variation, "RecoAbove75", -1.05, 75.0)]
        factors = corrector.object_sf("electron_reco", electrons, "always", which)
        assert ak.to_list(ak.num(factors)) == [3, 0, 3]
        np.testing.assert_allclose(ak.to_numpy(ak.flatten(factors)), expected, rtol=1e-12)


def test_2024_photon_pixel_veto_weights():
    """Use the photon supercluster eta and the R9 bin boundary at 0.96."""
    corrector = Corrections("2024", ["photon_pixel_veto"])
    reference = payload("2024", "EGM", "2026-12-07", "photon.json.gz")["Photon-PixVeto-SF"]
    photons = ak.zip({"pt": [[25.0, 30.0], [], [28.0, 45.0]],
                      "eta": [[1.47, -1.53], [], [-1.47, 1.53]],
                      "superclusterEta": [[1.53, -1.47], [], [-1.53, 1.47]],
                      "r9": [[0.959, 0.960], [], [0.960, 0.959]]})
    for which, variation in zip(("nominal", "up", "down"), EGM_VARIATIONS):
        expected = [reference.evaluate("2024Prompt", variation, "Loose", 1.53, 0.959),
                    reference.evaluate("2024Prompt", variation, "Loose", -1.47, 0.960),
                    reference.evaluate("2024Prompt", variation, "Loose", -1.53, 0.960),
                    reference.evaluate("2024Prompt", variation, "Loose", 1.47, 0.959)]
        factors = corrector.object_sf("photon_pixel_veto", photons, "pixelSeed", which)
        assert ak.to_list(ak.num(factors)) == [2, 0, 2]
        np.testing.assert_allclose(ak.to_numpy(ak.flatten(factors)), expected, rtol=1e-12)


def test_2024_photon_pixel_veto_requires_measured_inputs():
    """Missing photon inputs fail on populated collections; empty ones are neutral."""
    corrector = Corrections("2024", ["photon_pixel_veto"])
    photons = ak.zip({"pt": [[28.0], []], "eta": [[0.1], []]})
    with pytest.raises(KeyError, match="superclusterEta|r9"):
        corrector.object_sf("photon_pixel_veto", photons, "pixelSeed")
    factors = corrector.object_sf("photon_pixel_veto", photons[:, :0], "pixelSeed")
    assert ak.to_list(ak.prod(factors, axis=1)) == [1.0, 1.0]


def test_2018_photon_pixel_veto_keeps_inclusive_region_bins(monkeypatch):
    """The 2018 payload needs the region flag with no supercluster eta or R9."""
    monkeypatch.setenv("SIDM_CORRECTIONS_ROOT", str(RUN2_PAYLOADS))
    corrector = Corrections("2018", ["photon_pixel_veto"])
    reference = payload("2018", "EGM", "2024-07-02", "photon.json.gz")[
        "UL-Photon-PixVeto-SF"]
    photons = ak.zip({"pt": [[25.0, 30.0]], "eta": [[0.2, -2.0]],
                      "isScEtaEB": [[True, False]]})
    for which, variation in zip(("nominal", "up", "down"), EGM_VARIATIONS):
        expected = [reference.evaluate("2018", variation, "Loose", region)
                    for region in ("EBInc", "EEInc")]
        factors = corrector.object_sf("photon_pixel_veto", photons, "pixelSeed", which)
        np.testing.assert_allclose(ak.to_numpy(ak.flatten(factors)), expected, rtol=1e-12)
