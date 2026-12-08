"""Regression tests for the sample-specific EXONanoAOD DSA segment estimate."""
import awkward as ak
import numpy as np
import pytest
from coffea.nanoevents.methods import base

from sidm.tools import sidm_processor, utilities


def make_events(metadata):
    # CSC only, DT only, seven CSC hits, a healthy doubled-DT coincidence,
    # and a maximal byte-sized CSC hit count to exercise integer promotion.
    records = ak.zip({
        "nSegments": [[0, 6, 2, 4, 18], []],
        "nDTSegments": [[0, 3, 1, 2, 9], []],
        "nCSCSegments": [[0, 3, 1, 2, 9], []],
        "trkNumCSCHits": ak.values_astype([[6, 0, 7, 6, 255], []], np.uint8),
    })
    return ak.zip({"DSAMuon": records}, depth_limit=1, with_name="NanoEvents",
                  behavior=base.behavior, parameters={"metadata": metadata})


def test_v2_fileset_uses_estimated_total():
    sample = "4Mu_100GeV_0p25GeV_0p02mm"
    entry = utilities.make_fileset([sample], "exoNanoAOD_v2", max_files=1,
                                   location_cfg="signal_run3_v2_2024.yaml")[sample]
    assert entry["metadata"]["year"] == "2024"
    assert entry["metadata"]["ntuple_format"] == "exoNanoAOD_v2"
    events = make_events(entry["metadata"])
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[1, 3, 3, 3, 52], []]
    assert ak.to_list(events.DSAMuon.nCSCSegments) == [[0, 3, 1, 2, 9], []]


@pytest.mark.parametrize("metadata", [{}, {"ntuple_format": "MiniAOD"}, {"ntuple_format": "llpNanoAOD_v2"}])
def test_unmarked_inputs_use_stored_total(metadata):
    events = make_events(metadata)
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[0, 6, 2, 4, 18], []]

def test_unlisted_central_exonano_lfn_uses_estimate():
    # The primary dataset and the filename are arbitrary. The processing tag identifies EXO.
    events = make_events({"filename": "root://test//store/mc/Campaign/SomeMC/NANOAODSIM/"
                                      "EXONanoV15_GT-v1/00000/unlisted.root"})
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[1, 3, 3, 3, 52], []]


def test_private_copy_with_exo_in_filename_is_not_an_exo_production_tag():
    events = make_events({"filename": "/store/user/test/EXONanoV15/new_mini_from_exonanoaod.root"})
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[0, 6, 2, 4, 18], []]

def test_maker_provenance_preserves_native_total_even_in_exo_directory():
    events = make_events({"ntuple_format": "exoNanoAOD_v2"})
    segments = events.DSAMuon.nSegments
    native = ak.with_parameter(ak.flatten(segments), "__doc__", "from hit pattern (SIDMNano/MiniAODDSA@abc)")
    events["DSAMuon", "nSegments"] = ak.unflatten(native, ak.num(segments))
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[0, 6, 2, 4, 18], []]


def test_custom_miniaod_fileset_preserves_native_total(tmp_path, monkeypatch):
    configs = tmp_path / "configs" / "ntuples"
    configs.mkdir(parents=True)
    (configs / "private.yaml").write_text(
        "run2024:\n  ntuple_format: MiniAOD\n  path: /ntuples/\n"
        "  samples:\n    sig:\n      path: rebuilt/\n      files: [new.root]\n      year: '2024'\n")
    monkeypatch.setattr(utilities, "BASE_DIR", str(tmp_path))
    entry = utilities.make_fileset(["sig"], "run2024", location_cfg="private.yaml")["sig"]
    events = make_events(entry["metadata"])
    sidm_processor._apply_exonanoaod_dsa_nsegments(events)
    assert ak.to_list(events.DSAMuon.nSegments) == [[0, 6, 2, 4, 18], []]
