"""Exercise the candidate processor, CLI routing and saved chunk boundaries."""
from contextlib import redirect_stdout
from copy import deepcopy
from dataclasses import replace
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import awkward as ak
from coffea.util import load
from coffea.nanoevents.methods import nanoaod
import numpy as np
import yaml
import uproot

import blinding_fixture as fixtures
import campaign
from sidm.scripts.merge_coffea_chunks_eos import combine_normalized_chunks
from sidm.tools import blinding

sidm_processor = fixtures.sidm_processor
worker = fixtures.run_sidm_chunk
shapes = fixtures.shape_tools
SOURCE = "synthetic_2024.yaml:fixture"
INPUT = "root://example.invalid//store/synthetic/fixture.root"
CHANNELS = fixtures.SAMPLES


def seed(work, sample, a_id, control_id):
    """Make certified trigger-pass and trigger-fail copies of A and a control."""
    path = work / f"{sample}.root"
    with uproot.open(path) as source:
        assert "genWeight" in source["Events"], f"Expected simulated events in {path}"
    events = fixtures.NanoEventsFactory.from_root(
        {str(path): "Events"}, schemaclass=fixtures.LLPNanoAODSchema,
        metadata=dict(dataset="SyntheticFixture", filename=str(path), is_data=False,
                      year="2024", skim_factor=1.0, production="run3_v2",
                      ntuple_format="MiniAOD", entrystart=0, entrystop=4), mode="eager",
    ).events()
    indices = []
    event_ids = ak.to_numpy(events.event)
    for event_id in (a_id, a_id, control_id, control_id):
        found = np.flatnonzero(event_ids == event_id)
        assert len(found) == 1, f"Expected a unique simulation event {event_id} in {path}"
        indices.append(int(found[0]))
    events = events[indices]
    events["run"] = ak.Array([1] * 4)
    events["luminosityBlock"] = ak.Array([1] * 4)
    events["event"] = ak.Array([101, 102, 103, 104])
    events["MET"] = ak.zip({"pt": [0.0] * 4, "phi": [0.0] * 4})
    trigger_bits = {bit: [False] * 4 for bit in fixtures.TRIGGERS}
    trigger_bits[fixtures.TRIGGERS[0]] = [True, False, True, False]
    events["HLT"] = ak.zip(trigger_bits)
    events.metadata["is_data"] = True
    return events


def write_control_cfg(relative_name):
    """Make a synthetic-only control selection with both HLT outcomes allowed."""
    cfg = Path(fixtures.BASE_DIR) / relative_name
    text = fixtures.utilities.load_yaml(str(Path(fixtures.BASE_DIR) / "configs/selections.yaml"))
    baseline = sidm_processor.SidmProcessor(list(blinding.NOMINAL_CHANNELS), [], corrections=None)
    for channel, built in baseline.build_cuts().items():
        text[channel] = dict(text[channel], evt_cuts=[c for c in built["evt"] if c != "pass triggers"])
    cfg.write_text(yaml.safe_dump(text))
    return cfg


def worker_fixture(work, fixture, channel, *, control_cfg, cases):
    """Use the actual worker CLI, save and reload, with I/O replaced by a fixture Runner."""
    calls = []
    filename = work / "synthetic-filelist.txt"
    filename.write_text(INPUT + "\n")
    fake_work_item = SimpleNamespace(filename=INPUT, entrystart=0, entrystop=4, uuid="raw-work-item")

    def stub_runner(**kwargs):
        """Replace only Coffea input I/O for this synthetic route."""
        assert kwargs["skipbadfiles"] is False

        def run(fileset, *, treename, processor_instance):
            """Run the ordinary worker's processor on the four fixture entries."""
            assert treename == "Events"
            assert fileset["SyntheticFixture"]["metadata"]["is_data"] is True
            calls.append("run")
            if "dropped file" in cases:
                return dict(out={}, processed=[], exception=0)
            collected = processor_instance.process(fixture)
            return dict(out=collected, processed=[fake_work_item], exception=0, metrics={"raw_entries": 4})

        return SimpleNamespace(run=run)

    output = work / f"{channel}-{'-'.join(cases) or 'success'}.coffea"
    argv = ["worker", "--sample", "SyntheticFixture", "--filelist", str(filename),
            "--output", str(output), "--channels", channel, "--hist-collections", "abcd_limits_data",
            "--corrections", "none", "--allow-data", "--selections-cfg", control_cfg,
            "--blind-2024-source", "unknown:route" if "unknown" in cases else SOURCE]
    if "trace" in cases:
        argv.append("--trace-cutflow-events")
    expected = not cases
    with patch.object(sys, "argv", argv), patch.object(worker, "NTUPLE_DIR", work / "catalog"), \
            patch.object(worker.processor, "Runner", side_effect=stub_runner), redirect_stdout(io.StringIO()) as stdout:
        try:
            worker.main()
        except SystemExit:
            assert not expected and not output.exists(), cases
        else:
            assert expected
    assert ("run" in calls) == (not {"unknown", "trace"}.intersection(cases))
    assert "Applying 2024 Golden JSON" not in stdout.getvalue()
    assert "events removed" not in stdout.getvalue()
    if not expected:
        return
    chunk = load(str(output))
    assert set(chunk) == {"out", "processed", "exception"}
    assert [vars(item) for item in chunk["processed"]] == [{"filename": "/store/synthetic/fixture.root"}]
    with patch.object(campaign, "local_copy", return_value=str(output)):
        assert campaign.processed_files(None, str(output)) == {"/store/synthetic/fixture.root"}
    sample = chunk["out"]["SyntheticFixture"]
    assert "debug" not in sample
    assert sample["metadata"]["n_evts"] == sample["metadata"]["scaled_sum_weights"] == 2
    assert "n_removed_golden_json" not in sample["metadata"]
    flow = sample["cutflow"][channel].rows
    assert flow["None"]["raw"] == 2 and "pass triggers" not in flow
    assert next(reversed(flow.values()))["raw"] == 2
    hist = sample["hists"][shapes.SIXD_HISTS[channel]]
    assert hist.sum(flow=True).value == 2
    for plane in shapes.PLANES:
        values = fixtures.region_yields(sample, channel, plane, allow_data_sr=True)
        assert values["A"] == 0
        print(channel, plane, values)
    return chunk


def alternate_fixture(channel):
    """Test that moving A to an alternate C bin cannot recover a vetoed event."""
    vec = ak.zip(dict(pt=[[120.0, 120.0]], eta=[[0.0, 0.0]], phi=[[0.0, 2.0]], mass=[[0.0, 0.0]]),
                 with_name="PtEtaPhiMLorentzVector", behavior=nanoaod.behavior)
    vec["isolation"] = ak.Array([[0.05, 0.05]])
    vec["muon_n"] = ak.Array([[2, 0 if channel == "SR_2mu2e" else 2]])
    vec["muons"] = ak.zip({"trkNumPixelHits": ak.Array([[[2], [2]]])})
    vec["egamma"] = ak.zip({"lostHits": ak.Array([[[1], [1]]])})
    objs = {"candidate_ljs": vec}
    mask = blinding.offline_region_a(objs, [], channel, 1)
    assert mask.tolist() == [True]
    name = shapes.SIXD_HISTS[channel]
    alt = replace(shapes.NOMINAL, dphi_cut=2.4)
    for after_veto in (False, True):
        hist = deepcopy(fixtures.hist_defs[name])
        hist.make_hist(name, [channel])
        if not after_veto:
            hist.hist.fill(channel=channel, iso0=0.05, iso1=0.05, disp0=2,
                           disp1=1 if channel == "SR_2mu2e" else 2, abs_dphi=2, ljlj_mass=150)
        result = fixtures.region_yields(dict(hists={name: hist.hist}, metadata={"is_data": {True}}),
                                        channel, "iso_dphi", selection=alt)
        assert result["C"] == int(not after_veto)


def main():
    """Use approved simulation objects only, with an entirely synthetic route."""
    work = Path(sys.argv[1])
    shapes.dt.use_campaign("systematics_v4")
    catalog = work / "catalog"
    catalog.mkdir(exist_ok=True)
    (catalog / "synthetic_2024.yaml").write_text(yaml.safe_dump({"fixture": {
        "path": "root://example.invalid//store/synthetic/", "ntuple_format": "MiniAOD",
        "samples": {"SyntheticFixture": {
            "path": "", "files": ["fixture.root"], "year": "2024", "is_data": True, "skim_factor": 1.0,
        }},
    }}))
    control_cfg = f"configs/synthetic_blinding_test_{work.name}.yaml"
    config = write_control_cfg(control_cfg)
    mask = work / "synthetic_certification.json"
    mask.write_text(json.dumps({"1": [[1, 1]]}))
    real_lumi_mask = sidm_processor.lumi_tools.LumiMask
    try:
        for (channel, sample, a_id), control_id in zip(CHANNELS, (218, 149)):
            if len(sys.argv) > 2 and sys.argv[2] != channel:
                continue
            print("Checking", channel, flush=True)
            evt = seed(work, sample, a_id, control_id)
            # The separate candidate patch adds this constructor argument.
            # pylint: disable-next=unexpected-keyword-arg
            process = sidm_processor.SidmProcessor([channel], ["abcd_limits_data"], corrections=None,
                                                  selections_cfg=control_cfg,
                                                  blind_2024=True)
            with patch.object(sidm_processor.lumi_tools, "LumiMask", side_effect=lambda _p: real_lumi_mask(str(mask))):
                # Exercise transparently first so failure traces identify a code issue in the synthetic test.
                probe = sidm_processor.SidmProcessor(list(blinding.NOMINAL_CHANNELS), [], corrections=None)
                tested_veto = probe._process(evt, offline_probe=True)
                assert tested_veto.tolist() == [True, True, False, False]
                chunk = worker_fixture(work, evt, channel, control_cfg=control_cfg, cases=())
                worker_fixture(work, evt, channel, control_cfg=control_cfg, cases=("unknown",))
                worker_fixture(work, evt, channel, control_cfg=control_cfg, cases=("dropped file",))
                worker_fixture(work, evt, channel, control_cfg=control_cfg, cases=("trace",))
                broken = evt[:]
                broken["HLT"] = ak.without_field(broken.HLT, fixtures.TRIGGERS[-1])
                worker_fixture(work, broken, channel, control_cfg=control_cfg, cases=("missing HLT",))
                broken = evt[:]
                broken["Flag"] = ak.without_field(broken.Flag, "goodVertices")
                worker_fixture(work, broken, channel, control_cfg=control_cfg, cases=("missing MET flag",))
                # Keep the mask well typed even for one chunk with every event vetoed.
                empty = process.process(evt[:2])["SyntheticFixture"]
                assert empty["metadata"]["n_evts"] == 0 and not empty["cutflow"]
                empty_chunk = {"out": {"SyntheticFixture": empty}, "processed": [], "exception": 0}
                merged = combine_normalized_chunks([chunk, empty_chunk])["out"]["SyntheticFixture"]
                assert merged["metadata"]["n_evts"] == 2
                assert "n_removed_golden_json" not in merged["metadata"]
                assert merged["hists"][shapes.SIXD_HISTS[channel]].sum(flow=True).value == 2
                with patch.object(sidm_processor.SidmProcessor, "_process", return_value=np.zeros((4, 1), dtype=bool)):
                    worker_fixture(work, evt, channel, control_cfg=control_cfg, cases=("invalid veto",))
            fixtures.boundary_probe(channel)
            alternate_fixture(channel)
    finally:
        config.unlink()
    print("PASS trigger pass/fail, alternate edges, required flags, invalid masks, empty chunks and path-only collector coverage.")


if __name__ == "__main__":
    main()
