"""Check the two catalogs against the eight matched 2024 signal samples."""
from pathlib import Path

from condor import run_sidm_chunk
from sidm.tools import utilities


def test_matched_2024_filesets(tmp_path, monkeypatch):
    catalog = "signal_run3_matched_2024.yaml"
    source = Path(utilities.BASE_DIR) / "configs" / "ntuples" / catalog
    (tmp_path / catalog).symlink_to(source)
    monkeypatch.setattr(run_sidm_chunk, "NTUPLE_DIR", tmp_path)

    # All points have five 500-event chunks. Four also have three 200-event chunks.
    points = {
        "Oa": ("2Mu2E_1000GeV_0p25GeV_2p0mm", 3),
        "Ob": ("2Mu2E_500GeV_1p2GeV_19p0mm", 0),
        "Oc": ("4Mu_1000GeV_0p25GeV_2p0mm", 3),
        "Od": ("4Mu_1000GeV_1p2GeV_0p96mm", 0),
        "Oe": ("4Mu_1000GeV_5p0GeV_40p0mm", 0),
        "Of": ("4Mu_200GeV_1p2GeV_48p0mm", 0),
        "Og": ("4Mu_500GeV_0p25GeV_4p0mm", 3),
        "Oh": ("4Mu_500GeV_5p0GeV_80p0mm", 3),
    }
    samples = [sample for sample, _ in points.values()]
    formats = {"exoNanoAOD_v2": "EXONanoAOD", "miniaod_ws20": "MiniAOD"}
    for version, fmt in formats.items():
        fileset = utilities.make_fileset(samples, version, location_cfg=catalog, replace_xcache=True)
        for tag, (sample, extra_chunks) in points.items():
            entry = fileset[sample]
            metadata, location = run_sidm_chunk.sample_metadata(sample, entry["files"])
            assert location == f"{catalog}:{version}"
            assert metadata == entry["metadata"]
            assert metadata["year"] == "2024" and metadata["ntuple_format"] == fmt
            assert metadata["production"] == "run3_v2" and not metadata["is_data"]
            assert utilities.get_gen_filter_eff(sample, metadata["production"], default=0) == 1
            chunks = [f"s{i:03d}" for i in range(5)] + [f"h{i:03d}" for i in range(extra_chunks)]
            mode, bs, dp, ctau = sample.split("_")
            prefix = f"SIDM_BsTo2DpTo{mode}_MBs-{bs[:-3]}_MDp-{dp[:-3]}_ctau-{ctau[:-2]}"
            if fmt == "EXONanoAOD":
                directory = f"/store/group/lpcmetx/SIDM/run3_samplegen/miniaod_study/2024/{prefix}/"
                expected = [f"{directory}{prefix}_2024_{chunk}.root" for chunk in chunks]
            else:
                directory = "/store/user/sabbott/sidm_condor/run3_miniaod_eight_20261207/nano/"
                expected = [f"{directory}{tag}_{chunk}.root" for chunk in chunks]
            assert entry["files"] == [f"root://cmseos.fnal.gov/{name}" for name in expected]
