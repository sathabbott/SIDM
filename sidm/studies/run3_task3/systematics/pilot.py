# -----------------------------------------------------------------------------
# pilot.py
# Run the matched 2024 signal systematic diagnostics through the Condor worker.
# -----------------------------------------------------------------------------
import subprocess
import sys
from pathlib import Path

import uproot

from sidm.tools.utilities import make_fileset

CATALOG = "signal_run3_matched_2024.yaml"
SAMPLES = ("2Mu2E_500GeV_1p2GeV_19p0mm", "4Mu_1000GeV_1p2GeV_0p96mm")
FORMATS = ("exoNanoAOD_v2", "miniaod_ws20")
OUTPUT = Path(sys.argv[1])
OUTPUT.mkdir(parents=True, exist_ok=True)

for version in FORMATS:
    fileset = make_fileset(SAMPLES, version, max_files=1, location_cfg=CATALOG, replace_xcache=True)
    for sample, entry in fileset.items():
        metadata = entry["metadata"]
        assert metadata["is_data"] is False and str(metadata["year"]) == "2024"
        assert metadata["production"] == "run3_v2"
        file_path, = entry["files"]
        base = OUTPUT / f"{version}-{sample}"
        filelist = base.with_name(base.name + ".txt")
        filelist.write_text(f"{file_path}\n", encoding="utf8")
        with uproot.open(file_path) as root_file:
            events = root_file["Events"]
            branches = [key for key in events.keys() if "prefir" in key.lower()]
            print(f"{version} {sample} {events.num_entries=}, {branches=}", flush=True)
        subprocess.run(
            [sys.executable, "condor/run_sidm_chunk.py",
             "--sample", sample, "--filelist", str(filelist),
             "--output", str(base.with_name(base.name + ".coffea")), "--channels", "SR_4mu,SR_2mu2e",
             "--hist-collections", "abcd_limits", "--corrections", "pileup", "--syst-hists",
             "--monitor-corrections", "muon_id,electron_reco,photon_pixel_veto"],
            check=True,
        )
