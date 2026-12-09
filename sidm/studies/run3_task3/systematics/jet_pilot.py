# -----------------------------------------------------------------------------
# jet_pilot.py
# Check how Summer24 jet corrections affect the isolation of the chosen pair.
# -----------------------------------------------------------------------------
import csv
import sys
from functools import partial
from pathlib import Path

import awkward as ak
import numpy as np
from coffea.nanoevents import NanoEventsFactory

from sidm import BASE_DIR
from sidm.definitions.hists import abcd_ljs, hist_defs
from sidm.tools.corrections import Corrections
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.tools.sidm_processor import SidmProcessor
from sidm.tools.utilities import make_fileset

sys.path.insert(0, str(Path(BASE_DIR) / "studies/limit_plotting"))
from sidm.studies.limit_plotting import shape_tools

CHANNELS = ("SR_4mu", "SR_2mu2e")
SAMPLES = ("2Mu2E_500GeV_1p2GeV_19p0mm", "4Mu_1000GeV_1p2GeV_0p96mm")
FORMATS = ("exoNanoAOD_v2", "miniaod_ws20")


def region_a_diagnostic(channel, objs, _events):
    """Test shifts of the matched jet energy with the analysis pair fixed."""
    axes_hist = hist_defs[shape_tools.SIXD_HISTS[channel]]
    keep = axes_hist.evt_mask(objs)
    axes = {axis.name: axis.fill_func(objs, keep) for axis in axes_hist.axes}
    cuts = shape_tools.NOMINAL
    second_leg = (axes["disp1"] >= cuts.lost_hit_min if channel == "SR_2mu2e"
                  else axes["disp1"] < cuts.pixel_hit_max)
    fixed = ak.fill_none((axes["abs_dphi"] >= cuts.dphi_cut)
                        & (axes["ljlj_mass"] >= cuts.mass_floor)
                        & (axes["disp0"] < cuts.pixel_hit_max) & second_leg, False)
    ljs = abcd_ljs(objs, keep)[fixed]
    if not len(ljs):
        return ak.Array([])

    jet = ljs.matched_jet
    has_jet = ~ak.is_none(jet, axis=1)
    pt = ak.to_numpy(ak.flatten(ak.fill_none(jet.pt, 0)))
    eta = ak.to_numpy(ak.flatten(ak.fill_none(jet.eta, 0)))
    present = ak.to_numpy(ak.flatten(has_jet))
    corr = Corrections("2024", [])
    entry = corr.entry("jet_energy")
    jes = np.zeros(len(pt))
    jes[present] = corr.correction(entry["file"], entry["jes_uncertainty"]).evaluate(
        eta[present], pt[present]
    )
    jes = ak.unflatten(jes, ak.num(ljs, axis=1))

    isolation = ljs.isolation
    variants = {
        "nominal": isolation,
        "pr90_iso_up": isolation * 1.10,
        "summer24_jes_up": isolation * (1 + jes),
        "summer24_jes_down": isolation * (1 - jes),
    }
    values = {name: (iso[:, 0] < cuts.iso_cut) & (iso[:, 1] < cuts.iso_other)
              for name, iso in variants.items()}
    values["n_matched"] = ak.sum(has_jet, axis=1)
    values["jes_max"] = ak.max(jes, axis=1)
    return ak.zip(values)


def main():
    """Evaluate the summer24 total JES on the four pilot inputs."""
    shape_tools.dt.use_campaign("systematics_v4")
    rows = []
    for version in FORMATS:
        fileset = make_fileset(SAMPLES, version, max_files=1,
                               location_cfg="signal_run3_matched_2024.yaml", replace_xcache=True)
        for sample, entry in fileset.items():
            file_path, = entry["files"]
            metadata = dict(entry["metadata"], dataset=sample, filename=file_path,
                            entrystart=0, entrystop=500)
            assert metadata["is_data"] is False and str(metadata["year"]) == "2024"
            print(f"{version} {sample}: {file_path}", flush=True)
            events = NanoEventsFactory.from_root(
                {file_path: "Events"}, schemaclass=LLPNanoAODSchema,
                metadata=metadata, mode="virtual"
            ).events()
            # Run one channel at a time so its debug branch sees its own selected pair.
            for channel in CHANNELS:
                processor = SidmProcessor(
                    [channel], ["abcd_limits_data"], corrections=None, unweighted_hist=True,
                    debug=True, include_default_debug_branches=False, debug_suppress_failures=False,
                    debug_branches={"jet_diagnostic": partial(region_a_diagnostic, channel)},
                )
                output = processor.process(events)[sample]
                result = output["debug"]["0.4"][channel]["jet_diagnostic"].value
                if not len(result):
                    continue
                region = shape_tools.region_shapes_6d(output, channel, "iso_dphi", sample_name=sample)
                assert ak.sum(result.nominal) == region[0].sumw.sum()
                for name in ("pr90_iso_up", "summer24_jes_up", "summer24_jes_down"):
                    rows.append(dict(
                        point=sample, format=version, channel=channel,
                        variation=name, candidates=len(result),
                        matched_jets=int(ak.sum(result.n_matched)),
                        max_jes_pct=float(100 * ak.max(result.jes_max)),
                        nominal=int(ak.sum(result.nominal)), varied=int(ak.sum(result[name])),
                        moved_in=int(ak.sum(result[name] & ~result.nominal)),
                        moved_out=int(ak.sum(result.nominal & ~result[name])),
                    ))

    with Path(sys.argv[1]).open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
