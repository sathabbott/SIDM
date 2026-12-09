# -----------------------------------------------------------------------------
# measure.py
# Measure ABCD yields using the pinned PR #90 histogram and region definitions.
# -----------------------------------------------------------------------------
import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np
from coffea import util

from sidm import BASE_DIR
from sidm.tools.utilities import get_lumixs_weight

sys.path.insert(0, str(Path(BASE_DIR) / "studies/limit_plotting"))
from sidm.studies.limit_plotting import shape_tools

CHANNELS = ("SR_4mu", "SR_2mu2e")
DIAGNOSTICS = ("muon_id", "electron_reco", "photon_pixel_veto")
CATEGORIES = ("uncorrected", "nominal", "pileupUp", "pileupDown") + tuple(
    f"with_{correction}{shift}" for correction in DIAGNOSTICS for shift in ("", "Up", "Down")
)


def region_rows(sample_out, sample, version, expected_events=None):
    """Return rows for each channel, ABCD plane, region and varied weight."""
    metadata = sample_out["metadata"]
    assert metadata["is_data"] == {False} and metadata["year"] == {"2024"}, metadata
    assert metadata["production"] == {"run3_v2"}
    assert metadata["corrections"] == {"pileup"} and metadata["monitored_corrections"] == set(DIAGNOSTICS)
    assert metadata["n_evts"] == metadata["scaled_sum_weights"]
    if expected_events is not None:
        assert metadata["n_evts"] == expected_events, (sample, metadata)
    positive_sum = metadata["scaled_sum_weights_corrected"]["all_event_level"]
    assert np.isfinite(positive_sum) and positive_sum > 0, (sample, metadata)
    assert metadata["gen_filter_eff"] == {1.0}, (sample, metadata)
    scale = get_lumixs_weight(sample, "2024", metadata["scaled_sum_weights"], "run3_v2")
    assert np.isfinite(scale) and scale > 0

    rows = []
    for channel in CHANNELS:
        sums = {}
        for plane in shape_tools.PLANES:
            for category, variant in [(c, "") for c in CATEGORIES] + [
                ("uncorrected", "_iso_up"), ("nominal", "_iso_up")
            ]:
                shapes = shape_tools.region_shapes_6d(
                    sample_out, channel, plane, sample_name=sample, syst=category, variant=variant
                )
                assert shapes is not None and set(shapes) == set(shape_tools.ABCD_REGIONS)
                for index, shape in shapes.items():
                    sumw = float(shape.sumw.sum()) / scale
                    sumw2 = float(shape.sumw2.sum()) / scale**2
                    assert math.isfinite(sumw) and math.isfinite(sumw2) and sumw >= 0 and sumw2 >= 0
                    if category == "uncorrected":
                        np.testing.assert_allclose((sumw, sumw2), round(sumw), rtol=1e-12, atol=1e-12)
                        sumw = sumw2 = round(sumw)
                    sums[plane, category, variant, index] = sumw
                    rows.append(dict(
                        point=sample, format=version, channel=channel, plane=plane,
                        region=shape_tools.ABCD_REGIONS[index], weight=category,
                        isolation="scaled_1p10" if variant else "nominal",
                        sumw=sumw, sumw2=sumw2, generated=metadata["n_evts"],
                        cutflow_total=positive_sum,
                    ))
        for category in CATEGORIES:
            np.testing.assert_allclose(sums["iso_iso", category, "", 0],
                                       sums["iso_dphi", category, "", 0], rtol=1e-12, atol=1e-12)
    return rows


def main():
    """Read four pilot worker outputs or merged outputs from both formats."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()

    shape_tools.dt.use_campaign("systematics_v4")
    rows = []
    for version in ("exoNanoAOD_v2", "miniaod_ws20"):
        pattern = f"{version}-*.coffea" if args.pilot else f"{version}/*.coffea"
        paths = sorted(args.input_dir.glob(pattern))
        assert len(paths) == (2 if args.pilot else 8), paths
        for path in paths:
            loaded = util.load(str(path))
            if args.pilot:
                assert len(loaded["processed"]) == 1, (path, loaded.keys())
            [(sample, sample_out)] = loaded.get("out", loaded).items()
            print(f"{version} {sample} {sample_out['metadata']}", flush=True)
            rows.extend(region_rows(sample_out, sample, version, expected_events=500 if args.pilot else None))

    with args.output.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
