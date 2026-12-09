# -----------------------------------------------------------------------------
# compare.py
# Compare paired 2024 signal diagnostic yields to the previous raw benchmark.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import Counter
from math import isclose
from pathlib import Path

POINTS = dict(zip("Oa Ob Oc Od Oe Of Og Oh".split(), (
    Path(__file__).parent.parent / "paired" / "samples.txt"
).read_text(encoding="utf8").split(), strict=True))
VERSIONS = {
    "exoNanoAOD_v2": ("EXONanoAOD", "reference"),
    "miniaod_ws20": ("MiniAOD_made", "rebuilt"),
}


def raw_counts(directory, pilot):
    """Read matched raw region-A counts, including zero-count combinations."""
    if pilot:
        expected = Counter()
        with (directory / "selected-event-ids.csv").open(encoding="utf8") as handle:
            for row in csv.DictReader(handle):
                if row["chunk"] == "s000" and row["selection"] == "region_A":
                    expected[row["point"], row["channel"], row["format"]] += 1
        return expected

    expected = {}
    with (directory / "raw-yields.csv").open(encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            if row["selection"] != "region_A":
                continue
            for published, short in VERSIONS.values():
                expected[row["point"], row["channel"], short] = int(row[published])
    return expected


def relative_percent(varied, nominal):
    """Return the signed relative shift or an empty value if the baseline is zero."""
    return 100 * (varied / nominal - 1) if nominal else None


def check_pileup_reference(path, measured):
    """Reconcile the diagnostic campaign with the independent pileup-only run."""
    check_count = 0
    fmt_lookup = {name: fmt for fmt, (name, _short) in VERSIONS.items()}
    categories = {"uncorrected", "nominal", "pileupUp", "pileupDown"}
    with path.open(encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            if row["variation"] not in categories:
                continue
            key = (row["point"], fmt_lookup[row["format"]], row["channel"], row["plane"], row["region"])
            value = measured[key][row["variation"], "nominal"]
            for field in ("sumw", "sumw2"):
                assert isclose(float(value[field]), float(row[field]), rel_tol=2e-7, abs_tol=1e-10), (
                    key, row["variation"], field, value[field], row[field]
                )
            check_count += 1
    assert check_count == len(measured) * len(categories)
    print(f"Stage 1 and Stage 2 agree on sumw and sumw2 for {check_count} histogram integrals.")


def check_pileup_profiles(path, measured):
    """Match the C–I weight sums to the independent branch-only reweighting."""
    names = {"nominal": "nominal", "up": "pileupUp", "down": "pileupDown"}
    fmt_lookup = {short: fmt for fmt, (_name, short) in VERSIONS.items()}
    count = 0
    with path.open(encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            key = (row["point"], fmt_lookup[row["format"]], row["channel"], "iso_dphi", "A")
            region_a = measured[key]
            expected = float(row["sumw_ci"])
            observed = float(region_a[names[row["variation"]], "nominal"]["sumw"])
            assert isclose(expected, observed, rel_tol=2e-7, abs_tol=1e-10), (key, expected, observed)
            assert int(row["n_region_A"]) == int(region_a["uncorrected", "nominal"]["sumw"])
            assert int(row["n_gen"]) == int(region_a["uncorrected", "nominal"]["generated"])
            count += 1
    assert count == 96
    print(f"Independent branch-only reweighting agrees in all {count} region-A histogram integrals.")


def main():
    """Validate region-A counts and tabulate weighted diagnostic shifts."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("raw_benchmark", type=Path)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--pileup-reference", type=Path)
    parser.add_argument("--pileup-profiles", type=Path)
    args = parser.parse_args()

    benchmark = raw_counts(args.raw_benchmark, args.pilot)
    sample_points = {sample: point for point, sample in POINTS.items()}
    yields = {}
    with args.input.open(encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            name = (sample_points[row["point"]], row["format"], row["channel"], row["plane"], row["region"])
            key = (row["weight"], row["isolation"])
            variation = yields.setdefault(name, {})
            assert key not in variation, (name, key)
            variation[key] = row

    shifts = []
    for (point, fmt, channel, plane, region), variations in sorted(yields.items()):
        raw = int(variations["uncorrected", "nominal"]["sumw"])
        nominal = float(variations["nominal", "nominal"]["sumw"])
        if region == "A":
            assert raw == benchmark[point, channel, VERSIONS[fmt][1]], (point, fmt, channel, plane, raw)

        def varied(name):
            """Read the sum of an unshifted-isolation weight category."""
            return float(variations[name, "nominal"]["sumw"])

        isolation_raw = int(variations["uncorrected", "scaled_1p10"]["sumw"])
        isolation_nominal = float(variations["nominal", "scaled_1p10"]["sumw"])
        if region == "A":
            assert isolation_raw <= raw and isolation_nominal <= nominal + 1e-10

        result = dict(point=point, format=fmt, channel=channel, plane=plane, region=region,
                      generated=int(variations["nominal", "nominal"]["generated"]),
                      raw=raw, pileup_nominal=nominal,
                      pileup_up_pct=relative_percent(varied("pileupUp"), nominal),
                      pileup_down_pct=relative_percent(varied("pileupDown"), nominal),
                      isolation_raw=isolation_raw, isolation_varied=isolation_nominal,
                      isolation_shift_pct=relative_percent(isolation_nominal, nominal))
        for correction in ("muon_id", "electron_reco", "photon_pixel_veto"):
            correction_nominal = varied(f"with_{correction}")
            result[f"{correction}_nominal_pct"] = relative_percent(correction_nominal, nominal)
            for direction in ("Up", "Down"):
                result[f"{correction}_{direction.lower()}_pct"] = relative_percent(
                    varied(f"with_{correction}{direction}"), correction_nominal)
        shifts.append(result)

    assert len(shifts) == (64 if args.pilot else 256)
    if args.pileup_reference:
        check_pileup_reference(args.pileup_reference, yields)
    if args.pileup_profiles:
        check_pileup_profiles(args.pileup_profiles, yields)
    with args.output.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(shifts[0]))
        writer.writeheader()
        writer.writerows(shifts)
    print(f"Verified {len(shifts)} yield rows and reproduced all {len(shifts) // 4} region-A counts.")


if __name__ == "__main__":
    main()
