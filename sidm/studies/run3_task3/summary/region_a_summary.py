"""Join the paired region-A yields and the old, full v2 grid by generated sample."""
import argparse
import csv
import math
from pathlib import Path


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def sample_name(row):
    dark_mass = row["mZd_GeV"].replace(".", "p")
    ctau = row["ctau_mm"].replace(".", "p")
    return f'{row["generated"]}_{row["mB_GeV"]}GeV_{dark_mass}GeV_{ctau}mm'


def summarize(efficiencies, ranking, cohorts, luminosity):
    labels = {r["point"]: sample_name(r) for r in
              read(efficiencies)}
    grid = {(r["sample"], r["reconstructed_channel"]): r for r in
            read(ranking)}
    entries = []
    for cohort, folder in cohorts.items():
        coverage = {(r["point"], r["format"]): r for r in read(folder / "coverage.csv")}
        regions = {(r["point"], r["channel"], r["format"]): r for r in
                   read(folder / "regions.csv") if r["plane"] == "iso_dphi"
                   and r["region"] == "A" and r["variation"] == "nominal"}
        for r in read(folder / "paired-differences.csv"):
            if (r["plane"], r["region"], r["variation"]) != ("iso_dphi", "A", "nominal"):
                continue
            point, channel = r["point"], r["channel"]
            sample = labels.get(point, point)
            old = grid[sample, channel]
            exo, mini = [regions[point, channel, fmt] for fmt in ("EXONanoAOD", "MiniAOD_made")]
            a, b = [float(side["sumw"]) for side in (exo, mini)]
            n = int(coverage[point, "EXONanoAOD"]["generated"])
            assert int(coverage[point, "MiniAOD_made"]["generated"]) == n
            assert math.isclose(b - a, float(r["delta"]), abs_tol=1e-8)
            assert int(exo["raw"]) == int(r["common"]) + int(r["EXO_only"])
            assert int(mini["raw"]) == int(r["common"]) + int(r["Mini_only"])
            scale = float(coverage[point, "EXONanoAOD"]["ordinary_scale"])
            assert math.isclose(scale * n, luminosity)
            entries.append(dict(cohort=cohort, sample=sample, reconstructed=channel, generated=n,
                EXO_raw=exo["raw"], Mini_raw=mini["raw"], EXO_only=r["EXO_only"],
                Mini_only=r["Mini_only"], common=r["common"], EXO_nominal=a,
                EXO_nominal_mc_error=math.sqrt(float(exo["sumw2"])), Mini_nominal=b,
                Mini_nominal_mc_error=math.sqrt(float(mini["sumw2"])),
                paired_nominal_difference=r["delta"], paired_mc_error=r["paired_mc_error"],
                EXO_events_per_fb=a*scale, Mini_events_per_fb=b*scale,
                old_v2_generated=old["generated_events"], old_v2_raw=old["selected_count"],
                old_v2_events_per_fb=old["nominal_events_per_fb"]))
        assert sum(row["cohort"] == cohort for row in entries) == len(coverage)
    return entries


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", nargs=2, action="append", required=True,
                        metavar=("NAME", "RESULTS_DIR"), help="Repeat once per disjoint input cohort.")
    parser.add_argument("--output", type=Path, required=True, help="Directory for verified tables.")
    parser.add_argument("--efficiencies", type=Path, required=True)
    parser.add_argument("--ranking", type=Path, required=True)
    parser.add_argument("--luminosity", type=float, default=109.28888952828577,
                        help="Expected integrated luminosity in inverse femtobarns.")
    args = parser.parse_args()
    folders = {name: Path(path) for name, path in args.cohort}
    if len(folders) != len(args.cohort) or len({p.resolve() for p in folders.values()}) != len(folders):
        parser.error("Each cohort must have a distinct name and input directory.")
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    rows = summarize(args.efficiencies, args.ranking, folders, args.luminosity)
    with (out / "region-A-summary.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified {len(rows)} region-A comparisons.")
