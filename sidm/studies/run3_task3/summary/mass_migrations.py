"""Verify mass templates from matched event IDs and measure each bin's paired error."""
import argparse
from bisect import bisect_right
from collections import defaultdict
import csv
import math
from pathlib import Path


FORMATS = ("EXONanoAOD", "MiniAOD_made")
PLANES = ("iso_dphi", "iso_iso")
WEIGHTS = ("uncorrected", "nominal", "pileupUp", "pileupDown")


def read(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def event_bin(row, plane, lower_edges):
    if row is None or not row[plane]:
        return "", ""
    mass = float(row["ljlj_mass"])
    assert math.isfinite(mass) and mass >= lower_edges[0]
    return row[plane], lower_edges[bisect_right(lower_edges, mass) - 1]


def compare(cohort, folder, bins_writer, events_writer):
    shapes = read(folder / "mass-shapes.csv")
    intervals = sorted({(float(row["low"]), float(row["high"])) for row in shapes})
    lower_edges = [low for low, high in intervals]
    assert intervals and all(high > low for low, high in intervals)
    assert [high for low, high in intervals[:-1]] == lower_edges[1:]
    matched = defaultdict(dict)
    for row in read(folder / "selected-ids.csv"):
        key = tuple(row[k] for k in ("point", "channel", "chunk", "run", "luminosityBlock", "event"))
        assert row["format"] in FORMATS and row["format"] not in matched[key]
        matched[key][row["format"]] = row

    contributions = defaultdict(lambda: defaultdict(dict))
    changed = 0
    for key, routes in sorted(matched.items()):
        exo, mini = (routes.get(fmt) for fmt in FORMATS)
        if exo and mini:
            assert all(float(exo[w]) == float(mini[w]) for w in WEIGHTS), key
        for plane in PLANES:
            initial, final = [event_bin(row, plane, lower_edges) for row in (exo, mini)]
            for fmt, location in zip(FORMATS, (initial, final)):
                region, low = location
                if region:
                    contributions[(*key[:2], plane, region, low)][fmt][key] = routes[fmt]
            if initial != final:
                events_writer.writerow((cohort, *key, plane, *initial, *final,
                                        exo["ljlj_mass"] if exo else "",
                                        mini["ljlj_mass"] if mini else "",
                                        float((exo or mini)["nominal"])))
                changed += 1

    verified = {}
    for row in shapes:
        key = (row["point"], row["channel"], row["plane"], row["region"], float(row["low"]))
        weight, fmt = row["variation"], row["format"]
        values = contributions[key][fmt]
        weights = [float(event[weight]) for event in values.values()]
        for quantity, actual in (("sumw", math.fsum(weights)),
                                 ("sumw2", math.fsum(w * w for w in weights))):
            assert math.isclose(actual, float(row[quantity]), rel_tol=1e-8, abs_tol=1e-8), (key, row)
        pair = verified.setdefault((key, weight), {})
        assert fmt not in pair
        pair[fmt] = row

    pairs = {(row["point"], row["channel"]) for row in shapes}
    expected = {((*pair, plane, region, low), weight)
                for pair in pairs for plane in PLANES for region in "ABCD"
                for low in lower_edges for weight in WEIGHTS}
    assert verified.keys() == expected
    assert contributions.keys() == {key for key, weight in expected}
    affected = 0
    for (key, weight), pair in verified.items():
        assert set(pair) == set(FORMATS)
        exo, mini = (contributions[key][fmt] for fmt in FORMATS)
        removed = exo.keys() - mini.keys()
        added = mini.keys() - exo.keys()
        if not (removed or added):
            continue
        differences = [-float(exo[event][weight]) for event in removed]
        differences.extend(float(mini[event][weight]) for event in added)
        delta = math.fsum(differences)
        exo_bin, mini_bin = (pair[fmt] for fmt in FORMATS)
        assert math.isclose(delta, float(mini_bin["sumw"]) - float(exo_bin["sumw"]), abs_tol=1e-8)
        bins_writer.writerow((cohort, *key, float(mini_bin["high"]), weight, len(removed),
                              len(added), delta, math.sqrt(math.fsum(d*d for d in differences))))
        affected += 1
    return len(verified), affected, changed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", nargs=2, action="append", required=True,
                        metavar=("NAME", "RESULTS_DIR"), help="Repeat once per disjoint input cohort.")
    parser.add_argument("--output", type=Path, required=True, help="Directory for verified tables.")
    args = parser.parse_args()
    folders = {name: Path(path) for name, path in args.cohort}
    if len(folders) != len(args.cohort) or len({p.resolve() for p in folders.values()}) != len(folders):
        parser.error("Each cohort must have a distinct name and input directory.")
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    with (out / "changed-mass-bins.csv").open("w", newline="") as bins, (
         out / "mass-migrations.csv").open("w", newline="") as events:
        bins_writer, events_writer = csv.writer(bins), csv.writer(events)
        bins_writer.writerow(("cohort", "point", "channel", "plane", "region", "low_GeV",
                              "high_GeV", "variation", "EXO_only_in_bin", "Mini_only_in_bin",
                              "Mini_minus_EXO", "paired_mc_error"))
        events_writer.writerow(("cohort", "point", "channel", "chunk", "run", "luminosityBlock",
                                "event", "plane", "EXO_region", "EXO_bin_low_GeV", "Mini_region",
                                "Mini_bin_low_GeV", "EXO_mass_GeV", "Mini_mass_GeV", "nominal_weight"))
        for cohort, folder in folders.items():
            total, changed, moves = compare(cohort, folder, bins_writer, events_writer)
            print(f"{cohort}: verified {total} paired bins, {changed} with migrations, "
                  f"{moves} event-plane migrations")
