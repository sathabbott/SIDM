# -----------------------------------------------------------------------------
# collect_membership.py
# Join the all-event constituent traces to the existing signal-electron rows.
# -----------------------------------------------------------------------------
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path

from coffea import util


WP90 = "Winter22_WP90"
WPL = "Fall17V2_WPL"
JETS = ("clustered", "ljs", "egm_ljs", "candidate_egm_ljs")
STAGES = ("raw", "non_overlap_cuts", "overlap_cut", "passed", "clustered", "ljs", "egm_ljs",
          "candidate_egm_ljs", "region_a_em")
KEY = ("point", "chunk", "run", "lumi", "event", "electron_index")
CUT_COLUMNS = {"pT > 20 GeV": "pt", "|eta| < 2.5": "eta", "Custom Cutbased": "id",
               "pixelSeed": "pixel_seed", "Photon DR Veto 0p025": "overlap",
               "eta-phi_veto": "eta_phi"}


def read_table(path):
    """Read the prior study's compact truth and selected-event tables."""
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as source:
        return list(csv.DictReader(source))


def event_key(row):
    """Get the run/lumi/event tuple inside one point and one input chunk."""
    return tuple(int(row[n]) for n in ["run", "lumi", "event"])


def dr(obj, other):
    """Compute ΔR from stored axes using phi in (-pi, pi]."""
    return math.hypot(float(obj["eta"]) - float(other["eta"]),
                      math.remainder(float(obj["phi"]) - float(other["phi"]), 2 * math.pi))


def parent_jet(trace, index, stage):
    """Map each photon to its actual anti-kt parent ID at this selection stage."""
    parents = {}
    for jet in trace[stage][index]:
        for photon in jet["photons"]:
            if photon in parents:
                raise ValueError(f"Duplicate photon {photon} at {stage}, event entry {index}")
            parents[photon] = jet["jet"]
    return parents


def write_rows(path, rows):
    """Save one stable column per field, keeping zero and unavailable distinct."""
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def analyze_chunk(chunk, filemeta, truths, selected, event_rows, associations, probes):
    """Audit pre-event-cut coverage and look up every candidate photon by row index."""
    fmt = chunk["route"]
    point, name = filemeta["point"], filemeta["chunk"]
    assert chunk["n_events"] == int(filemeta["events"])
    wp = chunk["traces"][WP90]
    wp_keys = [event_key(row) for row in wp["id"]]
    assert len(wp_keys) == len(set(wp_keys)) == int(filemeta["events"])
    assert set(wp_keys) == set(map(tuple, chunk["input_ids"]))
    assert set(wp["photon_cuts"]) == set(CUT_COLUMNS)
    wpl = chunk["traces"].get(WPL)
    if wpl:
        assert wp["id"] == wpl["id"] and wp["raw_photons"] == wpl["raw_photons"]
    region_keys = set(map(tuple, chunk["results"][WP90]["region_A"]))
    for choice, result in chunk["results"].items():
        for stage in ["category", "region_A"]:
            assert set(map(tuple, result[stage])) == selected[point, name, fmt, choice, stage]

    for entry, evkey in enumerate(wp_keys):
        el = wp["raw_electrons"][entry]
        photons = wp["raw_photons"][entry]
        all_truth = truths[point, name, evkey]
        probe_ids = {index for index, row in all_truth.items()
                     if row["wpl"] == "1" and row["wp90"] == "0"}
        wp90_e = set(wp["passed_electrons"][entry])
        parents = {s: parent_jet(wp, entry, s) for s in JETS}
        assert set(parents["clustered"]) == set(wp["passed_photons"][entry])
        for s in JETS[1:]:
            assert all(parents["clustered"][ph] == jet for ph, jet in parents[s].items())
        if wpl:
            wpl_e = set(wpl["passed_electrons"][entry])
            wp_parents = {s: parent_jet(wpl, entry, s) for s in JETS}
        event_rows.append(dict(point=point, chunk=name, format=fmt, **dict(zip(KEY[2:5], evkey)),
                               wp90_region_a=int(evkey in region_keys), probes=len(probe_ids)))
        for index, row in all_truth.items():
            # The pre-existing WPL label belongs to the rebuilt file. Verify the raw
            # electron key, coordinates, generator link and WP90 on this very input.
            current = el[index]
            assert current["genPartIdx"] == int(row["gen_index"])
            assert all(current[k] == float(row[k]) for k in ("pt", "eta", "phi"))
            assert bool(current["mvaNoIso_WP90"]) == bool(int(row["wp90"])) == (index in wp90_e)
            if wpl:
                assert bool(current["mvaFall17V2noIso_WPL"]) == bool(int(row["wpl"])) == (index in wpl_e)
        for i in sorted(probe_ids):
            key = dict(point=point, chunk=name, format=fmt, **dict(zip(KEY[2:5], evkey)), electron_index=i)
            out = dict(**key, pt=float(all_truth[i]["pt"]), lxy_cm=float(all_truth[i]["lxy_cm"]),
                       wp90_region_a=int(evkey in region_keys), **{s: 0 for s in STAGES})
            for j, ph in enumerate(photons):
                distance = dr(el[i], ph)
                if distance >= 0.025:
                    continue
                cut = {CUT_COLUMNS[k]: bool(mask[entry][j]) for k, mask in wp["photon_cuts"].items()}
                passed = j in wp["passed_photons"][entry]
                assert passed == all(cut.values())
                matches = {s: j in parents[s] for s in JETS}
                stages = dict(raw=True, non_overlap_cuts=all(v for k, v in cut.items() if k != "overlap"),
                              overlap_cut=cut["overlap"], passed=passed, **matches,
                              region_a_em=matches["candidate_egm_ljs"] and evkey in region_keys)
                other_near = [k for k, e in enumerate(el) if dr(e, ph) < 0.025]
                assoc = dict(**key, photon_index=j, dr=distance, photon_pt=ph["pt"],
                             **{s: int(v) for s, v in stages.items()},
                             jet_id=parents["clustered"].get(j, ""),
                             **{"cut_" + k: int(v) for k, v in cut.items()},
                             n_raw_e_within_dr=len(other_near),
                             n_signal_e_within_dr=sum(k in all_truth for k in other_near),
                             n_probe_within_dr=sum(k in probe_ids for k in other_near),
                             n_wp90_e_within_dr=sum(k in wp90_e for k in other_near),
                             wpl_passed=int(j in wpl["passed_photons"][entry]) if wpl else "",
                             wpl_clustered=int(j in wp_parents["clustered"]) if wpl else "",
                             wpl_ljs=int(j in wp_parents["ljs"]) if wpl else "",
                             wpl_overlap_cut=int(wpl["photon_cuts"]["Photon DR Veto 0p025"][entry][j])
                                  if wpl else "")
                for s, v in stages.items():
                    out[s] += int(v)
                associations.append(assoc)
            probes.append(out)


def main(args):
    """Verify both formats and write the probe and nearby-photon tables."""
    manifest = read_table(args.manifest)
    path_keys = {(r[fmt].split("/store/")[-1], fmt): r for r in manifest for fmt in ["reference", "rebuilt"]}
    truths = defaultdict(dict)
    for row in read_table(args.electrons):
        if row["format"] == "rebuilt":
            key = (row["point"], row["chunk"], event_key(row))
            i = int(row["electron_index"])
            assert i not in truths[key]
            truths[key][i] = row
    selected = defaultdict(set)
    for row in read_table(args.selected):
        selected[row["point"], row["chunk"], row["format"], row["choice"], row["selection"]].add(event_key(row))
    probes, associations, event_rows, seen, menus = [], [], [], set(), {}
    for fmt in ["reference", "rebuilt"]:
        files = sorted((args.eos / f"membership_{fmt}/chunks").glob("*.coffea"))
        assert files, f"No membership chunks for {fmt}"
        for path in files:
            for chunk in util.load(path)["chunks"]:
                filemeta = path_keys[chunk["path"].split("/store/")[-1], fmt]
                key = fmt, filemeta["point"], filemeta["chunk"]
                assert key not in seen and chunk["route"] == fmt
                seen.add(key)
                menus[fmt] = chunk["traces"][WP90]["menu"]
                analyze_chunk(chunk, filemeta, truths, selected, event_rows, associations, probes)
    assert len(seen) == len(manifest) * 2
    assert menus["rebuilt"] == menus["reference"]
    expected_per_format = sum(row["wpl"] == "1" and row["wp90"] == "0"
                              for lookup in truths.values() for row in lookup.values())
    assert Counter(r["format"] for r in probes) == {"rebuilt": expected_per_format, "reference": expected_per_format}
    assert len(event_rows) == 2 * sum(int(r["events"]) for r in manifest)
    # Compare rows common to both formats; selections and parent indices both have meaning.
    for dataset in [event_rows, probes, associations]:
        def comparable(fmt):
            return sorted(tuple(v for k, v in row.items() if k != "format" and not k.startswith("wpl_"))
                          for row in dataset if row["format"] == fmt)
        assert comparable("reference") == comparable("rebuilt")
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "menu.json").write_text(json.dumps(menus["rebuilt"], indent=2) + "\n")
    for name, data in [("events", event_rows), ("electrons", probes), ("associations", associations)]:
        write_rows(args.out / f"{name}.csv", data)
    total = []
    for point in ["0p2", "2p0", "19p0", "all"]:
        rows = [r for r in probes if r["format"] == "rebuilt" and point in ("all", r["point"])]
        pairs = [r for r in associations if r["format"] == "rebuilt" and point in ("all", r["point"])]
        evts = [r for r in event_rows if r["format"] == "rebuilt" and point in ("all", r["point"])]
        signal_truths = [row for (p, _, _), els in truths.items() if point in ("all", p) for row in els.values()]
        summary = dict(point=point, input_events=len(evts), signal_e=len(signal_truths),
                       probes=len(rows), probe_events=sum(bool(r["probes"]) for r in evts))
        for s in STAGES:
            passing = [r for r in pairs if r[s]]
            pkeys = {(r["point"], r["chunk"], r["run"], r["lumi"], r["event"], r["photon_index"])
                     for r in passing}
            summary.update({s + "_electrons": sum(r[s] > 0 for r in rows), s + "_links": len(passing),
                            s + "_photons": len(pkeys), s + "_events": len({k[:-1] for k in pkeys})})
        summary.update(multi_photon_probes=sum(r["raw"] > 1 for r in rows),
                       shared_raw_links=sum(r["n_probe_within_dr"] > 1 for r in pairs),
                       shared_passing_links=sum(r["n_probe_within_dr"] > 1 and r["passed"] for r in pairs),
                       wpl_passing_links=sum(r["wpl_passed"] for r in pairs),
                       wpl_clustered_links=sum(r["wpl_clustered"] for r in pairs))
        total.append(summary)
    write_rows(args.out / "summary.csv", total)
    print(json.dumps(total, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["manifest", "electrons", "selected", "eos", "out"]:
        parser.add_argument(name, type=Path)
    main(parser.parse_args())
