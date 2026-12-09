#!/usr/bin/env python3
# =============================================================================
# extract_electrons.py Run 3 SIDM electron-ID study
# Extract preselected reconstructed electrons and their signal truth on CMSLPC.
# =============================================================================
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import math
from pathlib import Path

import uproot

ELECTRON = ["pt", "eta", "phi", "deltaEtaSC", "charge", "genPartIdx", "genPartFlav",
            "mvaNoIso", "mvaNoIso_WP80", "mvaNoIso_WP90"]
GEN = ["pdgId", "status", "genPartIdxMother", "vx", "vy", "eta", "phi", "pt"]
FIELDS = ("point chunk format run lumi event electron_index pt eta phi etaSC lxy_cm score "
          "wp80 wp90 wpl gen_index dark_index gen_flav match_class gen_dr charge_ok "
          "geo_gen geo_dark geo_dr geo_lxy_cm geo_candidates").split()


def dark_parent(index, gen):
    """Return (direct electron daughter index, PDG 32 parent) for a signal electron."""
    ids = gen["pdgId"]
    if index < 0 or abs(ids[index]) != 11:
        return None
    seen = set()
    while index not in seen:
        seen.add(index)
        mother = gen["genPartIdxMother"][index]
        if mother < 0:
            return None
        if ids[mother] == 32:
            return index, mother
        if ids[mother] != ids[index]:
            return None
        index = mother
    raise ValueError("Cycle in the generator electron ancestry")


def displacement(gen, daughter, dark):
    """Return transverse flight distance from the parent's production to its decay in cm."""
    x = gen["vx"][daughter] - gen["vx"][dark]
    y = gen["vy"][daughter] - gen["vy"][dark]
    value = math.hypot(x, y)
    if not math.isfinite(value):
        raise ValueError("Nonfinite dark-photon vertex")
    return value


def extract(file_pair):
    """Read matched Events trees, verify the event keys, and classify every eligible electron."""
    rows, audits = [], []
    event_sets = []
    for fmt in ("reference", "rebuilt"):
        efields = ELECTRON if fmt == "reference" else ELECTRON + ["mvaFall17V2noIso_WPL"]
        fields = ["run", "luminosityBlock", "event"] + ["Electron_" + f for f in efields] + ["GenPart_" + f for f in GEN]
        with uproot.open(file_pair[fmt]) as source:
            data = source["Events"].arrays(fields, library="ak").to_list()
        assert len(data) == int(file_pair["events"]), (fmt, file_pair, len(data))
        events = {(ev["run"], ev["luminosityBlock"], ev["event"]) for ev in data}
        assert len(events) == len(data), (file_pair, fmt, "duplicate event key in chunk")
        event_sets.append(events)
        counts = Counter(events=len(data))
        for ev in data:
            el = {f: ev["Electron_" + f] for f in efields}
            gen = {f: ev["GenPart_" + f] for f in GEN}
            counts["all_reco"] += len(el["pt"])
            signal = {}
            for i, (pdg, status) in enumerate(zip(gen["pdgId"], gen["status"])):
                if abs(pdg) == 11 and status == 1:
                    parent = dark_parent(i, gen)
                    if parent:
                        signal[i] = parent
            counts["gen_status1_signal_e"] += len(signal)
            used = set()
            for i, (pt, eta, phi) in enumerate(zip(el["pt"], el["eta"], el["phi"])):
                if not (pt > 10 and abs(eta) < 2.4) or (-0.1 <= eta <= 1.4 and 0.4 <= phi <= 0.8):
                    continue
                counts["preselected"] += 1
                g = el["genPartIdx"][i]
                flav = el["genPartFlav"][i]
                charge = el["charge"][i]
                parent = dark_parent(g, gen)
                # Independent diagnostic. Do not add geometric candidates to the stored-link denominator.
                def delta_r(j):
                    return math.hypot(eta - gen["eta"][j], math.remainder(phi - gen["phi"][j], 2 * math.pi))
                near = sorted((delta_r(j), j) for j in signal if charge * gen["pdgId"][j] < 0 and delta_r(j) < 0.3)
                row = dict(point=file_pair["point"], chunk=file_pair["chunk"], format=fmt, run=ev["run"],
                           lumi=ev["luminosityBlock"], event=ev["event"], electron_index=i, pt=pt,
                           eta=eta, phi=phi, etaSC=eta + el["deltaEtaSC"][i], score=el["mvaNoIso"][i],
                           wp80=int(el["mvaNoIso_WP80"][i]), wp90=int(el["mvaNoIso_WP90"][i]),
                           wpl=int(el["mvaFall17V2noIso_WPL"][i]) if fmt == "rebuilt" else "",
                           gen_index=g, gen_flav=flav, geo_candidates=len(near))
                if near:
                    dr, j = near[0]
                    row.update(geo_gen=j, geo_dark=signal[j][1], geo_dr=dr, geo_lxy_cm=displacement(gen, *signal[j]))
                    counts["geometric_candidate"] += 1
                    if len(near) > 1:
                        counts["geometric_multiple"] += 1
                if parent:
                    daughter, dark = parent
                    row.update(match_class="signal", dark_index=dark, lxy_cm=displacement(gen, daughter, dark),
                               gen_dr=delta_r(g), charge_ok=int(charge * gen["pdgId"][g] < 0))
                    counts["stored_signal"] += 1
                    counts["stored_via_copy"] += int(g != daughter)
                    counts["stored_charge_disagrees"] += int(row["charge_ok"] == 0)
                    counts["stored_also_geometric"] += bool(near)
                    counts["stored_repeat_daughter"] += int(daughter in used)
                    used.add(daughter)
                elif g < 0:
                    row["match_class"] = "no_link"
                elif abs(gen["pdgId"][g]) == 11:
                    row["match_class"] = "other_electron"
                else:
                    row["match_class"] = "other_particle"
                if not parent:
                    counts[row["match_class"]] += 1
                    counts["only_geometric_candidate"] += bool(near)
                rows.append(row)
        audits.append(dict(point=file_pair["point"], chunk=file_pair["chunk"], format=fmt, **counts))
    assert event_sets[0] == event_sets[1], (file_pair, "Different event keys across formats")
    print(file_pair["chunk"], "verified", [a.get("stored_signal", 0) for a in audits], flush=True)
    return rows, audits


def write(path, fields, rows):
    """Write an audit or electron table with missing observations represented by empty cells."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("manifest", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    with args.manifest.open() as source:
        file_pairs = list(csv.DictReader(source))
    print(f"Reading {len(file_pairs)} pairs with {args.workers} workers", flush=True)
    all_rows, audit = [], []
    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        for chunk_rows, chunk_audit in workers.map(extract, file_pairs):
            all_rows.extend(chunk_rows)
            audit.extend(chunk_audit)
    fields = sorted(set().union(*(r.keys() for r in audit)) - {"point", "chunk", "format"})
    write(args.outdir / "coverage.csv", ["point", "chunk", "format"] + fields, audit)
    write(args.outdir / "preselected.csv.gz", FIELDS, all_rows)
    write(args.outdir / "electrons.csv.gz", FIELDS, (r for r in all_rows if r["match_class"] == "signal"))
