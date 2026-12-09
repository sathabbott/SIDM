#!/usr/bin/env python3
# --------------------------------------------------------------------------
# check_selected_probes.py | Join stored electron/photon links to the two runs.
# Record region-A membership and the selected electromagnetic jet composition.
# --------------------------------------------------------------------------
from collections import Counter
import argparse
import csv
import gzip
from pathlib import Path

EVENT = ["point","chunk","run","lumi","event"]
PAIR = [*EVENT,"electron_index","photon_index"]


def rows(path):
    """Read a plain or compressed CSV with identifiers preserved as strings."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return list(csv.DictReader(f))


def key(row, fields):
    return tuple(row[k] for k in fields)


def compare(study, previous):
    """Join by sample/chunk/event and original electron and photon indices."""
    links={key(r,PAIR):r for r in rows(study/"raw-photon-links.csv")}
    assoc=rows(study/"membership"/"associations.csv")
    for fmt in ("reference","rebuilt"):
        matches={key(r,PAIR):r for r in assoc if r["format"]==fmt}
        assert matches.keys()==links.keys()
        assert all(abs(float(matches[k]["dr"])-float(links[k]["dr"]))<1e-12 for k in links)
    jets = rows(study/"composition"/"results"/"composition_event_ids.csv")
    region_a = {(key(r,EVENT),r["choice"]):r["composition"] for r in jets if r["format"]=="rebuilt"}
    candidates = rows(previous/"electrons"/"electrons.csv.gz")
    probes = {key(r,[*EVENT,"electron_index"]):r for r in candidates
              if (r["format"],r["wpl"],r["wp90"])==("rebuilt","1","0")}
    counts=Counter()
    with (study/"probe_events_region_A.csv").open("w",newline="") as f:
        table=csv.writer(f)
        table.writerow([*EVENT,"electron_index","wpl_em_jet","wp90_em_jet","wp90_em_photons",
                        "wp90_em_photons_with_reciprocal_link"])
        for ekey in sorted(probes):
            wpl=region_a.get((ekey[:-1],"Fall17V2_WPL"),"outside_A")
            wp90=region_a.get((ekey[:-1],"Winter22_WP90"),"outside_A")
            if wpl==wp90=="outside_A":
                continue
            accepted=[k for k,r in matches.items() if k[:-1]==ekey and r["region_a_em"]=="1"]
            linked=[k for k in accepted if links[k]["photon_links_electron"]==links[k]["electron_links_photon"]=="1"]
            table.writerow([*ekey,wpl,wp90,len(accepted),len(linked)])
            counts[wpl,wp90,len(accepted)] += 1
    print("Region-A electron probes by WPL jet, WP90 jet, and nearby WP90 A photons",dict(counts))


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("study",type=Path)
    p.add_argument("previous",type=Path)
    args=p.parse_args()
    compare(args.study,args.previous)
