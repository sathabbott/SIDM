#!/usr/bin/env python3
# --------------------------------------------------------------------------
# check_photon_links.py | Inspect stored NanoAOD electron/photon cross-links.
# Compare them to geometric neighbors before the WP90 lepton-jet selection.
# --------------------------------------------------------------------------
import argparse
from collections import defaultdict
import csv
import gzip
import math
import uproot


def run(manifest, electrons, output):
    """Read stored photon associations for preselected WPL-pass, WP90-fail signal electrons."""
    targets = defaultdict(lambda: defaultdict(list))
    with gzip.open(electrons, "rt") as f:
        for row in csv.DictReader(f):
            if (row["format"],row["wpl"],row["wp90"]) == ("rebuilt","1","0"):
                event_key = tuple(int(row[k]) for k in ("run","lumi","event"))
                targets[row["point"],row["chunk"]][event_key].append(row)
    columns = ["run","luminosityBlock","event","Electron_eta","Electron_phi",
               "Electron_photonIdx","Photon_eta","Photon_phi","Photon_electronIdx"]
    fields = ["point","chunk","run","lumi","event","electron_index","photon_index",
              "dr","electron_photonIdx","photon_electronIdx","electron_links_photon","photon_links_electron"]
    seen = set()
    pairs = []
    with open(manifest) as f:
        for chunk in csv.DictReader(f):
            file_key = chunk["point"],chunk["chunk"]
            if not targets[file_key]:
                continue
            with uproot.open(chunk["rebuilt"]) as sample:
                data = sample["Events"].arrays(columns,library="ak").to_list()
            for event in data:
                key = tuple(event[k] for k in columns[:3])
                for electron in targets[file_key].get(key,[]):
                    i = int(electron["electron_index"])
                    unique_key = (*file_key,*key,i)
                    assert unique_key not in seen
                    seen.add(unique_key)
                    eta,phi = event["Electron_eta"][i],event["Electron_phi"][i]
                    assert (eta,phi) == (float(electron["eta"]),float(electron["phi"]))
                    stored = event["Electron_photonIdx"][i]
                    for j,(pe,pp) in enumerate(zip(event["Photon_eta"],event["Photon_phi"])):
                        dr=math.hypot(eta-pe,math.remainder(phi-pp,2*math.pi))
                        if dr < 0.025:
                            back = event["Photon_electronIdx"][j]
                            pairs.append((*unique_key,j,dr,stored,back,int(stored==j),int(back==i)))
    assert len(seen)==sum(len(rows) for events in targets.values() for rows in events.values())
    with open(output,"w",newline="") as f:
        w=csv.writer(f); w.writerow(fields); w.writerows(sorted(pairs))
    print("WPL-pass WP90-fail signal electrons checked",len(seen),
          "geometric electron/photon pairs",len(pairs))


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    for arg in ("manifest","electrons","output"):
        p.add_argument(arg)
    args=p.parse_args()
    run(args.manifest,args.electrons,args.output)
