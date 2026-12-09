#!/usr/bin/env python3
# =============================================================================
# collect_objects.py
# Aggregate the verified chunk tables and preserve every discordant track.
# =============================================================================
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path


def precision(counts):
    """Estimate the track agreement's standard error allowing within-event correlation."""
    n = counts["eligible"]
    k = counts["ref_kept_new_removed"] + counts["ref_removed_new_kept"]
    frac = k/n if n else None
    m = counts["eligible_events"]
    out = dict(agreement=None if n==0 else 1-frac, discordant_tracks=k,
               agreement_cluster_se=None, event_incidence=None, event_wilson95_low=None,
               event_wilson95_high=None)
    if m > 1:
        score2 = counts["sum_k2"] - 2*frac*counts["sum_nk"] + frac**2*counts["sum_n2"]
        out["agreement_cluster_se"] = math.sqrt(max(0.,m/(m-1)*score2))/n
    if m:
        p = counts["discordant_events"]/m
        z = 1.959963984540054
        center = (p+z*z/(2*m))/(1+z*z/m)
        half = z*math.sqrt(p*(1-p)/m+z*z/(4*m*m))/(1+z*z/m)
        out.update(event_incidence=p,event_wilson95_low=max(0.,center-half),event_wilson95_high=min(1.,center+half))
    return out


def summarize(group, counts,kind):
    """Attach the precision and threshold only where its frozen denominator applies."""
    lowstat = counts["eligible"]<=500 if kind=="lxy" else counts["eligible"]==0
    threshold = 0.98 if kind=="lxy" else 0.99
    values = precision(counts)
    verdict = ("not_evaluated" if lowstat or group.get("bin_index")==-1 else
               ("met" if values["agreement"]>=threshold else "not_met"))
    if kind=="supplementary" or group.get("sample")=="all":
        verdict="diagnostic"
    if "kept_near_reference" in counts:
        old,new = counts["kept_near_reference"],counts["kept_near_rebuilt"]
        values.update(kept_near_ratio=(new/old if old else None),
                      kept_near_test=("not_evaluated" if old<100 else ("met" if new/old<=1.10 else "not_met")))
    if "duplicate" in counts:
        for cls, success in (("duplicate","duplicate_removed"),("distinct","distinct_kept")):
            n = counts[cls]
            ratio = (counts[success+"_rebuilt"]-counts[success+"_reference"])/n if n else None
            values[success+"_delta_fraction"] = ratio
            values[success+"_threshold"] = ("not_evaluated" if not n or (kind=="lxy" and n<=500) else
                                           ("met" if ratio>=-0.01 else "not_met"))
    return dict(**group,**counts,**values,agreement_threshold=verdict)


def angle_source(pair):
    """Swap the two endpoints of an observed physical crossing and test the stored threshold."""
    ref,new = pair["reference"],pair["rebuilt"]
    if ref["direction_missing"] or new["direction_missing"]:
        return dict(angle_source="missing_direction")
    def separation(dsa,pf):
        eta1,phi1=dsa["dsa_outer"]
        eta2,phi2=pf["pf_outer"]
        return math.hypot(eta1-eta2,math.remainder(phi1-phi2,2*math.pi))
    before,after = ref["outer_deltaR"]<=0.1,new["outer_deltaR"]<=0.1
    assert (separation(ref,ref)<=0.1)==before and (separation(new,new)<=0.1)==after
    if before==after:
        return dict(angle_source="same_side")
    new_pf,new_dsa=separation(ref,new),separation(new,ref)
    pf_cross=(new_pf<=0.1)==after
    dsa_cross=(new_dsa<=0.1)==after
    if pf_cross and dsa_cross:
        source="either_endpoint_sufficient"
    elif pf_cross:
        source="PF_direction"
    elif dsa_cross:
        source="DSA_direction"
    else:
        source="both_endpoints_required"
    return dict(angle_source=source,ref_dsa_rebuilt_pf_deltaR=new_pf,rebuilt_dsa_ref_pf_deltaR=new_dsa)


def save_csv(path, rows):
    """Write all columns including columns present only in particular control tables."""
    with path.open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("manifest",type=Path)
    p.add_argument("objects",type=Path)
    p.add_argument("--pairs",type=int,required=True)
    p.add_argument("--events",type=int,required=True)
    args=p.parse_args()
    manifest=list(csv.DictReader(args.manifest.open()))
    assert len(manifest)==args.pairs and sum(int(r["expected"]) for r in manifest)==args.events
    all_flips, chunk_rows, point_bins, point_rows = [], [], [], []
    counters, bins = defaultdict(Counter), defaultdict(Counter)
    seen=set()
    for chunk in manifest:
        tag=chunk["tag"]
        assert tag not in seen
        seen.add(tag)
        data=json.loads((args.objects/"chunks"/(tag+".json")).read_text())
        summary=data["summary"]
        for name in chunk:
            assert chunk[name]==summary[name]
        sample=chunk["sample"]
        for conv in ("analysis","frozen_noveto","soft_near_analysis","near_outer_boundary_analysis"):
            counts=summary[conv]
            kind="supplementary" if conv.endswith("_analysis") else "point"
            for group in (sample,"all"):
                counters[group,conv].update(counts)
            chunk_rows.append(summarize(dict(tag=tag,sample=sample,chunk=chunk["chunk"],convention=conv,
                           unique_common_events=summary["unique_common_events"],aligned_dsa=summary["aligned_dsa"],
                           aligned_pf=summary["aligned_pf"]),counts,kind))
        for b in data["lxy"]:
            conv,ib,lo,hi=[b[k] for k in ("convention","bin_index","low_cm","high_cm")]
            for group in (sample,"all"):
                bins[group,conv,ib,lo,hi].update({k:v for k,v in b.items() if
                                                 k not in ("convention","bin_index","low_cm","high_cm")})
        all_flips.extend(data["discordant"])
    for (sample,conv),counts in sorted(counters.items()):
        kind="supplementary" if conv.endswith("_analysis") else "point"
        point_rows.append(summarize(dict(sample=sample,convention=conv),counts,kind))
    for (sample,conv,ib,lo,hi),counts in sorted(bins.items()):
        point_bins.append(summarize(dict(sample=sample,convention=conv,bin_index=ib,low_cm=lo,high_cm=hi),counts,"lxy"))
    joined={(r["tag"],r["run"],r["luminosityBlock"],r["event"],r["dsa_index"]) for r in all_flips}
    assert len(joined)==len(all_flips)
    assert len(joined)==next(r["discordant_tracks"] for r in point_rows if r["sample"]=="all" and r["convention"]=="analysis")
    save_csv(args.objects/"chunks.csv",chunk_rows)
    save_csv(args.objects/"points.csv",point_rows)
    save_csv(args.objects/"lxy.csv",point_bins)
    # Flat view of every PF partner responsible for removal, retaining event and DSA identity.
    decisive_rows=[]
    for r in all_flips:
        for pair in r["partners"]:
            if pair["pf_index"] not in r["decisive_pf_indices"]:
                continue
            trace={k:r[k] for k in ("tag","sample","chunk","run","luminosityBlock","event","dsa_index",
                                    "classification","keep_reference","keep_rebuilt")}
            trace["dsa_pt_GeV"]=r["pt_GeV"]
            trace["pf_index"]=pair["pf_index"]
            pair.update(angle_source(pair))
            trace.update({k:v for k,v in pair.items() if k not in ("pf_index","reference","rebuilt")})
            for side in ("reference","rebuilt"):
                for k in ("pt_GeV","slot","shared","nSegments","outer_deltaR","direction_missing","removes"):
                    trace[f"{side}_{k}"]=pair[side][k]
            decisive_rows.append(trace)
    save_csv(args.objects/"decisive_partners.csv",decisive_rows)
    with (args.objects/"discordant.jsonl").open("w") as f:
        for r in all_flips:
            print(json.dumps(r,allow_nan=False),file=f)
    print(f"{len(seen)} chunks, {len(joined)} discordant DSA rows")
    print(Counter(r["classification"] for r in all_flips))


if __name__=="__main__":
    main()
