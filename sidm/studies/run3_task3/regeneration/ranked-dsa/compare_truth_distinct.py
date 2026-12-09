#!/usr/bin/env python3
# =============================================================================
# compare_objects.py
# Compare the two ntuples made from each simulated chunk and trace each DSA
# decision through its original PF indices, segment fractions and directions.
# =============================================================================
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import Counter

import awkward as ak
import numpy as np
import uproot
import yaml
import sidm
from sidm.definitions.cuts import obj_cut_defs
from sidm.tools.utilities import delta_phi, dR_outer

# Read the committed reference implementation from the pinned checkout.
frozen_study = os.environ.get("FROZEN_STUDY")
if not frozen_study:
    raise RuntimeError("Set FROZEN_STUDY to the pinned maker study directory")
sys.path.insert(0, str(Path(frozen_study) / "frozen_test/tools"))
# These modules are provided by the pinned maker checkout at runtime.
import g_vs_ref as frozen  # pylint: disable=import-error
from truth_g3d import LXY  # pylint: disable=import-error
from truth_distinct_metrics import measure

SIDM = Path(sidm.__file__).resolve().parent
MENU = yaml.safe_load((SIDM / "configs/selections.yaml").read_text())
CUTS = {k: MENU["base"]["obj_cuts"][k] for k in ("dsaMuons", "muons")}
assert all(MENU[c]["obj_cuts"][k] == CUTS[k] for c in ("2mu2e", "4mu") for k in CUTS)
ROUTES = ("reference", "rebuilt")
DSA = ["pt", "eta", "phi", "displacedID", "outerEta", "outerPhi", "nSegments"]
PF = ["pt", "eta", "phi", "looseId", "trkNumDTHits", "trkNumCSCHits", "outerEta", "outerPhi"]
IDS = ["run", "luminosityBlock", "event"]


def evaluate(a):
    """Apply the analysis predicates to all original DSA rows and matching PF slots."""
    dsa = ak.zip({name: a["DSAMuon_" + name] for name in DSA})
    pf = ak.zip({name: a["Muon_" + name] for name in PF})
    good = ak.ones_like(pf.pt, dtype=bool)
    for cut in CUTS["muons"]:
        good = good & obj_cut_defs["muons"][cut]({}, pf)
    pf = ak.with_field(pf, good, "good")
    pf = ak.with_field(pf, ak.local_index(pf.pt), "pf_index")
    padded = ak.pad_none(pf, 1, axis=1)
    candidates = []
    for slot in range(1, 6):
        idx = ak.values_astype(a[f"DSAMuon_muonMatch{slot}idx"], np.int64)
        assert ak.all((idx < ak.num(pf)) | (idx < 0))
        partner = padded[ak.mask(idx, idx >= 0)]
        partner = ak.with_field(partner, a[f"DSAMuon_muonMatch{slot}"], "numMatch")
        partner = ak.with_field(partner, ak.full_like(idx, slot), "slot")
        candidates.append(partner[:, :, None])
    matches = ak.drop_none(ak.from_regular(ak.concatenate(candidates, axis=2), axis=2), axis=2)
    good_matches = matches[matches.good]
    dsa = ak.with_field(dsa, good_matches, "good_matched_muons")
    eligible = ak.ones_like(dsa.pt, dtype=bool)
    for cut in CUTS["dsaMuons"]:
        if cut != "all":
            eligible = eligible & obj_cut_defs["dsaMuons"][cut]({}, dsa)
    keep = obj_cut_defs["dsaMuons"]["all"]({}, dsa)
    return dsa, pf, matches, eligible, keep


def counter(mask, kr, kn):
    """Count both directions of disagreement and agreement on the supplied rows."""
    n = lambda x: int(ak.sum(x & mask))
    per_event = ak.sum(mask,axis=1)
    flips = ak.sum(mask & (kr != kn),axis=1)
    return dict(sum_n2=int(ak.sum(per_event**2)),sum_k2=int(ak.sum(flips**2)),sum_nk=int(ak.sum(per_event*flips)),
                eligible=int(ak.sum(mask)), both_kept=n(kr & kn), both_removed=n(~kr & ~kn),
                ref_kept_new_removed=n(kr & ~kn), ref_removed_new_kept=n(~kr & kn),
                eligible_events=int(ak.sum(ak.any(mask, axis=1))),
                discordant_events=int(ak.sum(ak.any(mask & (kr != kn), axis=1))))


def truth_matches(extra, a, good_pf):
    """Match DSA and PF rows to the nearest same-charge status-1 gen muon within 0.3."""
    gen = ak.zip({k: extra["GenPart_" + k] for k in ("pdgId","status","eta","phi","vx","vy")})
    gen = ak.with_field(gen, ak.local_index(gen.pdgId), "idx")
    gen = gen[(abs(gen.pdgId) == 13) & (gen.status == 1)]
    def matched(collection):
        reco = ak.zip(dict(eta=a[collection+"_eta"],phi=a[collection+"_phi"],
                           charge=extra[collection+"_charge"]))
        pairs = ak.cartesian(dict(d=reco,g=gen),nested=True)
        dr = np.hypot(pairs.d.eta-pairs.g.eta, frozen.dphi(pairs.d.phi,pairs.g.phi))
        dr = ak.where(pairs.d.charge == -np.sign(pairs.g.pdgId),dr,np.inf)
        best = ak.argmin(dr, axis=2, keepdims=True)
        return ak.mask(ak.firsts(pairs.g[best],axis=2),ak.fill_none(ak.min(dr,axis=2)<0.3,False))
    dsa, pf = matched("DSAMuon"),matched("Muon")
    lxy = ak.fill_none(np.hypot(dsa.vx,dsa.vy),-1)
    good_nv = ((a.Muon_looseId>0) & (a.Muon_pt>5) & (abs(a.Muon_eta)<2.4)
               & (a.Muon_trkNumDTHits + a.Muon_trkNumCSCHits > 3))
    duplicate = {}
    for convention,quality in (("analysis",good_pf),("frozen_noveto",good_nv)):
        pair=ak.cartesian(dict(d=ak.fill_none(dsa.idx,-1), p=ak.fill_none(pf.idx[quality],-2)),nested=True)
        duplicate[convention] = ak.any(pair.d==pair.p,axis=2)
    return lxy, duplicate


def truth_counts(mask,lxy,duplicates,kr,kn):
    """Count each route's removals of truth duplicates and retentions of distinct tracks."""
    dup = mask & duplicates & (lxy>=0)
    distinct = mask & ~duplicates & (lxy>=0)
    return dict(duplicate=int(ak.sum(dup)),distinct=int(ak.sum(distinct)),
                duplicate_removed_reference=int(ak.sum(dup & ~kr)),
                duplicate_removed_rebuilt=int(ak.sum(dup & ~kn)),
                distinct_kept_reference=int(ak.sum(distinct & kr)),
                distinct_kept_rebuilt=int(ak.sum(distinct & kn)))


def pair_removes(shared, total, dr, good):
    """Single-partner complement of the actual keep predicate, including zero segments."""
    if not good or shared is None or shared < 1:
        return False
    fraction = shared / total if total else math.inf
    return fraction >= 1 or (fraction >= 0.34 and dr is not None and dr <= 0.1)


def trace(rows, pfs, matched, keep):
    """Trace the whole any-partner decision and swap angles at fixed slot information."""
    dictionaries = []
    for slots in matched:
        # Each stored PF identity appears at most once across the five slots.
        by_index = {int(p.pf_index): p for p in slots}
        assert len(by_index) == len(slots)
        dictionaries.append(by_index)
    partners = []
    for idx in sorted(set(dictionaries[0]) | set(dictionaries[1])):
        out = {"pf_index": idx}
        for k, route in enumerate(ROUTES):
            pf = pfs[k][idx]
            candidate = dictionaries[k].get(idx)
            seg = int(candidate.numMatch) if candidate is not None else None
            nseg = int(rows[k].nSegments)
            distance = float(dR_outer(rows[k], pfs[k][idx:idx+1])[0])
            if not math.isfinite(distance):
                distance = None
            missing = any((float(o.outerEta), float(o.outerPhi)) in [(-999., -999.), (-5., -5.)]
                          or not (math.isfinite(float(o.outerEta)) and abs(float(o.outerPhi)) <= math.pi+1e-6)
                          for o in (rows[k],pf))
            good = bool(pf.good)
            out[route] = dict(slot=int(candidate.slot) if candidate is not None else None,
                              eligible_pf=good, direction_missing=missing, shared=seg, nSegments=nseg,
                              pt_GeV=float(pf.pt), outer_deltaR=distance,
                              dsa_outer=[float(rows[k].outerEta), float(rows[k].outerPhi)],
                              pf_outer=[float(pf.outerEta), float(pf.outerPhi)],
                              momentum_deltaR=math.hypot(float(rows[k].eta-pf.eta),
                                                         float(delta_phi(rows[k].phi, pf.phi))),
                              removes=pair_removes(seg,nseg,distance,good))
        partners.append(out)

    def keep_with(segment_route, angle_route):
        for p in partners:
            s, a = p[segment_route], p[angle_route]
            if pair_removes(s["shared"],s["nSegments"],a["outer_deltaR"],s["eligible_pf"]):
                return False
        return True

    kr, kn = keep
    assert keep_with("reference","reference") == kr and keep_with("rebuilt","rebuilt") == kn
    rs_na = keep_with("reference","rebuilt")
    ns_ra = keep_with("rebuilt","reference")
    decisive = [p for p in partners if p["reference"]["removes"] or p["rebuilt"]["removes"]]
    changed_association = any((p["reference"]["slot"] is None) != (p["rebuilt"]["slot"] is None)
                              for p in decisive)
    if changed_association:
        category = "changed_association"
    elif rs_na == kn and ns_ra == kr:
        category = "angular_only"
    elif ns_ra == kn and rs_na == kr:
        category = "segment_only"
    else:
        category = "mixed_either_sufficient" if rs_na == kn else "mixed_both_required"
    flags = dict(changed_association=changed_association, decisive_pf_indices=[p["pf_index"] for p in decisive],
                 multiple_eligible_partners=sum(any(p[s]["slot"] is not None and p[s]["eligible_pf"]
                                                     for s in ROUTES) for p in partners)>1,
                 decisive_direction_missing=any(p[s]["direction_missing"] for p in decisive for s in ROUTES),
                 decisive_shared_or_total_changed=any((p["reference"]["shared"],p["reference"]["nSegments"]) !=
                                  (p["rebuilt"]["shared"],p["rebuilt"]["nSegments"]) for p in decisive),
                 decisive_physical_crossing=any(all(not p[s]["direction_missing"] and p[s]["outer_deltaR"] is not None for s in ROUTES) and
                                  ((p["reference"]["outer_deltaR"]<=0.1) != (p["rebuilt"]["outer_deltaR"]<=0.1))
                                  for p in decisive),
                 keep_reference_segments_rebuilt_angles=rs_na, keep_rebuilt_segments_reference_angles=ns_ra)
    return category, flags, partners


def read_side(path, reference):
    """Read slim branches only, verifying the affected central segment storage before repair."""
    names = ["DSAMuon_charge","Muon_charge"]
    if reference:
        names += ["DSAMuon_nSegments","DSAMuon_nDTSegments","DSAMuon_nCSCSegments",
                  *["GenPart_"+k for k in ("pdgId","status","eta","phi","vx","vy")]]
    with uproot.open(path) as f:
        extra = f["Events"].arrays(names)
    if reference:
        assert ak.all(extra.DSAMuon_nSegments == 2*extra.DSAMuon_nDTSegments)
        assert ak.all(extra.DSAMuon_nCSCSegments == extra.DSAMuon_nDTSegments)
    return frozen.load([str(path)],nseg_ceil6=reference), extra


def compare(row, paths):
    """Join the files, compare reference and rebuilt cuts, and explain all selected flips."""
    arrays, extras = [], []
    for path, ref in zip(paths,(True,False)):
        a,x = read_side(path, ref)
        arrays.append(a)
        extras.append(x)
    keys = [frozen.keyrec(a) for a in arrays]
    assert all(len(k) == len(np.unique(k)) == int(row["expected"]) for k in keys)
    common, ir, inn = np.intersect1d(*keys, return_indices=True)
    assert len(common) == len(keys[0]) == len(keys[1])
    ref,new = [a[order] for a,order in zip(arrays,(ir,inn))]
    xr,xn = [a[order] for a,order in zip(extras,(ir,inn))]
    for name in ("DSAMuon","Muon"):
        assert ak.all(ak.num(ref[name+"_pt"])==ak.num(new[name+"_pt"])), name
        assert ak.all(xr[name+"_charge"]==xn[name+"_charge"]), name
        for field in ("pt","eta","phi"):
            assert ak.all(ref[name+"_"+field]==new[name+"_"+field]), (name,field)
    dsa, pf, matches, eligible, keeps = zip(*(evaluate(a) for a in (ref,new)))
    assert ak.all(eligible[0] == eligible[1]) and ak.all(pf[0].good == pf[1].good)
    lxy,duplicate = truth_matches(xr,ref,pf[0].good)
    frozen_decisions = [frozen.decide(a) for a in (ref,new)]
    for k,fd in enumerate(frozen_decisions):
        assert ak.all(eligible[k] == (fd["sel"] & ~fd["reg"]))
        assert ak.all(keeps[k] == fd["keep_v"])

    summary = {**row, "unique_common_events":len(common),
               "aligned_dsa":int(ak.sum(ak.num(ref.DSAMuon_pt))), "aligned_pf":int(ak.sum(ak.num(ref.Muon_pt)))}
    bins = []
    truth_distinct = {}
    for convention,mask,kr,kn,near in [
            ("analysis",eligible[0],*keeps,"near_v"),
            ("frozen_noveto",frozen_decisions[0]["sel"],*(f["keep_nv"] for f in frozen_decisions),"near_nv")]:
        assert ak.all(frozen_decisions[0][near] == frozen_decisions[1][near])
        summary[convention] = {**counter(mask,kr,kn),**truth_counts(mask,lxy,duplicate[convention],kr,kn)}
        distinct = mask & (lxy >= 0) & ~duplicate[convention]
        truth_distinct[convention] = measure(distinct, kr, kn, common, IDS)
        summary[convention]["kept_near_reference"] = int(ak.sum(mask & kr & frozen_decisions[0][near]))
        summary[convention]["kept_near_rebuilt"] = int(ak.sum(mask & kn & frozen_decisions[1][near]))
        for i,(low,high) in enumerate([(-1,0),*zip(LXY,LXY[1:])]):
            subset = mask & (lxy>=low) & (lxy<high)
            bins.append(dict(convention=convention,bin_index=i-1,low_cm=low,high_cm=high,**counter(subset,kr,kn),
                             **truth_counts(subset,lxy,duplicate[convention],kr,kn)))
        assert sum(b["eligible"] for b in bins if b["convention"]==convention) == int(ak.sum(mask))
    # Diagnostic soft-PF bin, defined here. The nearest-neighbor cone is frozen G3f.
    near_pairs = ak.cartesian(dict(d=dsa[0][["pt","eta","phi"]],p=pf[0][pf[0].good]),nested=True)
    vertex_dr = np.hypot(near_pairs.d.eta-near_pairs.p.eta,delta_phi(near_pairs.d.phi,near_pairs.p.phi))
    soft_near = ak.any((near_pairs.p.pt < 10) & (vertex_dr < 0.4),axis=2)
    summary["soft_near_analysis"] = counter(eligible[0] & soft_near,*keeps)
    near_boundary = ak.zeros_like(eligible[0])
    for ds,matched in zip(dsa,matches):
        distances = dR_outer(ds[:,:,None],matched)
        near_boundary = near_boundary | ak.any(matched.good & (matched.numMatch>=1)
                              & (distances>=0.08) & (distances<=0.12),axis=2)
    summary["near_outer_boundary_analysis"] = counter(eligible[0] & near_boundary,*keeps)
    discordance = eligible[0] & (keeps[0] != keeps[1])
    records = []
    for i in np.flatnonzero(ak.to_numpy(ak.any(discordance,axis=1))):
        for j in np.flatnonzero(ak.to_numpy(discordance[i])):
            rows = [obj[i,j] for obj in dsa]
            keep = [bool(k[i,j]) for k in keeps]
            why,flags,partners = trace(rows,[coll[i] for coll in pf],[m[i,j] for m in matches],keep)
            records.append(dict(**{k:row[k] for k in ("tag","sample","chunk")},**dict(zip(IDS,map(int,common[i]))),
                           dsa_index=int(j),pt_GeV=float(rows[0].pt),eta=float(rows[0].eta),phi=float(rows[0].phi),
                           gen_lxy_cm=float(lxy[i,j]) if lxy[i,j]>=0 else None,
                           truth_class=("unmatched" if lxy[i,j]<0 else ("duplicate" if duplicate["analysis"][i,j] else "distinct")),
                           keep_reference=keep[0],keep_rebuilt=keep[1],classification=why,partners=partners,**flags))
    assert len(records) == int(ak.sum(discordance))
    return dict(summary=summary,lxy=bins,discordant=records,truth_distinct=truth_distinct)


def main():
    """Process the requested manifest rows, writing one complete JSON per chunk."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("tags",nargs="*")
    args = p.parse_args()
    rows = list(csv.DictReader(args.manifest.open()))
    assert len(set(r["tag"] for r in rows)) == len(rows)
    if args.tags:
        rows = [r for r in rows if r["tag"] in args.tags]
        assert len(rows)==len(set(args.tags))
    args.output.mkdir(exist_ok=True,parents=True)
    for row in rows:
        target = args.output/(row["tag"]+".json")
        if target.exists():
            continue
        print("Comparing",row["tag"],flush=True)
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for side in ROUTES:
                path = row[side]
                if path.startswith("root://"):
                    filename = Path(tmp)/(side+".root")
                    subprocess.run(["xrdcp","--silent",path,str(filename)],check=True)
                    path = filename
                paths.append(path)
            results = compare(row,paths)
        temp = target.with_suffix(".tmp")
        temp.write_text(json.dumps(results,allow_nan=False)+"\n")
        temp.replace(target)
        print("Verified",row["tag"],results["summary"]["analysis"],flush=True)


if __name__=="__main__":
    main()
