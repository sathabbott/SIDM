#!/usr/bin/env python3
# --------------------------------------------------------------------------
# fit_thresholds.py the SIDM electron-ID comparison
# Match Winter22 pass counts to Fall17V2 WPL in the populated CMSSW bins.
# Run with the electron CSV and the output directory as positional arguments.
# --------------------------------------------------------------------------
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


POINTS = ("0p2", "2p0", "19p0")
ETA_EDGES = (0.800, 1.479)
LXY_EDGES = (0, 1, 5, 15, 30, 60, np.inf)  # cm
EVENT_KEY = ["point", "chunk", "run", "lumi", "event"]


def match_count(scores, target, weights=None):
    """Return a strict lower cut and its pass count, keeping stored-score ties intact."""
    values, index = np.unique(scores, return_inverse=True)
    counts = np.bincount(index, weights=weights, minlength=len(values))
    present = counts > 0
    values, counts = values[present], counts[present]
    if len(values) == 0:
        raise ValueError("No signal electrons in this MVA category")
    # Candidate pass counts run from zero to all electrons. A tie in the
    # distance from the target therefore chooses the stricter threshold.
    passes = np.r_[0, np.cumsum(counts[::-1])]
    k = np.argmin(np.abs(passes - target))
    descending = values[::-1]
    if k == 0:
        cut = descending[0]
    elif k == len(values):
        cut = np.nextafter(np.float32(descending[-1]), np.float32(-np.inf))
    else:
        cut = 0.5 * (descending[k-1] + descending[k])
        # The selection may compare a float32 column to a Python scalar.
        if np.float32(cut) >= descending[k-1]:
            cut = descending[k]
    return float(cut), int(passes[k])


def rate_summary(rows, decision):
    """Give pass/total, a Wilson counting interval and event-clustered precision."""
    n = len(rows)
    k = int(rows[decision].sum())
    counts = dict(eligible=n, passed=k, eligible_events=0, efficiency=np.nan,
                  wilson95_low=np.nan, wilson95_high=np.nan, event_cluster_se=np.nan)
    if not n:
        return counts
    p, z = k/n, 1.959963984540054
    center = (p + z*z/(2*n)) / (1 + z*z/n)
    arm = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / (1 + z*z/n)
    events = rows.groupby(EVENT_KEY)[decision].agg(["count", "sum"])
    m = len(events)
    counts.update(eligible_events=m, efficiency=p, wilson95_low=max(0,center-arm),
                  wilson95_high=min(1,center+arm))
    if m > 1:
        residuals = events["sum"] - p*events["count"]
        counts["event_cluster_se"] = np.sqrt(m/(m-1) * (residuals**2).sum())/n
    return counts


def bootstrap_thresholds(rows, repetitions=2000):
    """Resample whole eligible events within each signal point, refitting all cuts."""
    event_codes = rows.groupby(EVENT_KEY, sort=False).ngroup().to_numpy()
    event_points = rows.assign(code=event_codes).drop_duplicates("code").sort_values("code").point
    pools = [np.flatnonzero(event_points.to_numpy() == point) for point in POINTS]
    scores, passed = rows.score.to_numpy(), rows.wpl.to_numpy()
    masks = [rows.category.to_numpy() == i for i in range(3)]
    rng = np.random.default_rng(20261208)
    thresholds = np.full((repetitions, 3), np.nan)
    for draw in range(repetitions):
        sample = np.concatenate([rng.choice(pool, len(pool), replace=True) for pool in pools])
        weights = np.bincount(sample, minlength=len(event_points))[event_codes]
        for category, mask in enumerate(masks):
            if weights[mask].sum():
                target = (weights[mask]*passed[mask]).sum()
                thresholds[draw, category] = match_count(scores[mask],target,weights[mask])[0]
    return thresholds


def run(csv_path, out):
    """Fit on MiniAOD-made ntuples and measure the frozen cuts on both formats."""
    data = pd.read_csv(csv_path, float_precision="round_trip")
    assert (data.match_class == "signal").all()
    assert np.isfinite(data.lxy_cm).all() and (data.lxy_cm >= 0).all()
    assert set(data.point) == set(POINTS) and set(data["format"]) == {"reference","rebuilt"}
    assert not data.duplicated(EVENT_KEY+["format","electron_index"]).any()
    assert (data.pt > 10).all() and (abs(data.eta) < 2.4).all()
    assert np.isfinite(data[["score","etaSC"]]).all().all()
    assert data.wp80.isin([0,1]).all() and data.wp90.isin([0,1]).all()
    data["score"] = data.score.astype(np.float32).astype(np.float64)
    data["category"] = np.searchsorted(ETA_EDGES, abs(data.etaSC), side="right")
    rebuilt = data[data["format"]=="rebuilt"].copy()
    assert rebuilt.wpl.isin([0,1]).all()
    assert data.loc[data["format"]=="reference", "wpl"].isna().all()
    assert set(rebuilt.point)==set(POINTS)
    cuts = []
    fit_rows = []
    replicates = bootstrap_thresholds(rebuilt)
    for i, label in enumerate(["[0,0.800)", "[0.800,1.479)", "[1.479,infinity)"]):
        subset = rebuilt[rebuilt.category==i].copy()
        target = int(subset.wpl.sum())
        threshold, passes = match_count(subset.score, target)
        subset["tuned"] = subset.score > threshold
        assert int(subset.tuned.sum()) == passes
        lost = int(((subset.wpl==1) & ~subset.tuned).sum())
        gained = int(((subset.wpl==0) & subset.tuned).sum())
        cuts.append(threshold)
        low, high = np.nanpercentile(replicates[:,i],[16,84])
        fit_rows.append(dict(category=i, abs_etaSC=label, cut=threshold, bootstrap16=low,
                             bootstrap84=high, bootstrap_fits=np.isfinite(replicates[:,i]).sum(),
                             wpl_pass=target, tuned_pass=passes, wpl_only=lost, tuned_only=gained,
                             **rate_summary(subset,"wpl")))
    out.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(fit_rows).to_csv(out/"thresholds.csv", index=False)
    config = dict(cuts=cuts, comparison=">", category_edges_abs_etaSC=ETA_EDGES,
                  pt_min_exclusive_GeV=10, score="Electron_mvaNoIso",
                  fit_points=list(POINTS), source_sha256=hashlib.sha256(csv_path.read_bytes()).hexdigest())
    (out/"thresholds.json").write_text(json.dumps(config,indent=2)+"\n")

    # Count all candidates on which the analysis cut can act, including
    # reconstructed electrons excluded from the generator-matched tuning set.
    preselected = pd.read_csv(csv_path.with_name("preselected.csv.gz"), float_precision="round_trip")
    assert not preselected.duplicated(EVENT_KEY+["format","electron_index"]).any()
    raw_categories = np.searchsorted(ETA_EDGES, abs(preselected.etaSC), side="right")
    preselected["tuned"] = preselected.score.astype(np.float32).astype(np.float64) > np.take(cuts,raw_categories)
    candidates = []
    for fmt in ("reference","rebuilt"):
        for point in (*POINTS,"all"):
            rows = preselected[preselected["format"]==fmt]
            if point != "all":
                rows = rows[rows.point==point]
            candidates.append(dict(point=point,format=fmt,preselected=len(rows),
                                   tuned=int(rows.tuned.sum()),wp80=int(rows.wp80.sum()),
                                   wp90=int(rows.wp90.sum()),wpl=int(rows.wpl.sum()) if fmt=="rebuilt" else None))
    pd.DataFrame(candidates).to_csv(out/"all_preselected.csv",index=False)

    # Apply one frozen definition to all electrons, on both independent reads.
    data["tuned"] = data.score.to_numpy() > np.take(cuts,data.category)
    rates, lxy_rates, migrations = [], [], []
    for fmt in ("rebuilt","reference"):
        for point in (*POINTS,"all"):
            rows = data[data["format"]==fmt]
            if point != "all":
                rows = rows[rows.point==point]
            for choice in (["wpl"] if fmt=="rebuilt" else []) + ["wp80","wp90","tuned"]:
                base = dict(format=fmt,point=point,choice=choice)
                rates.append(dict(**base,**rate_summary(rows,choice)))
                for lo,hi in zip(LXY_EDGES[:-1],LXY_EDGES[1:]):
                    cell = rows[(rows.lxy_cm>=lo)&(rows.lxy_cm<hi)]
                    lxy_rates.append(dict(**base,low_cm=lo,high_cm=hi,**rate_summary(cell,choice)))
                if fmt=="rebuilt" and choice!="wpl":
                    migrations.append(dict(point=point,choice=choice,eligible=len(rows),
                        both_pass=int(((rows.wpl==1)&(rows[choice]==1)).sum()),
                        wpl_only=int(((rows.wpl==1)&(rows[choice]==0)).sum()),
                        other_only=int(((rows.wpl==0)&(rows[choice]==1)).sum())))
    for entries, name in [(rates,"efficiencies"),(lxy_rates,"efficiency_vs_lxy"),
                          (migrations,"electron_migrations")]:
        pd.DataFrame(entries).to_csv(out/(name+".csv"), index=False)

    # Lifetime dependence independent of fitting the threshold on that point.
    checks = []
    for held_out in POINTS:
        for i in range(3):
            training = rebuilt[(rebuilt.point!=held_out)&(rebuilt.category==i)]
            test = rebuilt[(rebuilt.point==held_out)&(rebuilt.category==i)]
            cut = match_count(training.score,training.wpl.sum())[0] if len(training) else np.nan
            count = int((test.score>cut).sum()) if np.isfinite(cut) else None
            checks.append(dict(held_out=held_out,category=i,cut=cut,training=len(training),
                               eligible=len(test),wpl=int(test.wpl.sum()),tuned=count))
    pd.DataFrame(checks).to_csv(out/"leave_one_point_out.csv",index=False)
    print(pd.DataFrame(fit_rows).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("csv_path",type=Path)
    parser.add_argument("output_dir",type=Path)
    args = parser.parse_args()
    run(args.csv_path,args.output_dir)
