# -----------------------------------------------------------------------------
# collect.py
# Verify the cutflow replay and calculate its finite-MC statistical uncertainties.
# -----------------------------------------------------------------------------
import argparse
from collections import Counter
import csv
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path

import awkward as ak
from coffea.util import load
from sidm.studies.run3_task3.paired.collect import coverage_groups, event_id
from sidm.tools.utilities import get_lumixs_weight

VARIATIONS = ("uncorrected", "nominal", "pileupUp", "pileupDown")
CHANNELS = ("SR_4mu", "SR_2mu2e")
FORMATS = {"reference": "EXONanoAOD", "rebuilt": "MiniAOD_made"}


def write_csv(path, rows, fieldnames=None):
    """Write a table with a stable column order."""
    with path.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def close(observed, expected):
    """Use the Stage 1 tolerance for sums saved by different merge orders."""
    return isclose(observed, expected, rel_tol=1e-6, abs_tol=1e-8)


def event_weights(trace):
    """Map each trace's event IDs to the four weights used by the cutflow."""
    rows = ak.to_list(trace)
    result = {}
    for row in rows:
        key = event_id(row)
        weights = tuple(float(row[variation]) for variation in VARIATIONS)
        assert key not in result and weights[0] == 1 and all(map(isfinite, weights))
        result[key] = weights
    assert len(rows) == len(result)
    return result


def validate_trace(sample, output):
    """Validate one format's event trace against the ordinary merged cutflows."""
    meta = output["metadata"]
    assert meta["is_data"] == {False} and meta["year"] == {"2024"}
    assert meta["production"] == {"run3_v2"} and meta["corrections"] == {"pileup"}
    assert meta["n_evts"] == meta["scaled_sum_weights"] and meta["gen_filter_eff"] == {1.0}
    scale = get_lumixs_weight(sample, "2024", meta["scaled_sum_weights"], "run3_v2")
    channels = {}
    for channel in CHANNELS:
        cutflow = output["cutflow"][channel]
        traces = output["debug"]["0.4"][channel]["cutflow_events"]
        assert set(traces) == set(cutflow.rows), (sample, channel, traces.keys())
        channel_traces = {}
        for cut_index, (cut, flow) in enumerate(cutflow.rows.items()):
            weights = event_weights(traces[cut].value)
            assert len(weights) == flow["raw"], (sample, channel, cut)
            for index, variation in enumerate(VARIATIONS):
                observed = fsum(weights[event][index] for event in sorted(weights))
                expected = cutflow.variation_yields(cut)[variation] / scale
                assert close(observed, expected), (sample, channel, cut, variation, observed, expected)
            if cut_index:
                assert weights.keys() <= previous.keys()
                assert all(previous[event] == value for event, value in weights.items())
            else:
                assert len(weights) == meta["n_evts"]
            previous = weights
            channel_traces[cut] = weights
        selected = output["debug"]["0.4"][channel]["category"]
        assert previous == event_weights(selected.value), (sample, channel)
        channels[channel] = channel_traces
    assert channels["SR_4mu"]["None"] == channels["SR_2mu2e"]["None"]
    return channels


def verify_all(coverage, merged):
    """Read ordinary merged results and reconcile per-chunk entry counts."""
    groups, by_path = coverage_groups(coverage)
    traces = {}
    for (route, sample), paths in sorted(groups.items()):
        point, = {by_path[path][0] for path in paths}
        counts = {by_path[path][1]: by_path[path][2] for path in paths}
        target = merged / route / f"{sample}.coffea"
        wrapped = load(str(target))
        result = wrapped.get("out", wrapped)[sample]
        channels = validate_trace(sample, result)
        for trace in channels.values():
            observed = Counter(event[0] for event in trace["None"])
            assert dict(observed) == counts, (point, route, observed, counts)
        traces[point, FORMATS[route]] = channels
    return traces


def paired_rows(traces):
    """Compute sum(w²) per format and sum[(w_mini−w_exo)²] on the event union."""
    rows = []
    migrations = []
    for point in sorted({point for point, _ in traces}):
        a = traces[point, "EXONanoAOD"]
        b = traces[point, "MiniAOD_made"]
        for channel in CHANNELS:
            assert a[channel]["None"] == b[channel]["None"], (point, channel, "generated event mismatch")
            assert tuple(a[channel]) == tuple(b[channel])
            for index, (cut, exo) in enumerate(a[channel].items()):
                mini = b[channel][cut]
                ids_exo, ids_mini = set(exo), set(mini)
                common = ids_exo & ids_mini
                assert all(exo[event] == mini[event] for event in common)
                only_exo = sorted(ids_exo - ids_mini)
                only_mini = sorted(ids_mini - ids_exo)
                ordered_exo, ordered_mini = sorted(exo), sorted(mini)
                for i, label in enumerate(VARIATIONS):
                    sum_exo = fsum(exo[event][i] for event in ordered_exo)
                    sum_mini = fsum(mini[event][i] for event in ordered_mini)
                    var_exo = fsum(exo[event][i] ** 2 for event in ordered_exo)
                    var_mini = fsum(mini[event][i] ** 2 for event in ordered_mini)
                    covariance = fsum(exo[event][i] * mini[event][i] for event in sorted(common))
                    changes = [mini[event][i] for event in only_mini]
                    changes.extend(-exo[event][i] for event in only_exo)
                    difference = fsum(changes)
                    variance = fsum(change**2 for change in changes)
                    assert close(variance, var_exo + var_mini - 2 * covariance)
                    assert close(difference, sum_mini - sum_exo)
                    rows.append(dict(
                        point=point, channel=channel, cut_index=index, cut=cut, variation=label,
                        raw_exo=len(exo), raw_mini=len(mini), common=len(common),
                        exo_only=len(only_exo), mini_only=len(only_mini),
                        sumw_exo=sum_exo, sumw_mini=sum_mini,
                        sumw2_exo=var_exo, sumw2_mini=var_mini,
                        covariance=covariance, mini_minus_exo=difference,
                        paired_variance=variance, paired_mc_error=sqrt(variance),
                    ))
                for side, lost in (("EXONanoAOD", only_exo), ("MiniAOD_made", only_mini)):
                    for event in lost:
                        chunk, run, lumi, number = event
                        weights = exo[event] if side == "EXONanoAOD" else mini[event]
                        migrations.append(dict(
                            point=point, channel=channel, cut_index=index, cut=cut, format=side,
                            chunk=chunk, run=run, luminosityBlock=lumi, event=number,
                            **dict(zip(VARIATIONS, weights)),
                        ))
    return rows, migrations


def main():
    """Reduce paired merged samples into per-cut sums, errors and migrations."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("merged", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, migrations = paired_rows(verify_all(args.coverage, args.merged))
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "cutflow-precision.csv", rows)
    write_csv(args.output / "cutflow-migrations.csv", migrations,
              ["point", "channel", "cut_index", "cut", "format", "chunk", "run",
               "luminosityBlock", "event", *VARIATIONS])
    print(f"Verified {len(rows)} paired cutflow rows.")


if __name__ == "__main__":
    main()
