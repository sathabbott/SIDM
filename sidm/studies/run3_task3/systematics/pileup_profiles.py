# -----------------------------------------------------------------------------
# pileup_profiles.py
# Reweight the saved region-A event IDs using official Summer24 pileup profiles.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import correctionlib
import numpy as np
import uproot

PROFILES = ("CDEFGHI", "BCDEFGHI", "B")
SHIFTS = ("nominal", "up", "down")
CHANNELS = ("SR_4mu", "SR_2mu2e")
FORMATS = {"EXONanoAOD": "reference", "MiniAOD_made": "rebuilt"}
EVENT_KEYS = ("run", "luminosityBlock", "event")
PU_FIELD = "Pileup_nTrueInt"


def load_branches(path):
    """Read only the simulated event identifiers and true interactions."""
    with uproot.open(path, timeout=90, num_workers=1) as root_file:
        arrays = root_file["Events"].arrays([*EVENT_KEYS, PU_FIELD], library="np")
    keys = zip(*(arrays[key] for key in EVENT_KEYS))
    result = {tuple(map(int, key)): float(pileup) for key, pileup in zip(keys, arrays[PU_FIELD], strict=True)}
    assert len(result) == len(arrays[PU_FIELD]), path
    return result


def read_pair(row):
    """Read a registered pair and verify the pileup observable by event key."""
    paths = [row[fmt] for fmt in FORMATS]
    assert all("/SIDM/Data/" not in path for path in paths)
    first, second = (load_branches(path) for path in paths)
    assert first == second and len(first) == int(row["events"]), row
    return first


def main():
    """Evaluate three official profile choices and the era-B contribution at 1 fb."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("by_era", type=Path)
    parser.add_argument("payload_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    with (args.input_dir / "coverage.csv").open(encoding="utf8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 52
    with args.by_era.open(encoding="utf8") as handle:
        era_pb = {row["era"]: float(row["active_pb"]) for row in csv.DictReader(handle)}
    keys = defaultdict(set)
    with (args.input_dir / "selected-event-ids.csv").open(encoding="utf8") as handle:
        for row in csv.DictReader(handle):
            if row["selection"] != "region_A":
                continue
            key = (row["point"], row["chunk"], row["format"], row["channel"])
            event = tuple(int(row[field]) for field in EVENT_KEYS)
            assert event not in keys[key]
            keys[key].add(event)

    generated = defaultdict(list)
    selected = defaultdict(list)
    with ThreadPoolExecutor(max_workers=4) as executor:
        for row, pileup in zip(rows, executor.map(read_pair, rows), strict=True):
            point, chunk = row["point"], row["chunk"]
            generated[point].extend(pileup.values())
            for version in FORMATS.values():
                for channel in CHANNELS:
                    ids = keys.pop((point, chunk, version, channel), set())
                    selected[point, version, channel].extend(pileup[event] for event in sorted(ids))
            print(f"{point} {chunk} {len(pileup)} matched events", flush=True)
    assert not keys and sum(map(len, generated.values())) == 22400

    payloads = {}
    for profile in PROFILES:
        cset = correctionlib.CorrectionSet.from_file(str(args.payload_dir / f"puWeights_{profile}.json.gz"))
        payloads[profile] = cset[f"Collisions24_{profile}_goldenJSON"]

    result = []
    for point, all_events in generated.items():
        for version in FORMATS.values():
            for channel in CHANNELS:
                values = selected[point, version, channel]
                for shift in SHIFTS:
                    sums = {
                        profile: float(payload.evaluate(np.array(values), shift).sum()) if values else 0.0
                        for profile, payload in payloads.items()
                    }
                    assert all(np.isfinite(weight) and weight >= 0 for weight in sums.values()), sums
                    n_gen = len(all_events)
                    # The same simulated selection is used for both eras. At sigma=1 fb,
                    # multiply efficiency by the applicable luminosity expressed in fb^-1.
                    nominal = 0.001 * era_pb["all"] * sums["CDEFGHI"] / n_gen
                    only_b = 0.001 * era_pb["B"] * sums["B"] / n_gen
                    hybrid = only_b + 0.001 * (era_pb["all"] - era_pb["B"]) * sums["CDEFGHI"] / n_gen
                    result.append(dict(
                        point=point, format=version, channel=channel, variation=shift,
                        n_gen=n_gen, n_region_A=len(values),
                        sumw_ci=sums["CDEFGHI"], sumw_bi=sums["BCDEFGHI"], sumw_b=sums["B"],
                        generic_bi_vs_ci_pct=100 * (sums["BCDEFGHI"] / sums["CDEFGHI"] - 1) if nominal else None,
                        era_b_n_at_1fb=only_b, ci_at_all_lumi_n_at_1fb=nominal,
                        hybrid_n_at_1fb=hybrid, hybrid_vs_ci_pct=100 * (hybrid / nominal - 1) if nominal else None,
                    ))

    with args.output.open("w", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    main()
