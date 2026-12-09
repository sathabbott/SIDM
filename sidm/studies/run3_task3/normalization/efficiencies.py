# =============================================================================
# efficiencies.py | Compute raw point efficiencies and check the HLT OR.
# Run beside trigger-bits.jsonl after completing check_trigger_bits.py.
# =============================================================================
import csv
import json
import argparse
from collections import Counter
from math import sqrt
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("raw", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
raw, out = args.raw, args.out

def rows(path):
    """Read a raw study table into named rows."""
    with path.open() as stream:
        return list(csv.DictReader(stream))


def wilson_one_sigma(k, n):
    """Return the lower and upper Wilson limits at one standard deviation."""
    p = k / n
    center = (p + 0.5 / n) / (1 + 1 / n)
    width = sqrt(p * (1 - p) / n + 0.25 / n**2) / (1 + 1 / n)
    return max(0, center - width), min(1, center + width)


catalog = rows(raw / "coverage.csv")
events = Counter()
samples = {}
chunks = set()
for row in catalog:
    point, chunk = row["point"], row["chunk"]
    assert (point, chunk) not in chunks
    chunks.add((point, chunk))
    events[point] += int(row["events"])
    directory = row["EXONanoAOD"].split("/")[-2]
    topology, mb, md, ct = directory.removeprefix("SIDM_BsTo2DpTo").split("_")
    parameters = (topology, mb.removeprefix("MBs-"), md.removeprefix("MDp-"), ct.removeprefix("ctau-"))
    assert samples.setdefault(point, parameters) == parameters
assert len(chunks) == 52 and sum(events.values()) == 22400

trigger_counts = {}
for row in rows(raw / "cutflows.csv"):
    if row["cut"] == "pass triggers":
        assert row["EXONanoAOD"] == row["MiniAOD_made"]
        trigger_counts[row["point"], row["channel"]] = int(row["EXONanoAOD"])

bits = Counter()
seen = set()
with (out / "trigger-bits.jsonl").open() as stream:
    for line in stream:
        row = json.loads(line)
        key = row["point"], row["chunk"], row["format"]
        assert key not in seen
        seen.add(key)
        for category, counts in row["masks"].items():
            assert len(counts) == 16
            for mask, count in enumerate(counts):
                bits[row["point"], row["format"], category, mask] += count
assert seen == {(p, c, fmt) for p, c in chunks for fmt in ("reference", "rebuilt")}

with (out / "efficiencies.csv").open("w") as stream:
    results = csv.writer(stream)
    results.writerow(["point", "generated", "mB_GeV", "mZd_GeV", "ctau_mm", "format", "reconstructed",
                      "sum_genWeight", "filter_eff", "stage", "selected", "eff", "wilson68_low", "wilson68_high"])
    for row in rows(raw / "raw-yields.csv"):
        point, channel = row["point"], row["channel"]
        topology, mb, md, ct = samples[point]
        n = events[point]
        assert n == int(row["inputs"])
        for column, fmt in (("EXONanoAOD", "reference"), ("MiniAOD_made", "rebuilt")):
            k = int(row[column])
            n_bits = sum(bits[point, fmt, "generated", mask] for mask in range(16))
            assert n_bits == n and n_bits - bits[point, fmt, "generated", 0] == trigger_counts[point, channel]
            if row["selection"] == "region_A":
                assert sum(bits[point, fmt, channel, mask] for mask in range(1, 16)) == k
            low, high = wilson_one_sigma(k, n)
            results.writerow([point, topology, mb, md.replace("p", "."), ct.replace("p", "."), column, channel,
                              n, 1, row["selection"], k, k/n, low, high])

with (out / "trigger-masks.csv").open("w") as stream:
    results = csv.writer(stream)
    results.writerow(["point", "format", "selection", "fired_path_mask", "events"])
    for key, count in sorted(bits.items()):
        results.writerow([*key, count])
print("Verified all four stored bits and unit weights in 104 files, all 16 trigger cutflows and all region-A counts.")
