"""Reconcile the ranked requests, generation receipts and scale-20 maker products."""
import argparse
import csv
from pathlib import Path


def read(path):
    """Read a manifest produced by generation or the scale-20 maker."""
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def ranked_rows(root, requests_dir, batch):
    """Join the requested simulation chunks to verified products and resource usage."""
    requests = read(requests_dir / f"{batch}.csv")
    tiers = read(root / batch / "verified-tiers.csv")
    maker = {row["tag"]: row for row in read(root / batch / "verified-manifest.csv")}
    history = {}
    for line in (root / batch / "condor-history.txt").read_text().splitlines():
        proc, status, code, user, system, wall, cores, memory, disk, starts = line.split()
        assert (status, code) == ("4", "0") and int(proc) not in history
        history[int(proc)] = dict(generation_cpu_s=float(user) + float(system),
                                  generation_wall_s=float(wall), requested_cpus=int(cores),
                                  condor_memory_mb=int(memory), starts=int(starts))
    assert len(tiers) == len(maker) == len(requests) == len(history)
    assert set(history) == set(range(len(requests)))
    for i, (request, tier) in enumerate(zip(requests, tiers)):
        dark = request["mZd_GeV"].replace(".", "p")
        ctau = request["ctau_mm"].replace(".", "p")
        sample = f'{request["channel"]}_{request["mB_GeV"]}GeV_{dark}GeV_{ctau}mm'
        assert (tier["sample"], tier["chunk"], tier["expected"]) == (
            sample, request["chunk"], request["events"])
        product = maker[tier["tag"]]
        assert all(product[key] == value for key, value in tier.items())
        assert product["maker_read"] == product["maker_written"] == tier["expected"]
        assert all(int(product[key + "_bytes"]) > 0 for key in ("aod", "miniaod", "reference", "rebuilt"))
        yield dict(batch=batch, proc_id=i, **product, **history[i])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Campaign work directory holding batch receipts")
    parser.add_argument("requests", type=Path, help="Directory holding the ranked batch request CSVs")
    args = parser.parse_args()
    root = args.root
    rows = [r for name in ("batch01", "batch02") for r in ranked_rows(root, args.requests, name)]
    assert len({r["tag"] for r in rows}) == len(rows)
    urls = [r[k] for r in rows for k in ("aod", "miniaod", "reference", "rebuilt")]
    assert len(set(urls)) == len(urls)
    with (root / "ranked-manifest.csv").open("w", newline="") as dest:
        writer = csv.DictWriter(dest,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for name in ("batch01", "batch02"):
        group = [r for r in rows if r["batch"] == name]
        print(name, "chunks", len(group), "MC events", sum(int(r["expected"]) for r in group),
              "starts", sum(r["starts"] for r in group),
              "CPU/h", sum(r["generation_cpu_s"] for r in group) / 3600,
              "allocated core-h", sum(r["requested_cpus"] * r["generation_wall_s"] for r in group) / 3600,
              "three-tier GB", sum(int(r[k + "_bytes"]) for r in group
                                    for k in ("aod", "miniaod", "reference")) / 1e9,
              "rebuilt GB", sum(int(r["rebuilt_bytes"]) for r in group) / 1e9)
