# -----------------------------------------------------------------------------
# prepare_yield_campaign.py
# Build the format-specific Condor campaign inputs from the matched-pair manifest.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import yaml


SAMPLES = {"0p2": "2Mu2E_1000GeV_0p25GeV_0p2mm", "2p0": "2Mu2E_1000GeV_0p25GeV_2p0mm",
           "19p0": "2Mu2E_500GeV_1p2GeV_19p0mm"}
ROUTES = {"reference": "EXONanoAOD", "rebuilt": "MiniAOD"}


def store_path(path):
    """Return the EOS LFN for a manifest path, refusing files inaccessible to workers."""
    if path.startswith("/store/"):
        return path
    if path.startswith("/eos/uscms/store/"):
        return path.removeprefix("/eos/uscms")
    if path.startswith("root://cmseos.fnal.gov//store/"):
        return path.removeprefix("root://cmseos.fnal.gov/")
    raise ValueError(f"Stage this authorized signal file to EOS before submitting: {path}")


def prepare(source, manifest, eos, name):
    """Write catalogs and configs for campaign.py, with the same manifest in both formats."""
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or len({(r["point"], r["chunk"]) for r in rows}) != len(rows):
        raise ValueError(f"Expected a nonempty manifest without duplicate chunks: {manifest}")

    condor = source / "condor"
    catalog = {}
    catalog_name = f"signal_{name}.yaml"
    for route, version in ROUTES.items():
        files = defaultdict(list)
        files_seen = set()
        for row in rows:
            # Preserve the study route when these paths also occur in the standard signal catalog.
            sample = f'{name}_{SAMPLES[row["point"]]}'
            lfn = store_path(row[route])
            if lfn in files_seen:
                raise ValueError(f"Duplicate {route} input: {lfn}")
            files[sample].append(lfn)
            files_seen.add(lfn)
        catalog[version] = {
            "path": "root://cmseos.fnal.gov/",
            "ntuple_format": version,
            "samples": {sample: {"path": "", "files": paths, "year": "2024"}
                        for sample, paths in files.items()},
        }
        campaign = f"{name}_{route}"
        samples_file = f"samples_{campaign}.txt"
        (condor / samples_file).write_text("\n".join(files) + "\n")
        config = {
            "name": campaign,
            "chunk_dir": f"{eos.rstrip('/')}/{campaign}/chunks",
            "merged_dir": f"{eos.rstrip('/')}/{campaign}/merged",
            "channels": ["SR_2mu2e"],
            "hist_collections": ["abcd_limits_data"],
            "hist_mode": "unweighted",
            "corrections": "none",
            "request_memory": "3GB",
            "job_lists": [{"job_args": f"job_args_{campaign}.txt", "samples_file": samples_file,
                           "dataset": version, "location_cfg": catalog_name, "files_per_job": 3}],
        }
        (condor / "campaign_configs" / f"{campaign}.yaml").write_text(yaml.safe_dump(config))
        print(f"{campaign}: {len(files_seen)} files from {len(files)} points")
    catalog_path = source / "sidm/configs/ntuples" / catalog_name
    catalog_path.write_text(yaml.safe_dump(catalog))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("eos_dir")
    parser.add_argument("name", choices=["electron_id", "membership"])
    args = parser.parse_args()
    prepare(args.source, args.manifest, args.eos_dir, args.name)
