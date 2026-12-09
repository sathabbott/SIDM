#!/usr/bin/env python3
# =============================================================================
# prepare_prefilter_analysis.py
# Create the ordinary SIDM analysis campaign for verified filtered simulation.
# =============================================================================
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re
from urllib.parse import urlsplit

import yaml


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("eos_url", help="XRootD storage URL containing maker/ and receiving analysis/")
    args = parser.parse_args()
    url = urlsplit(args.eos_url.rstrip("/"))
    root = f"root://{url.netloc}/"
    eos_base = url.path.removeprefix("/")
    if (url.scheme != "root" or not url.netloc or url.username or url.query or url.fragment
            or not re.fullmatch(r"//store/[a-zA-Z0-9_./-]+", url.path) or ".." in url.path.split("/")):
        parser.error("Use an XRootD URL of the form root://HOST//store/PATH")
    with args.manifest.open() as input_table:
        manifest = list(csv.DictReader(input_table))
    files = defaultdict(list)
    if len({row["name"] for row in manifest}) != len(manifest):
        raise ValueError("Expected unique maker job names")
    for row in manifest:
        if not re.fullmatch(r"[A-Za-z0-9_]+", row["name"]):
            raise ValueError(f"Invalid maker job name: {row['name']}")
        files[f"{row['sample']}_2024"].append(f"{eos_base}/maker/{row['name']}.root")
    if set(files) != {"DY_2024", "TT_2024"} or any(len(paths) != 10 for paths in files.values()):
        raise ValueError("Expected ten verified files per process in the bounded batch")
    catalog = {"MiniAOD": {"path": root, "ntuple_format": "MiniAOD",
                            "samples": {sample: {"path": "", "files": paths, "year": "2024", "is_data": False}
                                        for sample, paths in files.items()}}}
    catalog_path = args.source / "sidm/configs/ntuples/background_prefilter_2024.yaml"
    name = "background_prefilter_2024"
    config = dict(name=name, redirector=root.rstrip("/"), chunk_dir=f"{root}{eos_base}/analysis/chunks", merged_dir=f"{root}{eos_base}/analysis/merged",
                  channels=["SR_2mu2e", "SR_4mu"], hist_collections=["abcd_limits_data"], hist_mode="unweighted",
                  corrections="none", trace_mode="background", max_files_per_job=1, request_memory="4GB",
                  job_lists=[dict(job_args=f"job_args_{name}.txt", samples_file=f"samples_{name}.txt", dataset="MiniAOD",
                                  location_cfg=catalog_path.name, files_per_job=1)])
    condor = args.source / "condor"
    outputs = {
        catalog_path: yaml.safe_dump(catalog),
        condor / f"samples_{name}.txt": "\n".join(sorted(files)) + "\n",
        condor / "campaign_configs" / f"{name}.yaml": yaml.safe_dump(config),
    }
    for path in outputs:
        if path.exists():
            raise FileExistsError(f"Use a scratch checkout without a preexisting {path.name}")
    for path, content in outputs.items():
        with path.open("x") as target:
            target.write(content)
        print(path)
