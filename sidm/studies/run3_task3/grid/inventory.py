# -----------------------------------------------------------------------------
# inventory.py
# Reconcile the pinned 2024 v2 signal census with the live EOS file listing.
# -----------------------------------------------------------------------------

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path
import re
from urllib.parse import urlsplit

import yaml


parser = argparse.ArgumentParser(description="Reconcile the pinned v2 census with live EOS file sizes")
parser.add_argument("directory", type=Path, help="Directory for census, listings, catalog and inventory")
directory = parser.parse_args().directory
catalog = directory / "v2-catalog.yaml"
catalog_location = yaml.safe_load(catalog.read_text())["exoNanoAOD_v2"]["path"]
v2_path = "/" + urlsplit(catalog_location).path.lstrip("/")

# The census and listing give independent checks on the catalog paths and sizes.
catalog_samples = {}
sample = None
for line in catalog.read_text().splitlines():
    sample_match = re.fullmatch(r"    ((?:4Mu|2Mu2E)_\S+):", line)
    file_match = re.fullmatch(r"      - (\S+\.root)", line)
    if sample_match:
        sample = sample_match[1]
    if file_match:
        file_name = file_match[1]
        eos_sample, _ = file_name.split("_2024_")
        path = f"{v2_path}{eos_sample}/{file_name}"
        if sample is None or path in catalog_samples:
            raise ValueError(f"Unexpected catalog entry at {line}")
        catalog_samples[path] = sample

live_sizes = {}
for line in (directory / "v2-eos-listing.txt").read_text().splitlines():
    access, _, _, size, _, _, path = line.split(maxsplit=6)
    if access.startswith("-"):
        if path in live_sizes:
            raise ValueError(f"Duplicate EOS entry for {path}")
        live_sizes[path] = int(size)

retained = defaultdict(dict)
gridpacks = set()
for line in (directory / "retained-and-generation-listing.txt").read_text().splitlines():
    access, _, _, size, _, _, path = line.split(maxsplit=6)
    if not access.startswith("-") or int(size) <= 0:
        continue
    if "/gridpacks/" in path:
        gridpacks.add(Path(path).name)
    if "/miniaod_study/2024/" in path:
        eos_sample, file = Path(path).parts[-2:]
        prefix = f"{eos_sample}_2024_"
        match = re.fullmatch(r"([A-Za-z]\d{3})(?:_(AODSIM|MINIAODSIM))?\.root",
                             file.removeprefix(prefix))
        if not file.startswith(prefix) or not match:
            raise ValueError(f"Unexpected retained-tier path: {path}")
        chunk, tier = match.groups()
        tiers = retained[eos_sample].setdefault(chunk, {})
        tiers[tier or "EXONanoAOD"] = int(size)

rows_by_sample = defaultdict(list)
old_sizes = {}
with gzip.open(directory / "v2-census.csv.gz", "rt", newline="") as source:
    for row in csv.DictReader(source):
        if row["era"] != "2024":
            continue
        path = "/store/" + row["url"].split("/store/", 1)[1]
        if path in old_sizes:
            raise ValueError(f"Duplicate census entry for {path}")
        old_sizes[path] = int(row["bytes"])
        if row["full_read_ok"] != "True" or row["error"] or row["id_error"]:
            raise ValueError(f"Pinned census rejected {path}")
        if row["adler32"] != row["adler32_eos"]:
            raise ValueError(f"Pinned census found a checksum difference for {path}")
        if row["events"] != row["genEventCount"] or row["events"] != row["nev"]:
            raise ValueError(f"Event counts disagree for {path}")
        rows_by_sample[catalog_samples[path]].append(row)

if old_sizes != live_sizes or set(old_sizes) != set(catalog_samples):
    raise ValueError("The catalog, pinned census and live EOS paths / file sizes differ")

# Keep generator denominators distinct across forced decay channels.
with (directory / "sample-inventory.csv").open("w", newline="") as output:
    writer = csv.writer(output)
    writer.writerow(["sample", "generated_channel", "mB_GeV", "mZd_GeV", "ctau_mm",
                     "nano_files", "nano_events", "nano_gen_sumw", "nano_gen_sumw2",
                     "nano_bytes", "retained_complete_chunks", "retained_partial_chunks",
                     "gridpack"])
    for sample, rows in sorted(rows_by_sample.items()):
        eos_sample = rows[0]["sample"]
        channel, mB, mZd, ctau = sample.split("_")
        complete = []
        partial = []
        for chunk, tiers in sorted(retained[eos_sample].items()):
            if set(tiers) == {"AODSIM", "MINIAODSIM", "EXONanoAOD"}:
                complete.append(chunk)
            else:
                partial.append(chunk)
        gridpack = eos_sample.split("_ctau-")[0] + "_gridpack.tar.xz"
        if gridpack not in gridpacks:
            raise ValueError(f"No gridpack for {sample}")
        writer.writerow([sample, channel, mB.removesuffix("GeV"),
                         mZd.removesuffix("GeV").replace("p", "."),
                         ctau.removesuffix("mm").replace("p", "."),
                         len(rows), sum(int(row["events"]) for row in rows),
                         sum(float(row["genEventSumw"]) for row in rows),
                         sum(float(row["genEventSumw2"]) for row in rows),
                         sum(int(row["bytes"]) for row in rows), " ".join(complete),
                         " ".join(partial), gridpack])

print(f"Matched {len(catalog_samples)} Nano files in {len(rows_by_sample)} samples.")
print(f"Total Nano storage: {sum(live_sizes.values()) / 10**9:.2f} GB")
for channel in ("4Mu", "2Mu2E"):
    rows = [row for sample, rows in rows_by_sample.items() if sample.startswith(channel + "_")
            for row in rows]
    print(f"{channel}: {len(rows)} files, {sum(int(row['events']) for row in rows)} events")
