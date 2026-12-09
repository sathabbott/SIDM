# -----------------------------------------------------------------------------
# verify_retained.py
# Register five already produced 1000 GeV development chunks for paired analysis.
# -----------------------------------------------------------------------------

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit
import zlib

import awkward as ak
import uproot


def read_file_bytes(url, eos_mount, chunk_size=4 * 1024 * 1024):
    """Return byte count and Adler-32 computed by reading the simulation file."""
    path = eos_mount / urlsplit(url).path.lstrip("/")
    digest, size = 1, 0
    with path.open("rb") as source:
        for block in iter(lambda: source.read(chunk_size), b""):
            size += len(block)
            digest = zlib.adler32(block, digest)
    return size, f"{digest:08x}"


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("generation_receipts", type=Path)
parser.add_argument("reference_dir", help="XRootD URL up to the 2024 directory containing the retained samples")
parser.add_argument("rebuilt_dir", help="XRootD URL of the maker output directory")
parser.add_argument("--eos-mount", type=Path, required=True, help="EOS mount used to re-read/checksum each tier")
args = parser.parse_args()

if args.output.exists():
    raise FileExistsError(f"Use a fresh output manifest: {args.output}")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tier_checks import checksum, edm_ids, flat_ids
sys.path.insert(0, str(Path(__file__).resolve().parent / "paired"))
from check_independence import fingerprints

receipt_pattern = re.compile(
    r"(4Mu|2Mu2E)_1000_0\.25_0\.2_(L\d{3}) exit 0 \d+:\d+:\d+ "
    r"(\S+\.root) adler32=([0-9a-f]{8}) size=(\d+)"
)
base = args.reference_dir.rstrip("/")
expected_chunks = {("4Mu", "L000"), ("4Mu", "L001"), ("4Mu", "L002"),
                   ("2Mu2E", "L000"), ("2Mu2E", "L001")}
verified = []
used_momenta = set()

for line in args.generation_receipts.read_text().splitlines():
    match = receipt_pattern.fullmatch(line)
    if not match:
        continue
    channel, chunk, file_name, digest, size = match.groups()
    expected_chunks.remove((channel, chunk))
    sample = f"{channel}_1000GeV_0p25GeV_0p2mm"
    name = f"SIDM_BsTo2DpTo{channel}_MBs-1000_MDp-0p25_ctau-0p2"
    stem = f"{base}/{name}/{name}_2024_{chunk}"
    if file_name != f"{name}_2024_{chunk}.root":
        raise ValueError(f"Unexpected reference name in generator receipt: {line}")

    reference = stem + ".root"
    ids = flat_ids(reference)
    if len(ids) != 200:
        raise ValueError(f"{sample} {chunk}: expected 200 events, found {len(ids)}")

    # Use the fresh verification definition of direct forced leptonic modes.
    with uproot.open(reference, timeout=60) as handle:
        gen = handle["Events"].arrays(["GenPart_pdgId", "GenPart_genPartIdxMother"], library="ak")
        particle = abs(gen.GenPart_pdgId)
        mother = gen.GenPart_genPartIdxMother
        parent = ak.where(mother >= 0, particle[ak.where(mother >= 0, mother, 0)], 0)
        nmu = ak.sum((parent == 32) & (particle == 13), axis=1)
        nel = ak.sum((parent == 32) & (particle == 11), axis=1)
        right_mode = (nmu == 4) & (nel == 0) if channel == "4Mu" else (nmu == 2) & (nel == 2)
        if not ak.all(right_mode):
            raise ValueError(f"{sample} {chunk} contains unexpected forced decay modes")

    # The paired analysis uses two sorted dark-photon (pt, eta, phi) rows in float32.
    values = fingerprints(reference, len(ids))
    if len(set(values)) != len(ids) or used_momenta.intersection(values):
        raise ValueError(f"{sample} {chunk} repeats generated dark-photon momenta")
    used_momenta.update(values)
    row = {
        "sample": sample, "chunk": chunk, "expected": len(ids), "tag": f"{sample}_{chunk}",
        "reference": reference, "miniaod": stem + "_MINIAODSIM.root", "aod": stem + "_AODSIM.root",
        "rebuilt": f"{args.rebuilt_dir.rstrip('/')}/{sample}_{chunk}.root",
        "event_id_sha256": hashlib.sha256(json.dumps(ids).encode()).hexdigest(),
        "gen_momenta_sha256": hashlib.sha256("".join(sorted(values)).encode()).hexdigest(),
        "source_cohort": "development",
    }

    for tier in ("reference", "aod", "miniaod"):
        url = row[tier]
        live_size, live_digest = checksum(url)
        if read_file_bytes(url, args.eos_mount) != (live_size, live_digest):
            raise ValueError(f"Bytes read disagree with EOS size or checksum for {url}")
        if tier == "reference":
            if (live_size, live_digest) != (int(size), digest):
                raise ValueError(f"Reference differs from original generator receipt: {url}")
        else:
            edm_keys, edm_size = edm_ids(url)
            if edm_keys != ids or edm_size != live_size:
                raise ValueError(f"EDM event identities or file size differ in {url}")
        row[tier + "_bytes"] = live_size
        row[tier + "_adler32"] = live_digest
    verified.append(row)
    print(f"{sample} {chunk}: {len(ids)} unique paired events, verified checksums and forced mode",
          flush=True)

if expected_chunks or len(verified) != 5 or len(used_momenta) != 1000:
    raise ValueError(f"Expected five distinct 200-event chunks. Missing {expected_chunks}")
stage = args.output.with_suffix(".tmp")
with stage.open("w", newline="") as output:
    writer = csv.DictWriter(output, fieldnames=list(verified[0]))
    writer.writeheader()
    writer.writerows(sorted(verified, key=lambda row: row["tag"]))
stage.replace(args.output)
