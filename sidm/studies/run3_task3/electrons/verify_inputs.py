# -----------------------------------------------------------------------------
# verify_inputs.py
# Compare event keys and generated dark-photon momenta for the matched study.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import re

import awkward as ak
import numpy as np
import uproot


KEY_FIELDS = ["run", "luminosityBlock", "event"]
WINTER22_FIELDS = ["Electron_mvaNoIso", "Electron_mvaNoIso_WP80", "Electron_mvaNoIso_WP90"]
WPL_FIELD = "Electron_mvaFall17V2noIso_WPL"
DARK_PHOTON = 32
GEN_FIELDS = ["GenPart_pdgId", "GenPart_px", "GenPart_py", "GenPart_pz"]
PAIR_FIELDS = ["point", "chunk", "reference", "rebuilt", "events"]


def read_rows(path):
    """Read one input manifest. Args: CSV path. Returns: its rows."""
    with path.open(newline="") as infile:
        return list(csv.DictReader(infile))


def read_flat(path):
    """Read one flat simulation tier. Args: ROOT path. Returns: event keys, momenta and WPL presence."""
    with uproot.open(path) as infile:
        events = infile["Events"]
        missing = set(WINTER22_FIELDS) - set(events.keys())
        if missing:
            raise ValueError(f"{path} is missing Winter22 columns {sorted(missing)}")
        keys = list(zip(*(events[name].array(library="np").tolist() for name in KEY_FIELDS)))
        gen = events.arrays(GEN_FIELDS)
        dark_photon = np.abs(gen.GenPart_pdgId) == DARK_PHOTON
        if not ak.all(ak.num(gen.GenPart_pdgId[dark_photon]) == 2):
            raise ValueError(f"{path} does not have exactly two generated dark photons per event")
        momenta = np.stack([ak.to_numpy(gen[name][dark_photon]) for name in GEN_FIELDS[1:]], axis=2)
        # Sorting makes the comparison independent of generator record ordering.
        order = np.lexsort((momenta[:, :, 2], momenta[:, :, 1], momenta[:, :, 0]), axis=1)
        sorted_momenta = np.take_along_axis(momenta, order[:, :, None], axis=1)
        return keys, sorted_momenta, WPL_FIELD in events.keys()


def read_edm_keys(path):
    """Read the CMSSW event indexes. Args: edmFileUtil -e output. Returns: event keys by filename."""
    keys_by_file = defaultdict(list)
    filename = None
    for row in path.read_text().splitlines():
        if row.startswith("file:") and row.endswith(".root"):
            filename = row.removeprefix("file:")
        entry = re.fullmatch(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+\d+\s*", row)
        if filename is not None and entry is not None:
            keys_by_file[filename].append(tuple(map(int, entry.groups())))
    return keys_by_file


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("existing", type=Path)
parser.add_argument("new", type=Path, nargs="?", help="Optional additional matched chunks.")
parser.add_argument("--output", type=Path)
parser.add_argument("--refs-only", action="store_true")
parser.add_argument("--edm-keys", type=Path)
args = parser.parse_args()
rows = read_rows(args.existing) + (read_rows(args.new) if args.new else [])
edm_keys = read_edm_keys(args.edm_keys) if args.edm_keys else None

# The event tuple is only unique within a simulated job. The two dark-photon
# momenta distinguish simulated collisions that share a tuple across jobs.
chunk_keys = set()
truth_locations = {}
truth_points = defaultdict(set)
reference_ids = Counter()
format_counts = Counter()
verified = []
reordered_chunks = 0
max_momentum_difference = 0.0
for row in rows:
    point = row["point"]
    chunk = row["chunk"]
    if (point, chunk) in chunk_keys:
        raise ValueError(f"Repeated chunk identifier for {point} {chunk}")
    chunk_keys.add((point, chunk))
    reference_keys, reference_momenta, reference_has_wpl = read_flat(row["reference"])
    reference_entries = len(reference_keys)
    reference_count = len(set(reference_keys))
    if reference_count != reference_entries:
        raise ValueError(f"{chunk} has duplicate reference event IDs: {reference_entries} entries and {reference_count} unique tuples")
    if row.get("events") and int(row["events"]) != reference_count:
        raise ValueError(f"{chunk} expected {row['events']} reference events, found {reference_count}")
    if edm_keys is not None:
        for tier in ["AODSIM", "MINIAODSIM"]:
            path = f"{row['reference'].removesuffix('.root')}_{tier}.root"
            if len(edm_keys[path]) != reference_count or set(edm_keys[path]) != set(reference_keys):
                raise ValueError(f"{path} has inconsistent event keys compared with the flat reference")
    reference_ids.update((point, key) for key in reference_keys)
    for key, momentum in zip(reference_keys, reference_momenta):
        # Compare full Float_t Cartesian momenta from both generated dark photons.
        fingerprint = (point, momentum.tobytes())
        earlier_location = truth_locations.get(fingerprint)
        if earlier_location is not None:
            raise ValueError(f"Duplicate generated event at {chunk} {key} and {earlier_location}")
        truth_locations[fingerprint] = (chunk, key)
        truth_points[fingerprint[1]].add(point)
    if not args.refs_only:
        rebuilt_keys, rebuilt_momenta, rebuilt_has_wpl = read_flat(row["rebuilt"])
        rebuilt_index = {key: index for index, key in enumerate(rebuilt_keys)}
        if len(rebuilt_index) != len(rebuilt_keys) or set(rebuilt_index) != set(reference_keys):
            raise ValueError(f"{chunk} has inconsistent event keys across the two flat tiers")
        rebuilt_by_reference_order = rebuilt_momenta[[rebuilt_index[key] for key in reference_keys]]
        if not np.allclose(reference_momenta, rebuilt_by_reference_order, rtol=1e-5, atol=1e-5):
            raise ValueError(f"{chunk} generated dark-photon momenta differ between formats")
        reordered_chunks += int(rebuilt_keys != reference_keys)
        max_momentum_difference = max(max_momentum_difference, float(np.max(np.abs(reference_momenta - rebuilt_by_reference_order))))
        if not rebuilt_has_wpl:
            raise ValueError(f"{chunk} lacks {WPL_FIELD} in the rebuilt file")
        format_counts[("rebuilt", rebuilt_has_wpl)] += 1
    format_counts[("reference", reference_has_wpl)] += 1
    row["events"] = reference_count
    verified.append(row)
    truth_sha = sha256(reference_momenta.tobytes()).hexdigest()
    print(f"{point} {chunk} {reference_count} events, WPL in reference={reference_has_wpl}, dark-photon momenta SHA256={truth_sha}", flush=True)

print(f"Total {len(verified)} chunks and {sum(row['events'] for row in verified)} events")
print(f"Repeated (run, lumisection, event) tuples across chunks: {sum(count - 1 for count in reference_ids.values())}")
print("Duplicate dark-photon momentum fingerprints within a point: 0")
print(f"Dark-photon momentum fingerprints shared across points: {sum(len(points) > 1 for points in truth_points.values())}")
print(f"WPL branch counts {dict(format_counts)}")
if not args.refs_only:
    print(f"Flat event ordering differed across formats in {reordered_chunks} chunks")
    print(f"Maximum |delta p_x,y,z| for matched dark photons between formats: {max_momentum_difference:g} GeV")
if edm_keys is not None:
    print(f"Compared native EDM keys in both AOD and MiniAOD for all {len(verified)} chunks")
if args.output:
    with args.output.open("w", newline="") as outfile:
        writer = csv.DictWriter(outfile, fieldnames=PAIR_FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(verified, key=lambda row: (float(row["point"].replace("p", ".")), row["chunk"])))
