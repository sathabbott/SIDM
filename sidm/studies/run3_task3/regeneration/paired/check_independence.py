# -----------------------------------------------------------------------------
# check_independence.py
# Compare the two generated dark photons' momenta against every old v2 event
# at each regenerated point. Numeric event identities can repeat across jobs.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


def fingerprints(url, n):
    """Reproduce verify_tiers.py's order-independent two-particle momentum hash."""
    branches = ['GenPart_pdgId', 'GenPart_genPartIdxMother',
                'GenPart_pt', 'GenPart_eta', 'GenPart_phi']
    with uproot.open(url, timeout=60) as root:
        gen = root['Events'].arrays(branches, library='ak')
    particle = abs(gen.GenPart_pdgId)
    mother = gen.GenPart_genPartIdxMother
    parent = ak.where(mother >= 0, particle[ak.where(mother >= 0, mother, 0)], 0)
    selected = (particle == 32) & (parent == 35)
    if len(gen) != n or not ak.all(ak.num(gen.GenPart_pt[selected], axis=1) == 2):
        raise ValueError(f'Expected {n} events with two direct dark photons in {url}.')
    momenta = np.stack([ak.to_numpy(gen[k][selected])
                        for k in ('GenPart_pt', 'GenPart_eta', 'GenPart_phi')], axis=-1)
    assert np.isfinite(momenta).all(), url
    return [hashlib.sha256(np.asarray(sorted(tuple(row) for row in pair),
                                     dtype='<f4').tobytes()).hexdigest()
            for pair in momenta]


def check_independence(manifest, inventory, census, output):
    """Check every old file at each new point and write coverage and overlap counts."""
    new = defaultdict(set)
    with manifest.open(newline='') as handle:
        for row in csv.DictReader(handle):
            values = fingerprints(row['reference'], int(row['expected']))
            digest = hashlib.sha256(''.join(sorted(values)).encode()).hexdigest()
            assert digest == row['gen_momenta_sha256'], row['tag']
            assert len(values) == len(set(values)) and not new[row['sample']].intersection(values)
            new[row['sample']].update(values)

    with inventory.open(newline='') as handle:
        expected = {r['sample']: r for r in csv.DictReader(handle) if r['sample'] in new}
    assert expected.keys() == new.keys() and new
    eos_to_sample = {
        r['gridpack'].removesuffix('_gridpack.tar.xz') + '_ctau-' + r['ctau_mm'].replace('.', 'p'):
        sample for sample, r in expected.items()
    }
    by_sample = defaultdict(list)
    with gzip.open(census, 'rt', newline='') as handle:
        for row in csv.DictReader(handle):
            if row['era'] == '2024' and row['sample'] in eos_to_sample:
                by_sample[eos_to_sample[row['sample']]].append((row['url'], int(row['events'])))

    results = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for sample, inputs in sorted(by_sample.items()):
            point = expected[sample]
            assert len(set(url for url, _ in inputs)) == len(inputs) == int(point['nano_files'])
            assert sum(n for _, n in inputs) == int(point['nano_events'])
            old = set()
            for values in pool.map(fingerprints, (url for url, _ in inputs), (n for _, n in inputs)):
                old.update(values)
            overlap = new[sample].intersection(old)
            result = dict(sample=sample, fresh_unique=len(new[sample]),
                          old_files=len(inputs), old_events=int(point['nano_events']),
                          old_unique=len(old), fresh_old_overlap=len(overlap))
            results.append(result)
            print(result, flush=True)
    assert {row['sample'] for row in results} == new.keys()
    with output.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)
    if any(row['fresh_old_overlap'] for row in results):
        raise ValueError(f'Found shared fresh and old generator-momentum hashes in {output}.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'inventory', 'census', 'output'):
        parser.add_argument(name, type=Path)
    check_independence(**vars(parser.parse_args()))
