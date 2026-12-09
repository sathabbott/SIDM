# -----------------------------------------------------------------------------
# check_overlap.py
# Identify common generator events in Stage 1 and each exact old v2 sample.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from pathlib import Path

from sidm.studies.run3_task3.regeneration.paired.check_independence import fingerprints
from sidm.studies.run3_task3.paired.old_v2.csv_tables import read, write


def check(manifest, inventory, census, output):
    """Read the old census in full for these eight exact samples and record matches."""
    by_sample = defaultdict(list)
    for row in read(manifest):
        by_sample[row['sample']].append(row)
    points = {r['sample']: r for r in read(inventory) if r['sample'] in by_sample}
    assert points.keys() == by_sample.keys()
    eos_to_sample = {
        row['gridpack'].removesuffix('_gridpack.tar.xz') + '_ctau-' + row['ctau_mm'].replace('.', 'p'):
        sample for sample, row in points.items()
    }
    old_files = defaultdict(list)
    with gzip.open(census, 'rt', newline='') as handle:
        for row in csv.DictReader(handle):
            if row['era'] == '2024' and row['sample'] in eos_to_sample:
                old_files[eos_to_sample[row['sample']]].append((row['url'], int(row['events'])))

    coverage, matches, receipts = [], [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for sample, original in sorted(by_sample.items()):
            recent = {}
            for row, hashes in zip(original, pool.map(fingerprints,
                                      (r['reference'] for r in original),
                                      (int(r['expected']) for r in original))):
                receipts.append(dict(**row, gen_momenta_sha256=hashlib.sha256(
                    ''.join(sorted(hashes)).encode()).hexdigest()))
                for entry, hash_value in enumerate(hashes):
                    assert hash_value not in recent, (sample, row['chunk'], entry)
                    recent[hash_value] = (row['chunk'], entry, row['reference'])
            files = old_files[sample]
            point = points[sample]
            assert len(set(url for url, _ in files)) == len(files) == int(point['nano_files'])
            old_events = sum(n for _, n in files)
            assert old_events == int(point['nano_events'])
            old_unique = set()
            for (url, n), hashes in zip(files, pool.map(
                    fingerprints, (url for url, _ in files), (n for _, n in files))):
                assert len(hashes) == n
                old_unique.update(hashes)
                for index, hash_value in enumerate(hashes):
                    if hash_value in recent:
                        chunk, entry, reference = recent[hash_value]
                        matches.append(dict(sample=sample, original_chunk=chunk,
                                            original_entry=entry, original_file=reference,
                                            old_entry=index, old_file=url, fingerprint=hash_value))
            row = dict(sample=sample, original_files=len(original), fresh_unique=len(recent),
                       old_files=len(files), old_events=old_events, old_unique=len(old_unique),
                       fresh_old_overlap=len(recent.keys() & old_unique))
            coverage.append(row)
            print(row, flush=True)
    write(output / 'independence.csv', coverage)
    write(output / 'source-fingerprints.csv', receipts)
    write(output / 'overlaps.csv', matches, ('sample', 'original_chunk', 'original_entry',
          'original_file', 'old_entry', 'old_file', 'fingerprint'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'inventory', 'census', 'output'):
        parser.add_argument(name, type=Path)
    check(**vars(parser.parse_args()))
