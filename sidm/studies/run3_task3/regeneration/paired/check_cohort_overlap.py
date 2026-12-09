# -----------------------------------------------------------------------------
# check_cohort_overlap.py
# Check for shared generator events before pooling two verified simulation cohorts.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from pathlib import Path

from check_independence import fingerprints


def by_sample(manifest):
    """Read the chunk rows from the verified three-tier manifest."""
    points = defaultdict(list)
    with manifest.open(newline='') as handle:
        for row in csv.DictReader(handle):
            points[row['sample']].append(row)
    return points


def collect(pool, rows):
    """Map each verified fingerprint to a particular chunk and zero-based entry."""
    result = {}
    for row, values in zip(rows, pool.map(fingerprints,
                            (r['reference'] for r in rows),
                            (int(r['expected']) for r in rows))):
        digest = hashlib.sha256(''.join(sorted(values)).encode()).hexdigest()
        assert digest == row['gen_momenta_sha256'], row['tag']
        for entry, value in enumerate(values):
            assert value not in result, (row['tag'], entry)
            result[value] = row['chunk'], entry
    return result


def check(first, second, output):
    """Record exact generator intersections at each common sample."""
    earlier, later = by_sample(first), by_sample(second)
    common = earlier.keys() & later.keys()
    assert common, (first, second)
    summary, overlaps = [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for sample in sorted(common):
            a, b = collect(pool, earlier[sample]), collect(pool, later[sample])
            repeated = a.keys() & b.keys()
            for fingerprint in sorted(repeated):
                overlaps.append([sample, *a[fingerprint], *b[fingerprint], fingerprint])
            summary.append([sample, len(a), len(b), len(repeated)])
    with output.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['sample', 'first_generated', 'second_generated', 'overlap'])
        writer.writerows(summary)
    if overlaps:
        details = output.with_name(f'{output.stem}-events.csv')
        with details.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['sample', 'first_chunk', 'first_entry', 'second_chunk',
                             'second_entry', 'fingerprint'])
            writer.writerows(overlaps)
        raise ValueError(f'Found {len(overlaps)} repeated generator events. See {details}.')
    print(f'No generator-momentum overlaps across {len(common)} common samples.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('first', 'second', 'output'):
        parser.add_argument(name, type=Path)
    check(**vars(parser.parse_args()))
