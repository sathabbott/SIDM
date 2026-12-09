# -----------------------------------------------------------------------------
# prepare.py
# Match the original Stage 1 point keys to the exact v2 inventory samples.
# -----------------------------------------------------------------------------
import argparse
from collections import Counter
from decimal import Decimal
from pathlib import Path

from sidm.studies.run3_task3.paired.old_v2.csv_tables import read, write


def prepare(pileup, normalization, original_files, inventory, output):
    """Reconcile exact generated topologies, masses, lifetimes and file totals."""
    fields = ('mB_GeV', 'mZd_GeV', 'ctau_mm')
    old = {(r['generated_channel'], *(Decimal(r[k]) for k in fields)): r
           for r in read(inventory)}
    mapping = {}
    for row in read(normalization):
        key = row['generated'], *(Decimal(row[k]) for k in fields)
        sample = old[key]['sample']
        assert mapping.get(row['point'], sample) == sample
        mapping[row['point']] = sample
    assert set(mapping) == {f'O{letter}' for letter in 'abcdefgh'}
    assert len(set(mapping.values())) == 8

    manifest = []
    original_counts = Counter()
    for row in read(original_files):
        sample = mapping[row['point']]
        expected = int(row['events'])
        manifest.append(dict(point=row['point'], sample=sample, chunk=row['chunk'],
                             expected=expected, reference=row['EXONanoAOD']))
        original_counts[sample] += expected
    assert len(manifest) == len({(r['sample'],r['chunk']) for r in manifest}) == 52
    assert len({r['reference'] for r in manifest}) == 52
    assert sum(original_counts.values()) == 22400
    for row in read(pileup / 'coverage.csv'):
        assert original_counts[mapping[row['point']]] == int(row['generated'])

    output.mkdir(parents=True, exist_ok=True)
    write(output / 'point-map.csv',
          [dict(point=point, sample=sample) for point, sample in sorted(mapping.items())])
    write(output / 'original-inputs.csv', manifest)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('pileup', 'normalization', 'original_files', 'inventory', 'output'):
        parser.add_argument(name, type=Path)
    prepare(**vars(parser.parse_args()))
