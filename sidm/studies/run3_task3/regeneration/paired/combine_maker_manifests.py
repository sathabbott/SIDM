# -----------------------------------------------------------------------------
# combine_maker_manifests.py
# Reconcile the independently verified maker lists with the complete tier list.
# -----------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path

MAKER_FIELDS = ('maker_read', 'maker_written', 'rebuilt_bytes', 'rebuilt_adler32')


def read(path):
    """Load a verified three-tier or four-tier manifest."""
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def combine(tiers, output, maker_manifests):
    """Require disjoint maker results and preserve the complete tier list order."""
    full = read(tiers)
    assert len(full) == len({row['tag'] for row in full}) == 39
    assert sum(int(row['expected']) for row in full) == 7800

    made = {}
    counts = []
    for manifest in maker_manifests:
        rows = read(manifest)
        counts.append(len(rows))
        for row in rows:
            tag = row['tag']
            if tag in made:
                raise ValueError(f'Repeated maker output for {tag} in {manifest}.')
            made[tag] = row
    assert sorted(counts) == [1, 38], counts
    assert made.keys() == {row['tag'] for row in full}
    assert len({row['rebuilt'] for row in made.values()}) == 39

    for row in full:
        product = made[row['tag']]
        mismatch = [key for key, value in row.items() if product.get(key) != value]
        if mismatch:
            raise ValueError(f'{row["tag"]}: maker receipt differs from the verified tiers in {mismatch}.')
        assert int(row['expected']) == int(product['maker_read']) == int(product['maker_written'])
        assert int(product['rebuilt_bytes']) > 0
        row.update({key: product[key] for key in MAKER_FIELDS})
    with output.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=full[0])
        writer.writeheader()
        writer.writerows(full)
    print('Reconciled the disjoint 38- and 1-chunk maker lists to 39 verified pairs and 7,800 events.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tiers', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('maker_manifests', type=Path, nargs=2)
    combine(**vars(parser.parse_args()))
