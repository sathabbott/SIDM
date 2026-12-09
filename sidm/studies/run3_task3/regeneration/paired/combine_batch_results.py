# -----------------------------------------------------------------------------
# combine_batch_results.py
# Join the verified disjoint point-level batch01 results without rerunning jobs.
# -----------------------------------------------------------------------------
import argparse
from collections import Counter
import csv
from pathlib import Path

TABLES = {
    'coverage.csv': ('point', 'format'),
    'cutflows.csv': ('point', 'format', 'channel', 'cut_index'),
    'regions.csv': ('point', 'format', 'channel', 'plane', 'region', 'variation'),
    'mass-shapes.csv': ('point', 'format', 'channel', 'plane', 'region', 'variation', 'low'),
    'paired-differences.csv': ('point', 'channel', 'plane', 'region', 'variation'),
    'selected-ids.csv': ('point', 'format', 'channel', 'chunk', 'run', 'luminosityBlock', 'event'),
    'selected-id-migrations.csv': ('point', 'format', 'channel', 'selection', 'chunk',
                                   'run', 'luminosityBlock', 'event'),
    'region-a-disagreement.csv': ('point', 'channel'),
}
FORMATS = {'EXONanoAOD', 'MiniAOD_made'}


def read(path):
    """Read the CSV schema and rows, including a header-only migration table."""
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle)
        return reader.fieldnames, list(reader)


def write(path, header, rows):
    """Write the joined rows in a new file."""
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)


def join_tables(first, second, name, key, scope):
    """Check both schemas and exact point ownership before joining rows."""
    header, left = read(first / name)
    next_header, right = read(second / name)
    assert header == next_header, name
    for rows, allowed in zip((left, right), scope):
        for row in rows:
            assert row[key[0]] in allowed, (name, row)
    joined = left + right
    assert len({tuple(row[k] for k in key) for row in joined}) == len(joined), name
    return header, joined


def combine(manifest, completed_manifest, last_manifest, work, last_work):
    """Validate each verified campaign against the full manifest and assemble results."""
    _, full = read(manifest)
    _, left = read(completed_manifest)
    _, right = read(last_manifest)
    scope = tuple({r['sample'] for r in rows} for rows in (left, right))
    assert tuple(map(len, scope)) == (7, 1) and not (scope[0] & scope[1])
    assert (len(left), len(right)) == (33, 6)
    assert len({r['tag'] for r in full}) == len(full) == len(left + right) == 39
    assert {r['tag']: r for r in full} == {r['tag']: r for r in left + right}
    expected = Counter()
    files = Counter()
    for row in full:
        expected[row['sample']] += int(row['expected'])
        files[row['sample']] += 1
    assert sum(expected.values()) == 7800

    original = work / 'results-completed'
    last = last_work / 'results'
    ready = {name: join_tables(original, last, name, key, scope)
             for name, key in TABLES.items()}
    _, coverage = ready['coverage.csv']
    assert {(r['point'], r['format']) for r in coverage} == {
        (p, fmt) for p in expected for fmt in FORMATS}
    for row in coverage:
        assert int(row['generated']) == expected[row['point']]
        assert int(row['files']) == files[row['point']]

    independence_header, early = read(work / 'independence-completed.csv')
    final_header, late = read(last_work / 'independence.csv')
    assert independence_header == final_header
    assert ({r['sample'] for r in early}, {r['sample'] for r in late}) == scope
    independence = early + late
    assert len(independence) == 8 and sum(int(r['old_events']) for r in independence) == 408000
    for row in independence:
        assert int(row['fresh_unique']) == expected[row['sample']]
        assert int(row['old_unique']) == int(row['old_events'])
        assert int(row['fresh_old_overlap']) == 0
    plot_header, plot_rows = join_tables(work, last_work, 'plot-settings.csv', ('point',), scope)
    assert {r['point'] for r in plot_rows} == set(expected)

    output = work / 'results'
    output.mkdir()
    for name, (header, rows) in ready.items():
        write(output / name, header, rows)
    write(work / 'independence.csv', independence_header, independence)
    write(work / 'combined-plot-settings.csv', plot_header, plot_rows)
    print('Joined the seven- and one-sample verified analyses to 39 disjoint pairs and 7,800 events.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('manifest', 'completed_manifest', 'last_manifest', 'work', 'last_work'):
        parser.add_argument(name, type=Path)
    combine(**vars(parser.parse_args()))
