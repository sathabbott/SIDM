# -----------------------------------------------------------------------------
# collect.py
# Pair simulated chunks by their registered files and compare selected event IDs.
# -----------------------------------------------------------------------------
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import yaml
from coffea.util import load


def save_csv(path, columns, rows):
    """Write the complete table, including the header for a zero-migration table."""
    with path.open('w', newline='') as out:
        writer = csv.writer(out)
        writer.writerow(columns)
        writer.writerows(rows)


def lfn(path):
    """Normalize worker and catalog paths to the EOS logical filename."""
    return '/store/' + path.split('/store/', 1)[1]


def collect(catalog, eos, out, pilot=False):
    """Require full matched coverage, then compare every count and selected key."""
    sections = yaml.safe_load(catalog.read_text())
    versions = {'reference': 'exoNanoAOD_v2', 'rebuilt': 'miniaod_ws20'}
    records = {}
    looked_up = {}
    for route, version in versions.items():
        section = sections[version]
        expected = {}
        for sample, entry in section['samples'].items():
            twins = sections[versions['rebuilt']]['samples'][sample]['files']
            assert len(twins) == len(entry['files'])
            for file, twin in zip(entry['files'], twins):
                tag = Path(twin).stem
                point, chunk = tag.split('_')
                if pilot and (point not in ('Ob', 'Od') or chunk != 's000'):
                    continue
                path = lfn(section['path'] + entry['path'] + file)
                assert path not in expected and (route, point, chunk) not in looked_up
                assert route != 'reference' or file.endswith('_2024_' + chunk + '.root')
                expected[path] = (point, chunk, sample)
                looked_up[route, point, chunk] = path
        assert len(expected) == (2 if pilot else 52)
        directory = eos / route / 'chunks'
        for shard in sorted(directory.glob('*.coffea')):
            result = load(shard)
            assert result['catalog'] == catalog.name + ':' + version
            assert result['metadata']['ntuple_format'] == section['ntuple_format']
            for rec in result['chunks']:
                point, chunk, sample = expected.pop(lfn(rec['path']))
                assert sample == result['sample'] and (route, point, chunk) not in records
                records[route, point, chunk] = rec
        assert not expected, (route, sorted(expected))
    yields = defaultdict(Counter)
    flows = defaultdict(Counter)
    coverage, selected, changes = [], [], []
    total_inputs = 0
    for _, point, chunk in sorted(k for k in records if k[0] == 'reference'):
        ref = records['reference', point, chunk]
        mini = records['rebuilt', point, chunk]
        ids = ref['input_ids']
        assert ids == mini['input_ids'] and len(ids) == len(set(ids))
        assert len(ids) == (200 if chunk.startswith('h') else 500)
        total_inputs += len(ids)
        coverage.append((point, chunk, len(ids), ref['path'], mini['path']))
        for channel in ('SR_4mu', 'SR_2mu2e'):
            a, b = [f['selections'][channel] for f in (ref, mini)]
            assert list(a['cutflow']) == list(b['cutflow'])
            for idx, cut in enumerate(a['cutflow']):
                c = flows[point, channel, idx, cut]
                c['reference'] += a['cutflow'][cut]
                c['rebuilt'] += b['cutflow'][cut]
            for stage in ('category', 'region_A'):
                first, second = set(a[stage]), set(b[stage])
                missing, added = sorted(first - second), sorted(second - first)
                y = yields[point, channel, stage]
                y.update(dict(inputs=len(ids), reference=len(first), rebuilt=len(second),
                              lost=len(missing), gained=len(added)))
                for direction, entries in (('EXO only', missing), ('Mini only', added)):
                    changes.extend((point, chunk, channel, stage, direction, *key) for key in entries)
                for route, entries in (('reference', first), ('rebuilt', second)):
                    selected.extend((point, chunk, channel, stage, route, *key) for key in sorted(entries))
    assert (len(records), total_inputs, len(yields)) == ((4, 1000, 8) if pilot else (104, 22400, 32))
    out.mkdir(exist_ok=True)
    save_csv(out / 'coverage.csv', ['point','chunk','events','EXONanoAOD','MiniAOD_made'], coverage)
    save_csv(out / 'raw-yields.csv', ['point','channel','selection','inputs','EXONanoAOD','MiniAOD_made','EXO_only','Mini_only'],
             [(*k, v['inputs'], v['reference'], v['rebuilt'], v['lost'], v['gained']) for k,v in sorted(yields.items())])
    save_csv(out / 'cutflows.csv', ['point','channel','cut_index','cut','EXONanoAOD','MiniAOD_made'],
             [(*k, v['reference'], v['rebuilt']) for k,v in sorted(flows.items())])
    fields = ['point','chunk','channel','selection','format','run','luminosityBlock','event']
    save_csv(out / 'differing-event-ids.csv', fields, changes)
    save_csv(out / 'selected-event-ids.csv', fields, selected)
    print(f'{len(coverage)} matched pairs, {total_inputs} events per format, {len(changes)} stage-specific differences')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'eos', 'out'):
        cli.add_argument(name, type=Path)
    cli.add_argument("--pilot", action="store_true")
    args = cli.parse_args()
    collect(args.catalog, args.eos, args.out, args.pilot)
