# -----------------------------------------------------------------------------
# collect.py
# Verify the merged matched-signal outputs and compare the two formats before
# luminosity scaling.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import sys

import awkward as ak
from coffea.util import load
import numpy as np
from sidm import BASE_DIR
from sidm.studies.run3_task3.paired.trace_pileup import decode_chunk
from sidm.tools.utilities import get_lumixs_weight

sys.path.insert(0, str(Path(BASE_DIR) / 'studies/limit_plotting'))
from sidm.studies.limit_plotting import shape_tools

shape_tools.dt.use_campaign('systematics_v4')
VARIATIONS = ('uncorrected', 'nominal', 'pileupUp', 'pileupDown')
CHANNELS = ('SR_4mu', 'SR_2mu2e')
FORMATS = {'reference': 'EXONanoAOD', 'rebuilt': 'MiniAOD_made'}


def read_csv(path):
    """Read one of the saved raw campaign tables."""
    with path.open() as handle:
        return list(csv.DictReader(handle))


def save_csv(path, rows):
    """Write a table in the result directory."""
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pass_region(row, ch, plane):
    """Return the nominal A/B/C/D region for one traced histogram entry."""
    cuts = shape_tools.NOMINAL
    if row['ljlj_mass'] < cuts.mass_floor or row['disp0'] >= cuts.pixel_hit_max:
        return None
    if ch == 'SR_4mu' and row['disp1'] >= cuts.pixel_hit_max:
        return None
    if ch == 'SR_2mu2e' and row['disp1'] < cuts.lost_hit_min:
        return None
    iso0 = row['iso0'] < cuts.iso_cut
    iso1 = row['iso1'] < cuts.iso_other
    dphi = row['abs_dphi'] >= cuts.dphi_cut
    if plane == 'iso_iso':
        if not dphi:
            return None
        second = iso1
    else:
        if not iso1:
            return None
        second = dphi
    return int(not iso0) + 2 * int(not second)


def event_id(row):
    """Decode the chunk-scoped CMS event identity saved by the worker."""
    chunk = decode_chunk(row['chunk'])
    return chunk, int(row['run']), int(row['lumi']), int(row['event'])


def logical_path(path):
    """Compare alternate access methods for the same EOS logical file."""
    return '/store/' + path.split('/store/', 1)[1] if '/store/' in path else path


def coverage_groups(path):
    """Map both format paths to the declared point, sample and event counts."""
    groups = defaultdict(list)
    by_path = {}
    chunk_keys = set()
    for row in read_csv(path):
        point = row['point']
        sample = row.get('sample') or point
        chunk = row['chunk']
        key = (point, chunk)
        if key in chunk_keys:
            raise ValueError(f'Duplicate coverage row for {key}')
        chunk_keys.add(key)
        for route, label in FORMATS.items():
            path = row[label]
            if path in by_path:
                raise ValueError(f'Duplicate input file {path}')
            by_path[path] = (point, chunk, int(row['events']))
            groups[route, sample].append(path)
    if not groups:
        raise ValueError('The coverage CSV has no input rows.')
    return groups, by_path


def check_merged(args):
    """Check the actual merged output, including every shape bin and selected ID."""
    groups, by_path = coverage_groups(args.coverage)
    raw = defaultdict(set)
    raw_cuts = {}
    if args.raw_benchmark:
        for r in read_csv(args.raw_benchmark / 'selected-event-ids.csv'):
            key = r['point'], r['format'], r['channel'], r['selection']
            raw[key].add((r['chunk'], int(r['run']), int(r['luminosityBlock']), int(r['event'])))
        raw_cuts = {(r['point'], r['channel'], r['cut']): r
                    for r in read_csv(args.raw_benchmark / 'cutflows.csv')}
    output = defaultdict(list)
    entries = defaultdict(dict)
    for (route, sample), paths in sorted(groups.items()):
        point, = {by_path[f][0] for f in paths}
        label = FORMATS[route]
        chunks = {by_path[f][1] for f in paths}
        num = sum(by_path[f][2] for f in paths)
        local = args.merged / route / f'{sample}.coffea'
        wrapped = load(str(local))
        if 'processed' in wrapped:
            processed = {getattr(work, 'filename', work) for work in wrapped['processed']}
            assert {logical_path(path) for path in processed} == {logical_path(path) for path in paths}, local
        merged = wrapped['out'][sample] if 'out' in wrapped else wrapped[sample]
        meta = merged['metadata']
        assert meta['is_data'] == {False} and meta['year'] == {'2024'}
        assert meta['production'] == {'run3_v2'} and meta['corrections'] == {'pileup'}
        assert meta['n_evts'] == meta['scaled_sum_weights'] == num
        all_pu = meta['scaled_sum_weights_corrected']['pileup']
        assert np.isfinite(all_pu) and all_pu > 0
        scale = get_lumixs_weight(sample, '2024', num, 'run3_v2')
        output['coverage'].append(dict(point=point, format=label, files=len(paths),
                                       generated=num, sumw_pileup=all_pu, ordinary_scale=scale))
        for channel in CHANNELS:
            key = dict(point=point, channel=channel, format=label)
            trace = merged['debug']['0.4'][channel]
            category = ak.to_list(trace['category'].value)
            cube = ak.to_list(trace['cube_' + channel.removeprefix('SR_')].value)
            ids = {event_id(r) for r in category}
            assert len(ids) == len(category)
            assert all(i[0] in chunks for i in ids)
            if args.raw_benchmark:
                assert ids == {i for i in raw[point, route, channel, 'category'] if i[0] in chunks}
            cube_ids = {event_id(r) for r in cube}
            assert cube_ids <= ids and len(cube_ids) == len(cube)
            flow = merged['cutflow'][channel]
            for r in category:
                assert r['uncorrected'] == 1 and np.isclose(r['only_pileup'],r['nominal'])
                assert all(np.isfinite(r[v]) for v in VARIATIONS)
            for index, (cut, row) in enumerate(flow.rows.items()):
                values = flow.variation_yields(cut)
                assert np.isclose(values['uncorrected'] / scale, row['raw'], rtol=1e-6)
                if args.raw_benchmark and args.check_raw_cutflows:
                    assert row['raw'] == int(raw_cuts[point, channel, cut][label])
                output['cutflows'].append(dict(**key, cut_index=index, cut=cut, raw=row['raw'],
                                               **{v: values[v] / scale for v in VARIATIONS}))
            for v in VARIATIONS:
                np.testing.assert_allclose(sum(r[v] for r in category),
                                           flow.variation_yields()[v] / scale, rtol=1e-6)
            cube_by_id = {event_id(r): r for r in cube}
            region_for_id = defaultdict(dict)
            for plane in shape_tools.PLANES:
                in_region = defaultdict(list)
                for r in cube:
                    region = pass_region(r, channel, plane)
                    if region is not None:
                        in_region[region].append(r)
                        region_for_id[event_id(r)][plane] = 'ABCD'[region]
                a_ids = {event_id(r) for r in in_region[0]}
                if args.raw_benchmark:
                    assert a_ids == {i for i in raw[point,route,channel,'region_A'] if i[0] in chunks}
                for v in VARIATIONS:
                    shapes = shape_tools.region_shapes_6d(merged, channel, plane, sample_name=sample, syst=v)
                    assert set(shapes) == {0,1,2,3}
                    for region, shape in shapes.items():
                        trace_rows = in_region[region]
                        edges = np.asarray(shape.edges)
                        trace_w = np.asarray([r[v] for r in trace_rows])
                        mass = [min(r['ljlj_mass'], edges[-1]) for r in trace_rows]
                        expected_w = np.histogram(mass, bins=edges, weights=trace_w)[0]
                        expected_w2 = np.histogram(mass, bins=edges, weights=trace_w**2)[0]
                        np.testing.assert_allclose(shape.sumw / scale, expected_w, rtol=2e-6, atol=1e-8)
                        np.testing.assert_allclose(shape.sumw2 / scale**2, expected_w2, rtol=2e-6, atol=1e-8)
                        region_name = 'ABCD'[region]
                        entries[point, channel, plane, region_name, v, route] = {
                            event_id(r): r[v] for r in trace_rows
                        }
                        output['regions'].append(dict(**key, plane=plane, region=region_name,
                            variation=v, raw=len(trace_rows), sumw=shape.sumw.sum()/scale,
                            sumw2=shape.sumw2.sum()/scale**2))
                        for i in range(len(shape.sumw)):
                            output['mass-shapes'].append(dict(**key, plane=plane, region=region_name,
                                variation=v, low=edges[i], high=edges[i+1], sumw=shape.sumw[i]/scale,
                                sumw2=shape.sumw2[i]/scale**2))
            for r in category:
                identity = event_id(r)
                chunk, run, lumi, event = identity
                regions = {p: region_for_id[identity].get(p, '') for p in shape_tools.PLANES}
                assert (regions['iso_dphi']=='A') == (regions['iso_iso']=='A')
                coordinates = cube_by_id.get(identity, {})
                output['selected-ids'].append(dict(**key, chunk=chunk, run=run,
                    luminosityBlock=lumi, event=event, region_A=regions['iso_dphi']=='A', **regions,
                    **{k:coordinates.get(k,'') for k in
                       ('iso0','iso1','disp0','disp1','abs_dphi','ljlj_mass')},
                    **{v:r[v] for v in VARIATIONS}))
    for r in output['regions']:
        if r['format'] != 'EXONanoAOD':
            continue
        key = tuple(r[k] for k in ('point','channel','plane','region','variation'))
        a,b = (entries[(*key,route)] for route in FORMATS)
        diffs = [b.get(i,0)-a.get(i,0) for i in a.keys() | b.keys()]
        output['paired-differences'].append(dict(zip(('point','channel','plane','region','variation'),key),
            EXO_only=len(a.keys()-b.keys()), Mini_only=len(b.keys()-a.keys()),
            common=len(a.keys() & b.keys()), delta=sum(diffs), paired_mc_error=np.linalg.norm(diffs)))
    args.out.mkdir(parents=True, exist_ok=True)
    output.setdefault('selected-ids', [])
    for name, rows in output.items():
        if name == 'selected-ids' and not rows:
            with (args.out / 'selected-ids.csv').open('w', newline='') as handle:
                csv.writer(handle).writerow(('point', 'channel', 'format', 'chunk', 'run',
                    'luminosityBlock', 'event', 'region_A', *shape_tools.PLANES,
                    'iso0', 'iso1', 'disp0', 'disp1', 'abs_dphi', 'ljlj_mass', *VARIATIONS))
        else:
            save_csv(args.out / f'{name}.csv', rows)
    print(f'Passed {len(groups)} merged files. Each mass bin and variance in both planes and all'
          f' four weight choices agrees with event traces.')
    if args.raw_benchmark:
        print('Raw category and A IDs reproduced.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coverage', type=Path)
    parser.add_argument('merged', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--raw-benchmark', type=Path)
    parser.add_argument('--check-raw-cutflows', action='store_true')
    check_merged(parser.parse_args())
