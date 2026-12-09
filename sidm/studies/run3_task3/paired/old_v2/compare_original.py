# -----------------------------------------------------------------------------
# compare_original.py
# Compare the saved Stage 1 yields and mass bins with exact old v2 points.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
import math
from pathlib import Path

from sidm.tools.utilities import get_lumi

from sidm.studies.run3_task3.regeneration.paired.compare_grid import compare
from sidm.studies.run3_task3.regeneration.paired.compare_mass import compare_mass
from sidm.studies.run3_task3.paired.old_v2.csv_tables import read, write


def compare_original(stage_one, grid, ranks, work):
    """Apply the verified independent method and describe any dependent point."""
    mapping = {r['point']: r['sample'] for r in read(work / 'point-map.csv')}
    independence = {r['sample']: r for r in read(work / 'independence.csv')}
    assert set(independence) == set(mapping.values())
    independent = {s for s, r in independence.items() if int(r['fresh_old_overlap']) == 0
                   and int(r['old_events']) == int(r['old_unique'])}
    results = work / 'results'
    results.mkdir(exist_ok=True)
    all_rows = {}
    for name in ('coverage', 'regions', 'mass-shapes'):
        rows = read(stage_one / f'{name}.csv')
        for row in rows:
            row['point'] = mapping[row['point']]
        all_rows[name] = rows
        write(results / f'{name}.csv', [r for r in rows if r['point'] in independent],
              list(rows[0]))
    inventory = grid / 'sample-inventory.csv'
    coverage = [grid / f'{batch}-results' / 'grid-coverage.csv' for batch in ('small','large')]
    yields = [grid / f'{batch}-results' / 'grid-yields.csv' for batch in ('small','large')]
    if independent:
        compare(results, inventory, work / 'independence.csv', coverage, yields)
        compare_mass(results, work / 'independence.csv', inventory, work / 'old-v2-mass-shapes.csv')
    if independent != set(independence):
        for name in ('regions', 'mass-shapes'):
            write(results / f'dependent-{name}.csv',
                  [r for r in all_rows[name] if r['point'] not in independent])

    exposure_fb = get_lumi('2024') / 1000
    old = {(r['sample'], r['reconstructed_channel']): r for r in read(ranks)}
    denominators = {(r['point'], r['format']): int(r['generated']) for r in all_rows['coverage']}
    original = {sample: point for point, sample in mapping.items()}
    by_channel = defaultdict(dict)
    exact = {}
    nominal = {}
    if independent:
        for row in read(results / 'independent-v2-comparison.csv'):
            if row['region'] != 'A':
                continue
            key = row['sample'], row['channel'], row['format']
            if row['variation'] == 'uncorrected':
                exact[key] = row['raw_fisher_p']
            elif row['variation'] == 'nominal':
                nominal[key] = row
    for row in all_rows['regions']:
        if (row['plane'], row['region'], row['variation']) != ('iso_dphi', 'A', 'nominal'):
            continue
        sample, channel, fmt = row['point'], row['channel'], row['format']
        v2 = old[sample,channel]
        key = original[sample], channel
        if not by_channel[key]:
            by_channel[key].update(point=original[sample], sample=sample,
                                   generated_channel=v2['generated_channel'],
                                   reconstructed_channel=channel,
                                   old_generated=int(v2['generated_events']),
                                   old_region_A=int(v2['selected_count']),
                                   old_raw_efficiency=float(v2['raw_efficiency']),
                                   old_nominal_events_per_fb=float(v2['nominal_events_per_fb']),
                                   old_raw_rank=int(v2['rank_raw']),
                                   old_nominal_rank=int(v2['rank_nominal']),
                                   old_new_kinematic_overlap=int(independence[sample]['fresh_old_overlap']),
                                   independent=sample in independent)
        fields = by_channel[key]
        prefix = 'EXO' if fmt == 'EXONanoAOD' else 'Mini'
        n = denominators[sample,fmt]
        count = int(row['raw'])
        fields[f'{prefix}_generated'] = n
        fields[f'{prefix}_region_A'] = count
        fields[f'{prefix}_raw_efficiency'] = count / n
        fields[f'{prefix}_nominal_events_per_fb'] = float(row['sumw']) * exposure_fb / n
        lookup = sample, channel, fmt
        fields[f'{prefix}_exact_raw_p'] = exact.get(lookup, '')
        fields[f'{prefix}_nominal_pull'] = nominal.get(lookup, {}).get('difference_over_mc_error','')
    write(work / 'region-A-ranks.csv', [r for _, r in sorted(by_channel.items())])

    if independent:
        # The old and new mass tables should integrate back to the verified rates.
        bins = defaultdict(lambda: [0.,0.])
        for row in read(results / 'independent-v2-mass-comparison.csv'):
            if row['plane'] == 'iso_dphi':
                key = tuple(row[k] for k in ('sample','reconstructed_channel','region','format','weight'))
                bins[key][0] += float(row['new_rate'])
                bins[key][1] += float(row['old_rate'])
        for row in read(results / 'independent-v2-comparison.csv'):
            key = tuple(row[k] for k in ('sample','channel','region','format','variation'))
            for total, column in zip(bins[key], ('new_yield_over_generated','old_yield_over_generated')):
                assert math.isclose(total,float(row[column]),rel_tol=1e-9,abs_tol=1e-12), key
        print('Independent old and original mass bins integrate to their verified region rates.')
    print(f'Rank/efficiency table covers all 8 exact samples. Independent: {len(independent)}.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('stage_one', 'grid', 'ranks', 'work'):
        parser.add_argument(name, type=Path)
    compare_original(**vars(parser.parse_args()))
