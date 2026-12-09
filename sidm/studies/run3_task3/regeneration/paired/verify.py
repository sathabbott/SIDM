# -----------------------------------------------------------------------------
# verify.py
# Reconcile the fresh paired collector's merged input ranges and event IDs.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from coffea.util import load
import numpy as np
from scipy.stats import binomtest
import uproot


def read_csv(path):
    """Read a verified manifest or campaign output table."""
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def store_path(url):
    """Compare file identities through their EOS logical paths."""
    return '/store/' + str(url).split('/store/', 1)[1]


def verified_ids(row):
    """Read the paired source identities and check both generator-weight moments."""
    for fmt in ('reference', 'rebuilt'):
        with uproot.open(row[fmt], timeout=60) as root:
            events = root['Events'].arrays(
                ['run', 'luminosityBlock', 'event', 'genWeight'], library='np')
        keys = sorted((int(run), int(lumi), int(event)) for run, lumi, event in
                      zip(events['run'], events['luminosityBlock'], events['event']))
        assert len(keys) == len(set(keys)) == int(row['expected']), (row['tag'], fmt)
        assert hashlib.sha256(json.dumps(keys).encode()).hexdigest() == (
            row['event_id_sha256']), (row['tag'], fmt)
        assert np.all(events['genWeight'] == 1), (row['tag'], fmt)
    return {(row['chunk'], *key) for key in keys}


def report_disagreement_precision(results):
    """Give the exact 95% upper bound on discordance within the region-A union."""
    with (results / 'region-a-disagreement.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['point', 'channel', 'EXO_only', 'Mini_only', 'common',
                         'selected_union', 'disagreement_fraction', 'disagreement_95_upper'])
        for row in read_csv(results / 'paired-differences.csv'):
            if (row['plane'], row['region'], row['variation']) != ('iso_dphi', 'A', 'uncorrected'):
                continue
            exo, mini, common = (int(row[k]) for k in ('EXO_only', 'Mini_only', 'common'))
            union = exo + mini + common
            fraction, upper = '', ''
            if union:
                fraction = (exo + mini) / union
                result = binomtest(exo + mini, union, alternative='less')
                upper = result.proportion_ci(confidence_level=.95, method='exact').high
            writer.writerow([row['point'], row['channel'], exo, mini, common, union,
                             fraction, upper])


def verify(manifest, results, eos):
    """Verify complete processed-file ranges and source membership of selected IDs."""
    inputs = {}
    by_point = {}
    for row in read_csv(manifest):
        point = row['sample']
        by_point.setdefault(point, set()).update(verified_ids(row))
        for fmt in ('reference', 'rebuilt'):
            expected = inputs.setdefault((point, fmt), {})
            path = store_path(row[fmt])
            assert path not in expected, path
            expected[path] = int(row['expected'])

    for (point, fmt), expected in sorted(inputs.items()):
        url = f'root://cmseos.fnal.gov/{eos}/fresh/{fmt}/merged/{point}.coffea'
        with tempfile.TemporaryDirectory() as folder:
            local = str(Path(folder) / 'merged.coffea')
            subprocess.run(['xrdcp', '--silent', url, local], check=True, timeout=90)
            wrapped = load(local)
        assert set(wrapped['out']) == {point} and not wrapped['exception'], (point, fmt)
        processed = wrapped['processed']
        assert len(processed) == len(expected) and (
            {store_path(item.filename) for item in processed} == expected.keys()), (point, fmt)
        assert all(item.entrystart == 0 and item.entrystop == expected[store_path(item.filename)]
                   for item in processed), (point, fmt)
        meta = wrapped['out'][point]['metadata']
        assert meta['gen_filter_eff'] == {1.0} and meta['unweighted_hist'] == {False}

    selected = results / 'selected-ids.csv'
    categories = defaultdict(set)
    region_a = defaultdict(set)
    for row in read_csv(selected):
        key = row['chunk'], int(row['run']), int(row['luminosityBlock']), int(row['event'])
        assert key in by_point[row['point']], (row['point'], key)
        selection = row['point'], row['channel'], row['format']
        categories[selection].add(key)
        if row['region_A'] == 'True':
            region_a[selection].add(key)
    with (results / 'selected-id-migrations.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['point', 'channel', 'selection', 'format', 'chunk',
                         'run', 'luminosityBlock', 'event'])
        for point, channel in sorted({key[:2] for key in categories}):
            for selection, ids in [('category', categories), ('region_A', region_a)]:
                exo = ids[point, channel, 'EXONanoAOD']
                mini = ids[point, channel, 'MiniAOD_made']
                for fmt, changed in [('EXONanoAOD', exo - mini), ('MiniAOD_made', mini - exo)]:
                    writer.writerows((point, channel, selection, fmt, *key)
                                     for key in sorted(changed))
    report_disagreement_precision(results)
    print('Verified exact processed-file ranges, source event IDs and unit generator weights.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('results', type=Path)
    parser.add_argument('eos')
    verify(**vars(parser.parse_args()))
