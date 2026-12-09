"""Cross-check independent command-line queries against the batched join."""
import csv
import gzip
import io
import json
import tarfile
from decimal import Decimal

def seeds(field):
    return {s:Decimal(v) for s,v in (v.rsplit('/',1) for v in field.split())}

rows = list(csv.DictReader(gzip.open('prescales.csv.gz','rt')))
bulk = {(int(r['run']),int(r['first_ls']),int(r['index']),r['hlt_path']):
        (Decimal(r['total_prescale']),Decimal(r['hlt_prescale']),seeds(r['l1_seed_prescales'])) for r in rows}
mask = json.load(open('verified-or-all-active.json'))
with tarfile.open('cli-checks.tgz') as archive:
    runs = set()
    seen = set()
    for f in archive.getmembers():
        if not f.name.startswith('check-trg-'):
            continue
        for r in csv.reader(io.TextIOWrapper(archive.extractfile(f))):
            if r[0].startswith('#'):
                continue
            run,ls,idx = map(int,r[:3])
            path,hlt_ps = r[4].rsplit('/',1)
            key = run,ls,idx,path
            runs.add(run)
            if key not in bulk:
                continue
            assert key not in seen
            assert (Decimal(r[3]),Decimal(hlt_ps),seeds(r[6])) == bulk[key]
            seen.add(key)
    assert seen == {k for k in bulk if k[0] in runs}
    print('All',len(seen),'official HLT and L1 prescale rows matched across',len(runs),'runs')
    reference = {}
    for r in csv.reader(io.TextIOWrapper(archive.extractfile('check-trigger-lumi.csv'))):
        if not r[0].startswith('#'):
            reference[int(r[0].split(':')[0])] = (int(r[2]),Decimal(r[5]))
sum_pb = {run:Decimal(0) for run in reference}
num_ls = {run:0 for run in reference}
for r in csv.reader(gzip.open('lumi.csv.gz','rt')):
    if r[0].startswith('#'):
        continue
    run = int(r[0].split(':')[0])
    ls = int(r[1].split(':')[0])
    if run in reference and any(lo<=ls<=hi for lo,hi in mask[str(run)]):
        sum_pb[run] += Decimal(r[6])
        num_ls[run] += 1
for run,(n,pb) in reference.items():
    assert n == num_ls[run]
    assert abs(pb-sum_pb[run]) < Decimal('0.000000001')
    print(f'{run}: {n} LS, {sum_pb[run]} /pb, CLI difference {sum_pb[run]-pb} /pb')
