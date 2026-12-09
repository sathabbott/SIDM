"""Join the current golden mask, physics-normtag luminosity and BRIL prescale changes."""
import bisect
import csv
import gzip
import json
import re
import tarfile
from collections import Counter, defaultdict
from decimal import Decimal

golden = json.load(open("golden.json"))
eras = {}
with tarfile.open("era-masks.tgz") as masks:
    for member in masks.getmembers():
        era = re.fullmatch(r"2024([B-I])_Golden.json", member.name)[1]
        for run in json.load(masks.extractfile(member)):
            assert run not in eras
            eras[run] = era
assert set(golden) - set(eras) == {'380238'}
eras['380238'] = 'C'  # DAS: /Muon0/Run2024C-PromptReco-v1/MINIAOD for this run.
assert set(eras) == set(golden)
gold = {(int(run), ls) for run, ranges in golden.items() for lo, hi in ranges for ls in range(lo,hi+1)}
norm = set()
for tag, runs in json.load(gzip.open('normtag.json.gz')):
    for run,ranges in runs.items():
        if run not in golden:
            continue
        assert tag == 'avgLumi24_v1'
        last = max(high for _, high in golden[run])
        norm.update((int(run),ls) for lo,hi in ranges for ls in range(lo,min(hi,last)+1))
lumis = {}
for r in csv.reader(gzip.open('lumi.csv.gz','rt')):
    if r[0].startswith('#'):
        continue
    run = int(r[0].split(':')[0])
    ls, cmsls = map(int,r[1].split(':'))
    assert r[-1] == 'AVG' and (run,ls) not in lumis and cmsls in (0,ls)
    lumis[run,ls] = cmsls != 0, Decimal(r[6])
assert set(lumis) == gold & norm
scalers = defaultdict(lambda: defaultdict(dict))
for r in csv.DictReader(gzip.open('prescales.csv.gz','rt')):
    assert r['hlt_scaler_row'] == '1' and r['logic'] == 'OR'
    idx = int(r['first_ls'])
    interval = scalers[int(r['run'])][idx]
    assert r['hlt_path'] not in interval
    interval[r['hlt_path']] = r
menus = {int(r['run']):r['present_analysis_paths'].split() for r in csv.DictReader(open('menus.csv'))}
for run, changes in scalers.items():
    assert all(set(rows) == set(menus[run]) and len(rows) == 4 for rows in changes.values())
starts = {run:sorted(changes) for run, changes in scalers.items()}
def append_section(mask, run, ls):
    ranges = mask.setdefault(str(run), [])
    if ranges and ranges[-1][1] == ls-1:
        ranges[-1][1] = ls
    else:
        ranges.append([ls,ls])

active_mask = {}
all_active_mask = {}
counts = defaultdict(Counter)
runs_by_era = defaultdict(set)
gaps = defaultdict(list)
details = defaultdict(Counter)
pathvers = defaultdict(set)
ones = defaultdict(set)
seed_signatures = defaultdict(set)
for run,ls in sorted(gold):
    era = eras[str(run)]
    n = counts[era]
    n['gold_ls'] += 1
    runs_by_era[era].add(run)
    for p in menus[run]:
        if p != 'UNKNOWN':
            pathvers[era].add(p.rsplit('_v',1)[1])
    if (run,ls) not in lumis:
        status = 'outside calibration mask'
        gaps[run,status].append(ls)
        n['no_norm_ls'] += 1
        continue
    on, lumi = lumis[run,ls]
    n['bril_ls'] += 1
    n['recorded_pb'] += lumi
    if not on:
        status = 'BRIL cmsls zero'
        n['cmsoff_pb'] += lumi
        n['cmsoff_ls'] += 1
    elif run not in starts or not any(v<=ls for v in starts[run]):
        status = 'unknown trigger'
        n['unknown_ls'] += 1
        n['unknown_pb'] += lumi
    else:
        idx = starts[run][bisect.bisect_right(starts[run],ls)-1]
        rows = scalers[run][idx]
        pss = {Decimal(r['total_prescale']) for r in rows.values()}
        assert pss in ({Decimal(1)},{Decimal(0)}), (run,ls,pss)
        if pss == {Decimal(1)}:
            n['active_ls'] += 1
            n['active_pb'] += lumi
            append_section(all_active_mask, run, ls)
            if lumi > 0:
                n['positive_active_pb'] += lumi
                n['positive_active_ls'] += 1
                append_section(active_mask, run, ls)
            elif lumi == 0:
                n['active_zero_lumi_ls'] += 1
            else:
                n['active_negative_lumi_ls'] += 1
                n['active_negative_pb'] += lumi
            signatures = {tuple(sorted(r['l1_seed_prescales'].split())) for r in rows.values()}
            assert len(signatures) == 1
            values = dict(v.split('/') for v in signatures.pop())
            assert any(Decimal(v)==1 for v in values.values())
            ones[era].add(tuple(sorted(seed for seed,val in values.items() if Decimal(val)==1)))
            seed_signatures[era].add(tuple(sorted(values.items())))
            continue
        status = 'four paths disabled'
        n['disabled_ls'] += 1
        n['disabled_pb'] += lumi
    gaps[run,status].append(ls)
    details[run,status]['pb'] += lumi

for name, mask in [('verified-or-golden.json', active_mask), ('verified-or-all-active.json', all_active_mask)]:
    with open(name,'w') as f:
        json.dump(mask,f,separators=(',',':'))
        f.write('\n')
cols = ['gold_ls','bril_ls','no_norm_ls','cmsoff_ls','active_ls','disabled_ls','unknown_ls',
        'recorded_pb','cmsoff_pb','active_pb','disabled_pb','unknown_pb','positive_active_ls','positive_active_pb','active_zero_lumi_ls','active_negative_lumi_ls','active_negative_pb']
with open('by-era.csv','w') as f:
    w = csv.writer(f)
    w.writerow(['era','certified_runs','known_path_versions']+cols)
    for era in sorted(counts):
        n = counts[era]
        assert n['gold_ls'] == sum(n[k] for k in ('no_norm_ls','cmsoff_ls','active_ls','disabled_ls','unknown_ls'))
        assert n['recorded_pb'] == sum(n[k] for k in ('cmsoff_pb','active_pb','disabled_pb','unknown_pb'))
        w.writerow([era,len(runs_by_era[era]),' '.join(sorted(pathvers[era]))]+[n[k] for k in cols])
    total = {col:sum(n[col] for n in counts.values()) for col in cols}
    w.writerow(['all',len(menus),'']+[total[k] for k in cols])
with open('coverage-exceptions.csv','w') as f:
    w = csv.writer(f)
    w.writerow(['era','run','status','ls_count','recorded_pb','ranges_inclusive'])
    for (run,status), sections in sorted(gaps.items()):
        ranges = []
        for ls in sections:
            if ranges and ranges[-1][-1] == ls-1:
                ranges[-1][-1] = ls
            else:
                ranges.append([ls,ls])
        w.writerow([eras[str(run)],run,status,len(sections),details[run,status]['pb'] if status!='outside calibration mask' else '',
                    ' '.join(f'{lo}-{hi}' for lo,hi in ranges)])
with open('l1-active-seeds.csv','w') as f:
    w = csv.writer(f)
    w.writerow(['era','different_prescale_vectors','seeds_with_unit_prescale_on_every_active_LS','seeds_at_unit_prescale_on_some_active_LS'])
    for era in sorted(ones):
        patterns = [set(v) for v in ones[era]]
        always = set.intersection(*patterns)
        sometimes = set.union(*patterns)-always
        w.writerow([era,len(seed_signatures[era]),' '.join(sorted(always)),' '.join(sorted(sometimes))])
