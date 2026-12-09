# -----------------------------------------------------------------------------
# verify_tiers.py
# Verify all six CMSSW steps and the identities of the three retained EDM/Nano
# tiers, then register only verified simulation chunks for the scale-20 maker.
# -----------------------------------------------------------------------------
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import awkward as ak
import numpy as np
import uproot

from tier_checks import checksum, edm_ids, flat_ids


def verify(work, batch, choices, eos):
    """Match event IDs, sizes and checksums to each successful generation receipt."""
    reports = []
    momenta = {}
    for r in csv.DictReader(choices.open()):
        dark, ct = (r[k].replace('.','p') for k in ('mZd_GeV','ctau_mm'))
        m, ch, tag, n = r['mB_GeV'], r['channel'], r['chunk'], int(r['events'])
        prefix = f'SIDM_BsTo2DpTo{ch}_MBs-{m}_MDp-{dark}_ctau-{ct}'
        sample = f'{ch}_{m}GeV_{dark}GeV_{ct}mm'
        stem = f'{prefix}_2024_{tag}'
        remote = f'root://cmseos.fnal.gov/{eos}/miniaod_study/2024/{prefix}/{stem}'
        receipt=(batch/'cksum'/(stem+'.cksum')).read_text().strip()
        match=re.fullmatch(r'(\S+) adler32=([0-9A-Fa-f]+) size=(\d+)', receipt)
        assert match and match[1]==stem+'.root',receipt
        flat=remote+'.root'
        ids=flat_ids(flat)
        assert len(ids)==n
        with uproot.open(flat) as root:
            gen=root['Events'].arrays(['GenPart_pdgId','GenPart_pt','GenPart_eta','GenPart_phi',
                                       'GenPart_genPartIdxMother'],library='ak')
            pid=abs(gen.GenPart_pdgId)
            mother=gen.GenPart_genPartIdxMother
            parent=ak.where(mother>=0,pid[ak.where(mother>=0,mother,0)],0)
            mask=(pid==32) & (parent==35)
            nmu=ak.sum((parent==32) & (pid==13),axis=1)
            nel=ak.sum((parent==32) & (pid==11),axis=1)
            assert ak.all((nmu==4) & (nel==0) if ch=='4Mu' else (nmu==2) & (nel==2))
            assert ak.all(ak.num(gen.GenPart_pt[mask],axis=1)==2)
            # Sorting each pair removes GenPart row order from the fingerprint.
            pairs=np.stack([ak.to_numpy(gen[k][mask]) for k in
                           ('GenPart_pt','GenPart_eta','GenPart_phi')],axis=-1)
            fingerprints=[hashlib.sha256(np.asarray(sorted(tuple(row) for row in pair),
                           dtype='<f4').tobytes()).hexdigest() for pair in pairs]
            assert len(set(fingerprints))==n
            seen=momenta.setdefault(sample,set())
            assert not seen.intersection(fingerprints)
            seen.update(fingerprints)
        logs=list((batch/'logs').glob(f'{ch}_{m}_{r["mZd_GeV"]}_{r["ctau_mm"]}_{tag}.*.out'))
        logs=[p for p in logs if 'CHAIN-v2 DONE' in p.read_text()]
        assert len(logs)==1,(sample,tag,logs)
        log=logs[0].read_text()
        assert f'ERA=2024 NEV={n} JOBIDX={tag} TEST=2' in log
        values={}
        for stage in ('GS','PREMIX','RECO','PATNANO','MINIAOD','FLATNANO'):
            line=next(s for s in log.splitlines() if s.startswith(f'STEPSTAT step={stage} '))
            stats=dict(t.split('=',1) for t in line.split()[1:])
            assert int(stats['nevents'])==n
            values[stage]=stats
        row=dict(sample=sample,chunk=tag,expected=n,tag=f'{sample}_{tag}',
                 reference=flat,miniaod=remote+'_MINIAODSIM.root',
                 aod=remote+'_AODSIM.root',rebuilt=f'root://cmseos.fnal.gov/{eos}/nano/{sample}_{tag}.root',
                 event_id_sha256=hashlib.sha256(json.dumps(ids).encode()).hexdigest(),
                 gen_momenta_sha256=hashlib.sha256(''.join(sorted(fingerprints)).encode()).hexdigest())
        for key,stage in [('reference','FLATNANO'),('aod','RECO'),('miniaod','MINIAOD')]:
            size,adler=checksum(row[key])
            assert int(values[stage]['out_bytes'])==size
            if key=='reference':
                assert (int(match[3]),int(match[2],16))==(size,int(adler,16))
            else:
                edm_keys,edm_size=edm_ids(row[key])
                assert edm_keys==ids and edm_size==size
            row[key+'_bytes']=size
            row[key+'_adler32']=adler
        # PATNANO and MINIAOD are two products of one cmsRun. FLATNANO may
        # report no timing. Condor history supplies end-to-end wall and CPU.
        for stage in ('GS','PREMIX','RECO','PATNANO'):
            row[stage.lower()+'_wall_s'] = float(values[stage]['wall_s'])
        reports.append(row)
        print(f'{sample} {tag}: {n} same events in all three tiers',flush=True)
    with (work/'verified-tiers.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(reports[0]))
        writer.writeheader()
        writer.writerows(reports)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('work','batch','choices'):
        parser.add_argument(name,type=Path)
    parser.add_argument('eos')
    args=parser.parse_args()
    verify(args.work,args.batch,args.choices,args.eos)
