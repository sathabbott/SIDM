# -----------------------------------------------------------------------------
# verify_maker.py
# Reconcile framework reports, native DSA count provenance and event keys,
# then stage the independently verified MiniAOD-made partners.
# -----------------------------------------------------------------------------
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

import uproot

from tier_checks import checksum, flat_ids, verify_product


def verify(batch, eos):
    """Check local and staged outputs against their source chunk and maker report."""
    subprocess.run(['xrdfs','root://cmseos.fnal.gov','mkdir','-p',f'{eos}/nano'],check=True)
    with (batch/'verified-tiers.csv').open() as handle:
        rows=list(csv.DictReader(handle))
    for row in rows:
        tag=row['tag']+'_production_ws20'
        folder=batch/'maker/out'
        src=folder/(tag+'.root')
        counts=verify_product(row,src,folder/(tag+'_fjr.xml'))
        with uproot.open(src) as root:
            title=root['Events']['DSAMuon_nSegments'].title
            assert 'SIDMNano/MiniAODDSA' in title,title
        keys=flat_ids(src)
        assert hashlib.sha256(json.dumps(keys).encode()).hexdigest()==row['event_id_sha256']
        dest=row['rebuilt']
        assert dest.startswith('root://cmseos.fnal.gov/'+eos+'/nano/')
        copy=subprocess.run(['xrdcp','--silent','--posc','--cksum','adler32',str(src),dest],
                            capture_output=True,text=True)
        if copy.returncode and 'exist' not in (copy.stdout+copy.stderr).lower():
            raise RuntimeError(copy.stderr)
        assert checksum(dest)==(counts[3],f'{counts[4]:08x}') and flat_ids(dest)==keys
        row.update(maker_read=counts[0],maker_written=counts[1],rebuilt_bytes=counts[3],
                   rebuilt_adler32=f'{counts[4]:08x}')
    with (batch/'verified-manifest.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'Verified {len(rows)} new Mini/EXO pairs including AOD and MiniAOD provenance.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch',type=Path)
    parser.add_argument('eos')
    args=parser.parse_args()
    verify(args.batch,args.eos)
