"""Read official BRIL 3.9.4 inputs for the four analysis paths, in batches of 16 runs."""
import csv
import json
import re

# These imports are supplied by the BRIL 3.9.4 environment.
from brilws import api  # pylint: disable=import-error
from brilws.cli.brilcalc_main import totalprescaleNEW  # pylint: disable=import-error
from sqlalchemy import create_engine  # pylint: disable=import-error

schema = 'cms_lumi_prod'
engine = create_engine('oracle+frontier://cmsfrontier.cern.ch:8000/LumiCalc', max_identifier_length=128)
paths = {'HLT_DoubleL2Mu23NoVtx_2Cha', 'HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed',
         'HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4', 'HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4'}
runs = sorted(map(int, json.load(open('golden.json'))))
with open('prescales.csv', 'w') as scaler_file, open('menus.csv', 'w') as menu_file:
    write = csv.writer(scaler_file)
    menu = csv.writer(menu_file)
    write.writerow(['run','first_ls','index','total_prescale','hlt_path','hlt_prescale','hlt_scaler_row','logic','l1_seed_prescales'])
    menu.writerow(['run','hlt_config_id','hlt_key','present_analysis_paths'])
    for start in range(0,len(runs),16):
        batch = runs[start:start+16]
        run_list = ','.join(map(str, batch))
        configs = api.get_hltrunconfig(engine,runnum=batch,schemaname=schema)
        config_runs = {row[0] for row in configs}
        assert len(config_runs) == len(configs), ('Duplicate configurations', configs)
        for missing in sorted(set(batch) - config_runs):
            print('No configuration for', missing,flush=True)
            menu.writerow([missing,'','','UNKNOWN'])
        changes = api.get_prescidx_change(engine,batch,schemaname=schema)
        candidates = api.get_hlttrgl1seedmap(engine,hltpath='HLT_DoubleL2Mu*',
                                hltconfigids=sorted({row[1] for row in configs}),schemaname=schema)
        selected = {cfg:[row for row in rows if re.sub(r'_v[0-9]+$','',row[1]) in paths]
                    for cfg,rows in candidates.items()}
        path_ids = {row[0] for rows in selected.values() for row in rows}
        bits = {bit for rows in selected.values() for row in rows for bit in row[3]}
        assert path_ids and bits and all(re.fullmatch(r'[a-zA-Z0-9_]+', bit) for bit in bits)
        id_list = ','.join(map(str, sorted(path_ids)))
        bit_list = ','.join("'" + bit + "'" for bit in sorted(bits))
        with engine.connect() as conn:
            hlt = {tuple(row[:5]):row[5] for row in conn.execute(f"""
                select runnum,lsnum,hltconfigid,prescidx,hltpathid,hltprescval
                from {schema}.hltscaler where runnum in ({run_list}) and hltpathid in ({id_list})""")}
            l1 = {tuple(row[:4]):row[4] for row in conn.execute(f"""
                select l.runnum,l.lsnum,l.prescidx,r.bitname,l.trgprescval
                from {schema}.trgscaler l, {schema}.trgrunconfig r
                where r.runnum=l.runnum and r.bitid=l.bitid and r.mask!=0
                and l.runnum in ({run_list}) and r.bitname in ({bit_list})""")}
        for run,cfg,key in sorted(configs):
            selected_rows = selected.get(cfg, [])
            menu.writerow([run,cfg,key,' '.join(sorted(row[1] for row in selected_rows))])
            if not changes.get(run):
                print('No prescale changes for',run,flush=True)
            for ls,index in changes.get(run,[]):
                for path_id,path,logic,seeds in selected_rows:
                    assert logic == 'OR'
                    hlt_key = (run,ls,cfg,index,path_id)
                    hlt_value = hlt.get(hlt_key,1)  # BRIL api.get_hltprescale uses default 1.
                    seed_values = {seed:l1[run,ls,index,seed] for seed in seeds if (run,ls,index,seed) in l1}
                    value = totalprescaleNEW(hlt_value,logic,list(seed_values.values())) if seed_values else 'UNKNOWN'
                    write.writerow([run,ls,index,value,path,hlt_value,int(hlt_key in hlt),logic,
                                    ' '.join(f'{seed}/{seed_values[seed]}' for seed in seed_values)])
        print('through', batch[-1],flush=True)
        scaler_file.flush()
        menu_file.flush()
