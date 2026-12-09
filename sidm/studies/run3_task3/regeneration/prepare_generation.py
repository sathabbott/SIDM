# -----------------------------------------------------------------------------
# prepare_generation.py
# Stage the pinned s4 three-tier simulation chain with a caller-supplied EOS destination.
# -----------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path
import re
import subprocess


def prepare(s4, work, choices, eos, gridpacks, cpus, memory):
    """Create a fresh submission for the selected rows; check each gridpack and output."""
    root = 'root://cmseos.fnal.gov'
    eos, gridpacks = eos.rstrip('/'), gridpacks.rstrip('/')
    if not re.fullmatch(r"/store/[A-Za-z0-9_./-]+", eos) or ".." in eos.split("/"):
        raise ValueError("Expected a writable EOS output directory beneath /store/")
    if not re.fullmatch(r"/store/[A-Za-z0-9_./-]+", gridpacks) or ".." in gridpacks.split("/"):
        raise ValueError("Expected a gridpack directory beneath /store/")
    executable = s4 / 'chain_job_keep_tiers.sh'
    original = executable.read_text()
    chain, n_url = re.subn(r"^EOS=.*$", f"EOS={root}/{eos}", original, flags=re.MULTILINE)
    chain, n_path = re.subn(r"^EOSP=.*$", f"EOSP={eos}", chain, flags=re.MULTILINE)
    if n_url != 1 or n_path != 1 or chain.count('$EOS/gridpacks/$GPNAME') != 1:
        raise ValueError("The upstream s4 chain differs from the pinned layout")
    chain = chain.replace('$EOS/gridpacks/$GPNAME', f'{root}/{gridpacks}/$GPNAME')
    if cpus < 1 or memory < 1:
        raise ValueError("Generation needs positive memory and CPU requests")
    template = (s4 / 's4.sub').read_text().split('queue MBs ')[0]
    assert '$(JOBIDX) 2' in template
    template = template[template.index('universe   = vanilla'):]
    template = template.replace('NEV = 500\n', '')
    template = template.replace('$(ERA) $(NEV) $(JOBIDX) 2', '$(ERA) $(events) $(JOBIDX) 2')
    template = template.replace('"miniaod_s4"', '"run3_task3_regeneration"')
    template = re.sub(r"^request_cpus\s*=.*$", f"request_cpus = {cpus}", template, flags=re.MULTILINE)
    template = re.sub(r"^request_memory\s*=.*$", f"request_memory = {memory}MB", template, flags=re.MULTILINE)
    with choices.open() as source:
        rows = list(csv.DictReader(source))
    assert rows and len({(r['mB_GeV'],r['mZd_GeV'],r['channel'],r['ctau_mm'],r['chunk'])
                         for r in rows}) == len(rows)
    queue = []
    for r in rows:
        mass, dark, ch, ct, tag, events = (r[k] for k in
            ('mB_GeV','mZd_GeV','channel','ctau_mm','chunk','events'))
        assert ch in ('4Mu','2Mu2E') and tag[0]=='s' and int(tag[1:]) >= 600 and int(events)>0
        base = f'SIDM_BsTo2DpTo{ch}_MBs-{mass}_MDp-{dark.replace(".","p")}'
        sample = base + '_ctau-' + ct.replace('.','p')
        pack = f'{gridpacks}/{base}_gridpack.tar.xz'
        subprocess.run(['xrdfs', root, 'stat', pack], stdout=subprocess.DEVNULL, check=True)
        prefix = f'{eos}/miniaod_study/2024/{sample}/{sample}_2024_{tag}'
        for suffix in ('.root', '_AODSIM.root', '_MINIAODSIM.root'):
            result = subprocess.run(['xrdfs',root,'stat',prefix+suffix], capture_output=True,text=True)
            if result.returncode == 0 or '3011' not in result.stderr+result.stdout:
                raise RuntimeError(f'Unable to establish a fresh destination for {prefix+suffix}: {result}')
        queue.append(f'{mass} {dark} {ch} {ct} {tag} {sample} {events}')
    work.mkdir(parents=True, exist_ok=False)
    for name in ('logs','cksum','faillog'):
        (work/name).mkdir()
    target = work/executable.name
    target.write_text(chain)
    target.chmod(0o755)
    (work/'generation.sub').write_text(template + 'queue MBs MDp CHAN CTAU JOBIDX NAME events from (\n'
                                       + '\n'.join(queue)+'\n)\n')
    print(f'{len(queue)} simulated chunks staged in {work}')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('s4','work','choices'):
        parser.add_argument(name,type=Path)
    parser.add_argument('eos', help='Writable EOS destination below /store/')
    parser.add_argument('--gridpacks', required=True, help='EOS gridpack directory below /store/')
    parser.add_argument('--cpus', type=int, choices=(1, 2, 4), default=4)
    parser.add_argument('--memory', type=int, help='Memory in MB. Defaults to the measured profile.')
    args = parser.parse_args()
    if args.memory is None:
        args.memory = {1: 6000, 2: 7500, 4: 9500}[args.cpus]
    prepare(**vars(args))
