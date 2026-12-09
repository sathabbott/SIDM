# -----------------------------------------------------------------------------
# prepare.py
# Prepare two simulation-only Condor campaigns from verified regenerated pairs.
# -----------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path
import re
from urllib.parse import urlsplit

import yaml


def prepare(work, manifest, batch, eos):
    """Stage the matched catalog, coverage and two ordinary Campaign configs."""
    if not eos.startswith('/store/') or '$' in eos:
        raise ValueError("Provide a writable EOS output directory below /store/")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", batch):
        raise ValueError("Use letters, numbers, dash and underscore in the batch name")
    with manifest.open(newline='') as handle:
        rows = list(csv.DictReader(handle))
    if not rows or len({(r['sample'], r['chunk']) for r in rows}) != len(rows):
        raise ValueError("Expected a manifest with unique sample/chunk pairs")
    if not all(int(r['expected']) == int(r['maker_read']) == int(r['maker_written']) > 0
               for r in rows):
        raise ValueError("The source and maker need the same positive event count")
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=False)

    catalog = {}
    coverage = [
        dict(point=r['sample'], chunk=r['chunk'], events=r['expected'], sample=r['sample']) for r in rows
    ]
    for route, dataset, ntuple_format, label in (
        ('reference', 'exoNanoAOD_v2', 'EXONanoAOD', 'EXONanoAOD'),
        ('rebuilt', 'miniaod_ws20', 'MiniAOD', 'MiniAOD_made'),
    ):
        name = f'task3_{batch}_{route}'
        samples_file = work / f'samples_{name}.txt'
        config = dict(
            name=name, chunk_dir=f'{eos}/fresh/{route}/chunks',
            merged_dir=f'{eos}/fresh/{route}/merged',
            channels=['SR_4mu', 'SR_2mu2e'], hist_collections=['abcd_limits'],
            corrections=['pileup'], hist_mode='syst', trace_mode='pileup',
            request_memory='2GB', allow_data=False,
            job_lists=[dict(job_args=f'job_args_{name}.txt', samples_file=str(samples_file),
                            dataset=dataset, location_cfg='signal_run3_matched_2024.yaml',
                            files_per_job=2, replace_xcache=True)],
        )
        samples = {}
        for row, receipt in zip(rows, coverage):
            path = urlsplit(row[route])
            assert path.scheme == 'root' and path.netloc == 'cmseos.fnal.gov'
            file_path = Path('/' + path.path.lstrip('/'))
            assert file_path.name.endswith('_' + row['chunk'] + '.root')
            directory = str(file_path.parent).removeprefix('/') + '/'
            sample = samples.setdefault(row['sample'], dict(
                year='2024', path=directory, files=[]))
            assert sample['path'] == directory
            assert file_path.name not in sample['files']
            sample['files'].append(file_path.name)
            receipt[label] = f'root://cmseos.fnal.gov/{file_path}'

        catalog[dataset] = dict(ntuple_format=ntuple_format,
                                path='root://cmseos.fnal.gov//', samples=samples)
        samples_file.write_text('\n'.join(sorted(samples)) + '\n')
        target = work / f'{name}.yaml'
        target.write_text(yaml.safe_dump(config))

    catalog_path = work / 'signal_run3_matched_2024.yaml'
    catalog_path.write_text(f'# Verified regenerated batch {batch}.\n' + yaml.safe_dump(catalog))
    with (work / 'coverage.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=coverage[0])
        writer.writeheader()
        writer.writerows(coverage)
    settings = []
    for point in sorted({r['sample'] for r in rows}):
        generated, mass, dark_mass, ctau = point.split('_')
        settings.append(dict(point=point, generated=generated,
                             mB_GeV=mass.removesuffix('GeV'),
                             mZd_GeV=dark_mass.removesuffix('GeV').replace('p', '.'),
                             ctau_mm=ctau.removesuffix('mm').replace('p', '.')))
    with (work / 'plot-settings.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=settings[0])
        writer.writeheader()
        writer.writerows(settings)
    print(f'Prepared two campaigns covering {len(rows)} chunks per format.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work', type=Path)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('batch')
    parser.add_argument('eos')
    prepare(**vars(parser.parse_args()))
