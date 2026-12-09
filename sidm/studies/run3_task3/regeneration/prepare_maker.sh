#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# prepare_maker.sh
# Prepare scale-20 SIDMNANO jobs for an already verified three-tier batch.
# Run inside the EL8 CMSSW environment used to build the pinned maker.
# -----------------------------------------------------------------------------
set -euo pipefail
if [[ $# != 4 ]]; then
    echo "Usage: $0 BATCH_DIR CMSSW_16_0_10/src PINNED_STUDY/cmssw CMSSW_AREA_TGZ" >&2
    exit 2
fi
batch=$(realpath "$1")
cmssw_src=$(realpath "$2")
maker=$(realpath "$3")
cmssw_area=$(realpath "$4")
test "$(git -C "$maker" rev-parse HEAD)" = 70a166f16269570aef9ce65b11c7cfbb10cbae88
test -z "$(git -C "$maker" status --porcelain -- .)"
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$cmssw_src"
eval "$(scram runtime -sh)"
test -f "$batch/verified-tiers.csv"
mkdir "$batch/maker"
cd "$batch/maker"
mkdir -p jobs out/logs
cp "$maker/job.sub" "$maker/run_job.sh" .
test -s "$cmssw_area"
ln -s "$cmssw_area" cmssw_area.tgz
python3 - "$batch/verified-tiers.csv" "$maker" <<'PY'
import csv
from pathlib import Path
import subprocess
import sys
with open(sys.argv[1]) as manifest:
    rows=list(csv.DictReader(manifest))
for row in rows:
    subprocess.run([sys.executable, str(Path(sys.argv[2])/'make_nano_job.py'),
                    '--kind','mc2024','--window-scale','20','--layout','production',
                    '--process-name','SIDMNANO','--name',row['tag'],'--out-dir','jobs',
                    '--condor','--inputs',row['miniaod']],check=True)
assert len(Path('jobs/jobs.txt').read_text().splitlines())==len(rows)
PY
