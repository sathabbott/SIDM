#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# prepare_maker_pilots.sh
# Prepare two bounded central 2024 simulation jobs inside the EL8 CMSSW image.
# -----------------------------------------------------------------------------
set -e
work=$(realpath "$1")
pilot=$(realpath "$2")
maker=$(realpath "$3")
test "$(git -C "$maker" rev-parse HEAD)" = 70a166f16269570aef9ce65b11c7cfbb10cbae88
test -z "$(git -C "$maker" status --porcelain -- .)"
export SCRAM_ARCH=el8_amd64_gcc13
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$pilot/build/CMSSW_16_0_10/src"
eval "$(scram runtime -sh)"
dy=$(head -1 "$work/DY.mini.files")
tt=$(sed -n 2p "$work/TT.mini.files")
[[ "$dy" == /store/mc/*/DYto2Mu_Bin-MLL-50to120*MINIAODSIM/* ]]
[[ "$tt" == /store/mc/*/TTto2L2Nu*MINIAODSIM/* ]]
mkdir "$work/jobs"
for sample in DY_mll50to120_pilot TT2L2Nu_independent_pilot; do
    if [[ "$sample" == DY_mll50to120_pilot ]]; then input=$dy; else input=$tt; fi
    python3 "$maker/make_nano_job.py" --kind mc2024 --window-scale 20 --layout production \
        --process-name SIDMNANO --name "$sample" --max-events 5000 --out-dir "$work/jobs" \
        --condor --inputs "root://cmsxrootd.fnal.gov/$input"
done
test "$(wc -l < "$work/jobs/jobs.txt")" -eq 2
