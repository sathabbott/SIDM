#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# prepare_hlt_replay.sh
# Prepare a same-input DY simulation replay with the displaced-muon HLT filter.
# -----------------------------------------------------------------------------
set -euo pipefail
work=$(realpath "$1")
cd "$work"
unfiltered=DY_mll50to120_pilot_production_ws20
name=DY_mll50to120_pilot_hlt_first_ws20
expected_trigger_count=$2
[[ "$expected_trigger_count" =~ ^[0-9]+$ ]]
test "$expected_trigger_count" -gt 0
test "$expected_trigger_count" -lt 5000
mkdir replay
cd replay
mkdir jobs out out/logs
ln -s ../cmssw_area.tgz
ln -s ../job.sub
config="jobs/${name}_cfg.py"
cp "../jobs/${unfiltered}_cfg.py" "$config"
cat >> "$config" <<'PY'

# Require the exact stored SIDM physics trigger OR before making NanoAOD tables.
process.sidmHltSkim = cms.EDFilter(
    'HLTHighLevel',
    TriggerResultsTag=cms.InputTag('TriggerResults', '', 'HLT'),
    HLTPaths=cms.vstring(
        'HLT_DoubleL2Mu23NoVtx_2Cha_v*',
        'HLT_DoubleL2Mu23NoVtx_2Cha_CosmicSeed_v*',
        'HLT_DoubleL2Mu25NoVtx_2Cha_Eta2p4_v*',
        'HLT_DoubleL2Mu25NoVtx_2Cha_CosmicSeed_Eta2p4_v*',
    ),
    eventSetupPathsKey=cms.string(''),
    andOr=cms.bool(True),
    throw=cms.bool(True),
)
process.nanoAOD_step.insert(0, process.sidmHltSkim)
process.NANOAODSIMoutput.SelectEvents = cms.untracked.PSet(
    SelectEvents=cms.vstring('nanoAOD_step'),
)
process.NANOAODSIMoutput.fileName = cms.untracked.string('file:DY_mll50to120_pilot_hlt_first_ws20.root')
PY

# Change only the original wrapper's event accounting for the prespecified skim.
test "$(grep -Fc 'if [ "$nin" != "$nout" ]; then' ../run_job.sh)" -eq 1
sed "s/\[ \"\$nin\" != \"\$nout\" \]/[ \"\$nin\" != \"5000\" ] || [ \"\$nout\" != \"$expected_trigger_count\" ]/" \
    ../run_job.sh > run_job.sh
chmod +x run_job.sh
grep -F "[ \"\$nout\" != \"$expected_trigger_count\" ]" run_job.sh
printf '%s, 1, 3200MB, %s\n' "$name" "$PWD/$config" > jobs/jobs.txt
sha256sum "$config" run_job.sh
