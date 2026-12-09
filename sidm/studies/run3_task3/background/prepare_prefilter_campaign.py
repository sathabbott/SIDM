#!/usr/bin/env python3
# =============================================================================
# prepare_prefilter_campaign.py
# Add an unfiltered event and generator-weight record to the HLT-first maker.
# =============================================================================
import argparse
import csv
import hashlib
from pathlib import Path
import re


PILOTS = {"DY": "DY_mll50to120_pilot_production_ws20", "TT": "TT2L2Nu_independent_pilot_production_ws20"}
VALIDATED_HLT_NAME = "DY_mll50to120_pilot_hlt_first_ws20"


def replace_once(text, old, new):
    """Require the exact original text before making a scoped edit to a copied file."""
    if text.count(old) != 1:
        raise ValueError(f"Expected exactly one occurrence of {old!r}")
    return text.replace(old, new)


def write_config(pilot, row, jobs):
    """Use the pinned generated maker config and the validated HLT insertion verbatim."""
    sample, name, lfn = (row[key] for key in ("sample", "name", "lfn"))
    limit = int(row["raw_events"])
    if sample not in PILOTS or not re.fullmatch(r"[A-Za-z0-9_]+", name):
        raise ValueError(f"Invalid simulation row {row}")
    if not re.fullmatch(r"/store/mc/RunIII2024Summer24MiniAODv6/[A-Za-z0-9_.\-/]+\.root", lfn):
        raise ValueError(f"Not a central Summer24 simulation MiniAOD: {lfn}")
    if not 1 <= limit <= 10000:
        raise ValueError(f"Unexpected per-job cap {limit}")
    text = (pilot / "jobs" / f"{PILOTS[sample]}_cfg.py").read_text()
    text, count = re.subn(r"(?m)^    fileNames = cms\.untracked\.vstring\('root://cmsxrootd\.fnal\.gov//store/mc/[^']+'\),$",
                          f"    fileNames = cms.untracked.vstring('root://cmsxrootd.fnal.gov/{lfn}'),", text)
    if count != 1:
        raise ValueError("Expected one central MiniAOD file in the template")
    text = replace_once(text, "process.maxEvents = cms.untracked.PSet(\n    input = cms.untracked.int32(5000),",
                        f"process.maxEvents = cms.untracked.PSet(\n    input = cms.untracked.int32({limit}),")
    validated = (pilot / "replay" / "jobs" / f"{VALIDATED_HLT_NAME}_cfg.py").read_text()
    anchor = "# Require the exact stored SIDM physics trigger OR"
    start = validated.index(anchor)
    filter_text = validated[start:].replace(VALIDATED_HLT_NAME, name)
    # Save the generator weight and identity for every processed input event before
    # the physics stream removes trigger failures. This reuses the maker's table.
    ledger = f"""
process.sidmPrefilter_step = cms.Path(process.genWeightsTable)
process.sidmPrefilterOutput = process.NANOAODSIMoutput.clone(
    SelectEvents=cms.untracked.PSet(SelectEvents=cms.vstring('sidmPrefilter_step')),
    fileName=cms.untracked.string('file:{name}_ledger.root'),
    outputCommands=cms.untracked.vstring(
        'drop *',
        'keep nanoaodFlatTable_genWeightsTable_*_*',
        'keep nanoaodMergeableCounterTable_genWeightsTable_*_*',
        'keep edmTriggerResults_TriggerResults__HLT',
    ),
)
process.sidmPrefilterOutput_step = cms.EndPath(process.sidmPrefilterOutput)
process.schedule = cms.Schedule(process.sidmPrefilter_step, process.nanoAOD_step,
                                process.endjob_step, process.NANOAODSIMoutput_step,
                                process.sidmPrefilterOutput_step, tasks=[process.patAlgosToolsTask])
"""
    path = jobs / f"{name}_cfg.py"
    path.write_text(text + "\n" + filter_text + ledger)
    return path


def prepare_worker(pilot, work, cap):
    """Keep the proven maker wrapper and transfer both validated files when it exits."""
    original = (pilot / "run_job.sh").read_text()
    worker = replace_once(original, '  if [ "$nin" != "$nout" ]; then rc=3; reason="events read $nin, written $nout"; fi',
                          '  nraw=$(python3 -c "import ROOT; f = ROOT.TFile.Open(\'${N}_ledger.root\'); print(int(f.Get(\'Events\').GetEntries()))" 2>> ${N}.log)\n'
                          '  echo "prefilter events written $nraw" >> ${N}.log\n'
                          f'  if [ "$nin" != "{cap}" ] || [ "$nraw" != "$nin" ] || [ -z "$nout" ] || [ "$nout" -le 0 ] || [ "$nout" -gt "$nin" ]; then\n'
                          '    rc=3; reason="events read $nin, prefilter written $nraw, filtered written $nout"\n'
                          '  fi')
    worker = replace_once(worker, "  mv ${N}.root ${N}_out/", "  mv ${N}.root ${N}_ledger.root ${N}_out/")
    run_path = work / "run_job.sh"
    run_path.write_text(worker)
    run_path.chmod(0o755)
    submit = (pilot / "job.sub").read_text()
    submit = replace_once(submit, "$(name).failed = $ENV(PWD)/$(outdir)/$(name).failed;",
                          "$(name)_ledger.root = $ENV(PWD)/$(outdir)/$(name)_ledger.root; "
                          "$(name).failed = $ENV(PWD)/$(outdir)/$(name).failed;")
    (work / "job.sub").write_text(submit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("pilot", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    pilot, work = args.pilot.resolve(), args.work.resolve()
    with args.manifest.open() as source:
        rows = list(csv.DictReader(source))
    if not rows or len({row["name"] for row in rows}) != len(rows) or len({row["lfn"] for row in rows}) != len(rows):
        raise ValueError("Expected distinct simulation inputs and job names")
    caps = {int(row['raw_events']) for row in rows}
    if len(caps) != 1:
        raise ValueError("Use the same input cap for jobs in one capped pilot campaign")
    work.mkdir()
    (work / "out" / "logs").mkdir(parents=True)
    jobs = work / "jobs"
    jobs.mkdir()
    (work / "cmssw_area.tgz").symlink_to(pilot / "cmssw_area.tgz")
    with (jobs / "jobs.txt").open("x") as queue:
        for row in rows:
            path = write_config(pilot, row, jobs)
            queue.write(f"{row['name']}, 1, 3200MB, {path}\n")
    prepare_worker(pilot, work, caps.pop())
    (work / "manifest.csv").write_text(args.manifest.read_text())
    for file in [work / "run_job.sh", work / "job.sub", *sorted(jobs.glob("*_cfg.py"))]:
        print(hashlib.sha256(file.read_bytes()).hexdigest(), file.name)
