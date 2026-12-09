# -----------------------------------------------------------------------------
# gen_xsec_cfg.py
# Read generation run/lumi products from exact Summer24 simulation inputs.
# -----------------------------------------------------------------------------

import csv
from pathlib import Path
import sys

# CMSSW supplies this binding when its runtime is active.
import FWCore.ParameterSet.Config as cms  # pylint: disable=import-error


manifest, sample, names = sys.argv[-3:]
chosen = set(names.split(","))
with Path(manifest).open(newline="") as source:
    rows = [row for row in csv.DictReader(source)
            if row["sample"] == sample and (chosen == {"all"} or row["name"] in chosen)]
if not rows or len({row["dataset"] for row in rows}) != 1:
    raise ValueError(f"Expected exactly one named 2024 simulation dataset for {sample}")
if chosen != {"all"} and {row["name"] for row in rows} != chosen:
    raise ValueError(f"Files not found in the verified manifest: {chosen - {row['name'] for row in rows}}")
if any(not row["lfn"].startswith("/store/mc/RunIII2024Summer24MiniAODv6/") for row in rows):
    raise ValueError("Only the verified central Summer24 MiniAOD simulation inputs are supported")

process = cms.Process("XSEC")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(-1))
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*[f"root://cmsxrootd.fnal.gov/{row['lfn']}" for row in rows]),
    processingMode=cms.untracked.string("RunsAndLumis"),
)
process.xsec = cms.EDAnalyzer("GenXSecAnalyzer")
process.path = cms.Path(process.xsec)
