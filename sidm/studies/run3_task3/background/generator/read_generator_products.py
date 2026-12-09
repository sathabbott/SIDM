# -----------------------------------------------------------------------------
# read_generator_products.py
# Independently read the generator weights and cross-section metadata in run/lumi products.
# -----------------------------------------------------------------------------

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

# CMSSW supplies this binding when its runtime is active.
from DataFormats.FWLite import Handle, Lumis, Runs  # pylint: disable=import-error


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("manifest", type=Path)
parser.add_argument("sample", choices=("DY", "TT"))
parser.add_argument("output", type=Path)
args = parser.parse_args()


def record_xsec(value):
    """Keep sentinel errors and values visible."""
    return [value.value(), value.error()]


with args.manifest.open(newline="") as source:
    chosen = [r for r in csv.DictReader(source) if r["sample"] == args.sample]
if len(chosen) != 10 or len({r["block"] for r in chosen}) != 10:
    raise ValueError(f"Expected ten independent manifest files for {args.sample}")

records = []
all_lumis = set()
for file in chosen:
    url = f"root://cmsxrootd.fnal.gov/{file['lfn']}"
    if not file["lfn"].startswith("/store/mc/RunIII2024Summer24MiniAODv6/"):
        raise ValueError(f"Unexpected input {url}")
    runs = []
    for run in Runs(url):
        record = {"run": run.runAuxiliary().id().run()}
        for label, kind in (("generator", "GenRunInfoProduct"), ("externalLHEProducer", "LHERunInfoProduct")):
            handle = Handle(kind)
            run.getByLabel(label, handle)
            if not handle.isValid():
                record[kind] = None
                continue
            info = handle.product()
            if kind == "GenRunInfoProduct":
                record[kind] = {
                    "cross_section": info.crossSection(),
                    "internal_xsec": record_xsec(info.internalXSec()),
                    "external_lo": record_xsec(info.externalXSecLO()),
                    "external_nlo": record_xsec(info.externalXSecNLO()),
                }
            else:
                heprup = info.heprup()
                record[kind] = {"XSECUP": list(heprup.XSECUP), "XERRUP": list(heprup.XERRUP)}
        runs.append(record)

    sums = defaultdict(float)
    lumi_keys = set()
    counters = ("nPassPos", "nPassNeg", "nTotalPos", "nTotalNeg")
    stages = ("tried", "selected", "killed", "accepted", "acceptedBr")
    raw_xsec = set()
    ids, weighting = set(), set()
    lumi_handle = Handle("GenLumiInfoProduct")
    filter_handle = Handle("GenFilterInfo")
    for lumi in Lumis(url):
        lumi_id = lumi.luminosityBlockAuxiliary().id()
        key = (int(lumi_id.run()), int(lumi_id.luminosityBlock()))
        if key in lumi_keys:
            raise ValueError(f"Repeated run/lumi within {file['name']}: {key}")
        lumi_keys.add(key)
        lumi.getByLabel("generator", lumi_handle)
        if not lumi_handle.isValid():
            raise ValueError(f"Missing GenLumiInfoProduct for {file['name']} {key}")
        product = lumi_handle.product()
        weighting.add(product.getHEPIDWTUP())
        for proc in product.getProcessInfos():
            ids.add(proc.process())
            raw_xsec.add(tuple(record_xsec(proc.lheXSec())))
            for counter in counters:
                sums[counter] += getattr(proc, counter)()
            for stage in stages:
                stage_count = getattr(proc, stage)()
                for field in ("n", "sum", "sum2"):
                    sums[f"{stage}_{field}"] += getattr(stage_count, field)()
        for label in ("genFilterEfficiencyProducer", "generator"):
            lumi.getByLabel(label, filter_handle)
            if filter_handle.isValid():
                product = filter_handle.product()
                sums[f"{label}_lumi_products"] += 1
                for field in ("numEventsPassed", "numEventsTotal", "sumPassWeights", "sumWeights",
                              "sumPassWeights2", "sumWeights2"):
                    sums[f"{label}_{field}"] += getattr(product, field)()
    if not lumi_keys:
        raise ValueError(f"No generation luminosity products in {file['name']}")
    overlap = lumi_keys & all_lumis
    all_lumis.update(lumi_keys)
    records.append({"sample": args.sample, "file": file["name"], "lfn": file["lfn"],
                    "catalog_events": int(file["catalog_events"]), "runs": runs, "lumis": len(lumi_keys),
                    "overlap_with_earlier_files": sorted(overlap), "process_ids": sorted(ids),
                    "weight_modes": sorted(weighting), "raw_lhe_xsec_and_error": sorted(raw_xsec),
                    "counts_and_weights": dict(sums)})
    print(f"{file['name']}: {len(lumi_keys)} luminosity blocks, {int(sums['nPassPos'] + sums['nPassNeg'])} "
          f"passed, run products {runs}", flush=True)

args.output.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")
