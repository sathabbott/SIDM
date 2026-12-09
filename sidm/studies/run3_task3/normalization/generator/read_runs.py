# =============================================================================
# read_runs.py | Read the matched signal AODSIM generator run records.
# Run in CMSSW with FWLite, passing the raw study's coverage.csv.
# =============================================================================
import csv
import json
import sys

# These modules are supplied by the CMSSW runtime with FWLite.
import ROOT  # pylint: disable=import-error
from DataFormats.FWLite import Handle, Runs  # pylint: disable=import-error

ROOT.gSystem.Load("libFWCoreFWLite")
ROOT.FWLiteEnabler.enable()

with open(sys.argv[1]) as stream:
    for chunk in csv.DictReader(stream):
        path = chunk["EXONanoAOD"].removesuffix(".root") + "_AODSIM.root"
        if "/SIDM/Data/" in path:
            raise ValueError("This study requires simulation files.")
        path = path
        runs = Runs(path)
        n_runs = 0
        for run in runs:
            n_runs += 1
            lhe = Handle("LHERunInfoProduct")
            generator = Handle("GenRunInfoProduct")
            run.getByLabel(("externalLHEProducer", "", "SIM"), lhe)
            run.getByLabel(("generator", "", "SIM"), generator)
            assert lhe.isValid() and generator.isValid(), path
            info = lhe.product().heprup()
            data = dict(point=chunk["point"], chunk=chunk["chunk"], aod=path,
                        beam_energy_GeV=[info.EBMUP.first, info.EBMUP.second],
                        subprocess=list(info.LPRUP), xsec_pb=list(info.XSECUP),
                        xsec_error_pb=list(info.XERRUP), weight_strategy=info.IDWTUP,
                        gen_run_internal_pb=generator.product().internalXSec().value(),
                        external_LO_pb=generator.product().externalXSecLO().value())
            header = lhe.product().headers_begin()
            while header != lhe.product().headers_end():
                if str(header.tag()) == "MG5ProcCard":
                    commands = [str(line).strip() for line in header.lines()]
                    data["process_card"] = [line for line in commands if
                                            line.startswith(("generate ", "add process ", "import model"))]
                header.__preinc__()
            assert data["process_card"], path
            print(json.dumps(data), flush=True)
        assert n_runs == 1, path
