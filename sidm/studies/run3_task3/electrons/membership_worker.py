# -----------------------------------------------------------------------------
# membership_worker.py
# Trace raw photon indices through anti-kt and the analysis jet selections.
# Runs inside the frozen yield worker after its ordinary simulation-only check.
# -----------------------------------------------------------------------------
import argparse
from pathlib import Path
from unittest.mock import patch

import awkward as ak
from coffea import util

from sidm.studies.run3_task3.electrons import run_electron_id_yields as previous
from sidm.tools import selection, utilities


def source_indices(collection):
    """Tag raw ntuple indices before the processor pT-sorts and masks objects."""
    return ak.with_field(collection, ak.local_index(collection.pt, axis=1), "studySourceIdx")


class MembershipProcessor(previous.ElectronIDProcessor):
    """Record actual parent-jet IDs and original photon indices before event cuts."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.obj_defs["photons"] = lambda ev: source_indices(ev.Photon)
        self.obj_defs["electrons"] = lambda ev: source_indices(ev.Electron)
        self.trace = {}

    def process(self, events):
        """Keep raw photon/electron fields in input-row order for the later truth join."""
        self.raw_photons = source_indices(events.Photon)
        self.trace["raw_photons"] = ak.to_list(self.raw_photons[["eta", "phi", "pt"]])
        self.trace["raw_electrons"] = ak.to_list(events.Electron[
            ["eta", "phi", "pt", "genPartIdx", "mvaNoIso_WP90"]
            + (["mvaFall17V2noIso_WPL"] if "mvaFall17V2noIso_WPL" in events.Electron.fields else [])
        ])
        return super().process(events)

    def select_lepton_jets(self, objs, cuts, is_data, **kwargs):
        """Read indices on actual FastJet constituents before and after the LJ cuts."""
        self.trace["id"] = previous.ak.to_list(objs["id"])
        raw = self.raw_photons
        stages = {name: selection.obj_cut_defs["photons"][name](dict(objs, photons=raw))
                  for name in cuts["obj"]["photons"]}
        passed = ak.ones_like(raw.pt, dtype=bool)
        for name, mask in stages.items():
            # Mask the raw collection with the production cut function, including its
            # ΔR calculation against the actual selected electrons of this ID choice.
            self.trace.setdefault("photon_cuts", {})[name] = ak.to_list(ak.fill_none(mask, False))
            passed = passed & ak.fill_none(mask, False)
        actual = ak.sort(objs["photons"].studySourceIdx, axis=1)
        assert ak.to_list(raw.studySourceIdx[passed]) == ak.to_list(actual)
        self.trace["passed_photons"] = ak.to_list(actual)
        self.trace["passed_electrons"] = ak.to_list(objs["electrons"].studySourceIdx)

        def photon_jets(ljs):
            return ak.to_list(ak.zip({"jet": ljs.idx, "photons": ljs.photons.studySourceIdx},
                                     depth_limit=2))

        self.trace["clustered"] = photon_jets(objs["ljs"])
        selected = super().select_lepton_jets(objs, cuts, is_data, **kwargs)
        for name in ("ljs", "egm_ljs", "candidate_egm_ljs"):
            self.trace[name] = photon_jets(selected[name])
        self.trace["menu"] = {stage: cuts[stage] for stage in ("obj", "lj", "postLj_obj", "evt")}
        return selected


def analyze(path, sample, metadata):
    """Run the original yield analysis and its ID/ABCD-histogram checks with traces."""
    processors = []

    def traced(*args, **kwargs):
        processor = MembershipProcessor(*args, **kwargs)
        processors.append(processor)
        return processor

    reference = utilities.is_exonanoaod(metadata["ntuple_format"])
    choices = ["Winter22_WP90"] if reference else ["Winter22_WP90", "Fall17V2_WPL"]
    with patch.object(previous, "ElectronIDProcessor", traced):
        audit = previous.analyze_file(path, sample, metadata, choices)
    audit["traces"] = {processor.choice: processor.trace for processor in processors}
    return audit


def run_worker(sample, files, metadata, output):
    """Collect signal-only chunk receipts under the ordinary campaign worker."""
    if not metadata or metadata["is_data"] or str(metadata["year"]) != "2024":
        raise ValueError(f"Expected 2024 signal simulation: {sample}, {metadata}")
    chunks = [analyze(path, sample, metadata) for path in files]
    util.save({"chunks": chunks, "sample": sample}, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("output", type=Path)
    parser.add_argument("--format", choices=["MiniAOD", "EXONanoAOD"], required=True)
    args = parser.parse_args()
    run_worker("signal_pilot", [args.path],
               dict(is_data=False, year="2024", skim_factor=1.0, ntuple_format=args.format), args.output)
