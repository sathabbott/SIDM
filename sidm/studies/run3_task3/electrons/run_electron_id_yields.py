# -----------------------------------------------------------------------------
# run_electron_id_yields.py
# Trace region-A electromagnetic lepton jet composition on matched simulation.
# -----------------------------------------------------------------------------
import argparse
import json
import sys
from pathlib import Path
from unittest.mock import patch

import awkward as ak
import numpy as np
import uproot
from coffea import util
from coffea.nanoevents import NanoEventsFactory

from sidm import BASE_DIR
from sidm.definitions.hists import abcd_ljs, hist_defs
from sidm.tools import selection, utilities
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.tools.sidm_processor import SidmProcessor


sys.path.insert(0, str(Path(BASE_DIR) / "studies/limit_plotting"))
from sidm.studies.limit_plotting import shape_tools  # pylint: disable=wrong-import-position


CHANNEL = "SR_2mu2e"
PILOT_CHANNEL = "2mu2e"
HIST = "abcd6d_2mu2e"
NOMINAL = shape_tools.NOMINAL
shape_tools.dt.use_campaign("systematics_v4")
CHOICES = {"off": None, "Fall17V2_WPL": "mvaFall17V2noIso_WPL",
           "Winter22_WP80": "mvaNoIso_WP80", "Winter22_WP90": "mvaNoIso_WP90",
           "Winter22_tuned": "mvaNoIso"}


def nominal_region_a(objs, _events):
    """Return selected IDs and ABCD partner constituents for events in nominal A."""
    hist_def = hist_defs[HIST]
    hist_mask = hist_def.evt_mask(objs)
    ids = objs["id"][hist_mask]
    variables = {axis.name: axis.fill_func(objs, hist_mask) for axis in hist_def.axes}
    mask = (
        (variables["iso0"] < NOMINAL.iso_cut) & (variables["iso1"] < NOMINAL.iso_other)
        & (variables["abs_dphi"] >= NOMINAL.dphi_cut)
        & (variables["ljlj_mass"] >= NOMINAL.mass_floor)
        & (variables["disp0"] < NOMINAL.pixel_hit_max)
        & (variables["disp1"] >= NOMINAL.lost_hit_min)
    )
    mask = ak.fill_none(mask, False)
    partner = abcd_ljs(objs, hist_mask)[mask, 1]
    n_electrons = ak.num(partner.electrons, axis=-1)
    n_photons = ak.num(partner.photons, axis=-1)
    valid = (
        (partner.muon_n == 0)
        & (n_electrons == partner.electron_n)
        & (n_photons == partner.photon_n)
        & (n_electrons + n_photons >= 1)
    )
    if not ak.all(valid):
        bad = ak.to_list(ak.zip({
            "idx": partner.idx, "muon_n": partner.muon_n, "electron_n": partner.electron_n,
            "photon_n": partner.photon_n, "n_electrons": n_electrons, "n_photons": n_photons,
        })[~valid])
        raise ValueError(f"Nominal region A has invalid electromagnetic lepton jets: {bad}")
    selected = ids[mask]
    return ak.zip({
        "run": selected.run, "lumi": selected.lumi, "event": selected.event,
        "n_electrons": n_electrons, "n_photons": n_photons,
    })


def tuned_id(objs, cuts):
    """Apply the frozen score threshold in the Fall17V2 etaSC category."""
    electrons = objs["electrons"]
    score = ak.values_astype(electrons.mvaNoIso, np.float64)
    eta_sc = abs(ak.values_astype(electrons.eta, np.float64)
                 + ak.values_astype(electrons.deltaEtaSC, np.float64))
    cut = ak.where(eta_sc < 0.8, cuts[0], ak.where(eta_sc < 1.479, cuts[1], cuts[2]))
    return ak.fill_none(np.isfinite(eta_sc) & np.isfinite(score) & (score > cut), False)


class ElectronIDProcessor(SidmProcessor):
    """Use the same nominal menu and replace only its pre-clustering ID cut."""

    def __init__(self, choice, include_pilot=False):
        channels = [CHANNEL, PILOT_CHANNEL] if include_pilot else [CHANNEL]
        super().__init__(
            channels, [], corrections=None, unweighted_hist=True, debug=True,
            include_default_debug_branches=False, debug_suppress_failures=False,
            debug_branches={"category": lambda selected, events: selected["id"],
                            "region_A": nominal_region_a},
        )
        self.obj_defs["id"] = lambda events: ak.zip({
            "run": events.run, "lumi": events.luminosityBlock, "event": events.event,
        })
        self.choice = choice

    def build_cuts(self):
        """Retain all processor settings except the electron ID for this run."""
        menus = super().build_cuts()
        # The SR channel inherits the flags and appends the same cut again.
        # Keep it in its original position once to avoid a duplicate cutflow row.
        sr_events = menus[CHANNEL]["evt"]
        if sr_events.count("pass flags") == 2 and sr_events[-1] == "pass flags":
            sr_events.pop()
        for menu in menus.values():
            electrons = menu["obj"]["electrons"]
            if electrons.count("MVANonIso") != 1:
                raise ValueError(f"Expected exactly one MVANonIso cut, found {electrons}")
            if self.choice == "off":
                electrons.remove("MVANonIso")
            else:
                electrons[electrons.index("MVANonIso")] = "StudyElectronID"
        return menus

    def build_histograms(self):
        """Book the existing unit-weight ABCD histogram to verify event-ID counts."""
        from copy import deepcopy

        definition = deepcopy(hist_defs[HIST])
        definition.make_hist(HIST, self.channel_names)
        return {HIST: definition}


def event_keys(rows):
    """Convert a processor event-ID record array to sorted run, lumi, event triples."""
    return sorted((r["run"], r["lumi"], r["event"]) for r in ak.to_list(rows))


def analyze_file(path, sample, metadata, choices, thresholds=None, include_pilot=False):
    """Run the production processor over a matched simulation file for each ID choice."""
    route = "reference" if utilities.is_exonanoaod(metadata["ntuple_format"]) else "rebuilt"
    with uproot.open(path) as root_file:
        tree = root_file["Events"]
        if "genWeight" not in tree:
            raise ValueError(f"File is missing the simulation genWeight branch: {path}")
        n_events = tree.num_entries
        if not n_events:
            raise ValueError(f"Expected a nonempty simulation chunk: {path}")
        for choice in choices:
            field = CHOICES[choice]
            if field is not None and f"Electron_{field}" not in tree:
                raise ValueError(f"{path} is missing Electron_{field} for {choice}")
        if "Winter22_tuned" in choices and "Electron_deltaEtaSC" not in tree:
            raise ValueError(f"{path} is missing Electron_deltaEtaSC")
        ids = tree.arrays(["run", "luminosityBlock", "event"], library="np")
        input_ids = sorted(tuple(map(int, key)) for key in zip(
            ids["run"], ids["luminosityBlock"], ids["event"]))
        if len(set(input_ids)) != n_events:
            raise ValueError(f"Duplicate input event IDs in {path}")

    metadata = dict(metadata, dataset=sample, entrystart=0, entrystop=n_events, filename=path)
    events = NanoEventsFactory.from_root({path: "Events"}, schemaclass=LLPNanoAODSchema,
                                         metadata=metadata, mode="virtual").events()
    results = {}
    for choice in choices:
        print(f"{route} {path} ({n_events} events) | {choice}", flush=True)
        electron_cuts = selection.obj_cut_defs["electrons"]
        if choice == "Winter22_tuned":
            electron_cut = lambda objs: tuned_id(objs, thresholds)
        elif choice.startswith("Winter22_"):
            electron_cut = lambda objs: ak.values_astype(
                ak.fill_none(objs["electrons"][CHOICES[choice]], False), np.bool_)
        else:
            electron_cut = electron_cuts["MVANonIsoWPL"]
        processor = ElectronIDProcessor(choice, include_pilot=include_pilot)
        # Process raw; postprocess would add luminosity and cross-section normalization.
        with patch.dict(electron_cuts, StudyElectronID=electron_cut):
            result = processor.process(events)[sample]
        debug = result["debug"]["0.4"][CHANNEL]
        category = event_keys(debug["category"].value)
        region_a = event_keys(debug["region_A"].value)
        composition = ak.to_list(debug["region_A"].value)
        cutflow = {cut: int(row["raw"]) for cut, row in result["cutflow"][CHANNEL].rows.items()}
        expected_rows = ["None", *processor.build_cuts()[CHANNEL]["evt"]]
        if (result["metadata"]["n_evts"] != n_events or next(iter(cutflow.values())) != n_events
                or list(cutflow) != expected_rows or list(cutflow.values())[-1] != len(category)):
            raise ValueError(f"{route} {path} {choice} did not account for every entry or category ID")
        if len(set(category)) != len(category) or len(set(region_a)) != len(region_a):
            raise ValueError(f"{route} {path} {choice} returned duplicate selected IDs")
        if not set(region_a) <= set(category) <= set(input_ids):
            raise ValueError(f"{route} {path} {choice} returned IDs outside the selection")
        for plane in shape_tools.PLANES.values():
            raw_hist = shape_tools.region_shapes_6d(result, CHANNEL, plane, sample_name=sample,
                                                     regions=[shape_tools.SR_ABCD_REGION])
            histogram_count = raw_hist[shape_tools.SR_ABCD_REGION].sumw.sum()
            if histogram_count != len(region_a):
                raise ValueError(f"{route} {path} {choice}: traced {len(region_a)} Region A IDs, "
                                 f"but the unit-weight histogram has {histogram_count}")
        results[choice] = dict(category=category, region_A=region_a, cutflow=cutflow,
                               composition=composition)
        if include_pilot:
            pilot_debug = result["debug"]["0.4"][PILOT_CHANNEL]
            results[choice]["pilot"] = event_keys(pilot_debug["category"].value)
        print(f"  {len(category)} in {CHANNEL}; {len(region_a)} in nominal region A", flush=True)

    return dict(path=path, n_events=n_events, input_ids=input_ids, results=results, route=route)


def load_thresholds(path):
    """Read the three strict greater-than thresholds used by both formats."""
    data = json.loads(path.read_text())
    cuts = data["cuts"]
    if data["comparison"] != ">" or len(cuts) != 3 or not all(np.isfinite(cuts)):
        raise ValueError(f"Expected three strict score > threshold cuts in {path}")
    return cuts


def run_worker(sample, files, metadata, output):
    """Run all available choices on a Condor campaign chunk of one production format."""
    if metadata is None or metadata["is_data"] or str(metadata["year"]) != "2024":
        raise ValueError(f"Expected matched 2024 signal simulation metadata for {sample}: {metadata}")
    reference = utilities.is_exonanoaod(metadata["ntuple_format"])
    thresholds_path = Path(__file__).with_name("thresholds.json")
    cuts = load_thresholds(thresholds_path) if thresholds_path.exists() else None
    choices = [choice for choice in CHOICES if not (
        (reference and choice == "Fall17V2_WPL") or (cuts is None and choice == "Winter22_tuned"))]
    chunks = [analyze_file(path, sample, metadata, choices, cuts) for path in files]
    util.save(dict(chunks=chunks, thresholds=cuts, sample=sample), output)
    print(f"Saved: {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run one matched simulation pilot file locally")
    parser.add_argument("file")
    parser.add_argument("sample")
    parser.add_argument("output", type=Path)
    parser.add_argument("--format", choices=["EXONanoAOD", "MiniAOD"], required=True)
    parser.add_argument("--thresholds", type=Path, default=Path(__file__).with_name("thresholds.json"))
    args = parser.parse_args()
    threshold_cuts = load_thresholds(args.thresholds) if args.thresholds else None
    pilot_choices = [choice for choice in CHOICES if not (
       (args.format == "EXONanoAOD" and choice == "Fall17V2_WPL")
       or (threshold_cuts is None and choice == "Winter22_tuned"))]
    data = analyze_file(args.file, args.sample,
                        dict(year="2024", is_data=False, skim_factor=1.0, ntuple_format=args.format),
                        pilot_choices, threshold_cuts, include_pilot=True)
    args.output.write_text(json.dumps(data, indent=2) + "\n")
