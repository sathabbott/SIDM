# -----------------------------------------------------------------------------
# raw_worker.py
# Trace the raw SR categories and nominal region A in the 2024 signal simulation.
# -----------------------------------------------------------------------------
import argparse
import sys
from functools import partial
from pathlib import Path

import awkward as ak
import uproot
from coffea import util
from coffea.nanoevents import NanoEventsFactory

from sidm import BASE_DIR
from sidm.definitions.hists import hist_defs
from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.tools.sidm_processor import SidmProcessor

sys.path.insert(0, str(Path(BASE_DIR) / 'studies/limit_plotting'))
from sidm.studies.limit_plotting import shape_tools

shape_tools.dt.use_campaign('systematics_v4')
CHANNELS = ('SR_4mu', 'SR_2mu2e')


def event_ids(events):
    """Return the three CMS identifiers, which are unique within a generated file."""
    return ak.zip({'run': events.run, 'lumi': events.luminosityBlock, 'event': events.event})


def keys(ids):
    """Serialize sorted integer identifiers without carrying NanoEvents behaviors."""
    return sorted(zip(ak.to_list(ids.run), ak.to_list(ids.lumi), ak.to_list(ids.event))) if len(ids) else []


def region_a(channel, objs, _events):
    """Trace the same axes and nominal boundaries as the production ABCD histogram."""
    hist = hist_defs[shape_tools.SIXD_HISTS[channel]]
    keep = hist.evt_mask(objs)
    axes = {axis.name: axis.fill_func(objs, keep) for axis in hist.axes}
    cuts = shape_tools.NOMINAL
    second_leg = (axes['disp1'] >= cuts.lost_hit_min if channel == 'SR_2mu2e'
                  else axes['disp1'] < cuts.pixel_hit_max)
    selected = ((axes['iso0'] < cuts.iso_cut) & (axes['iso1'] < cuts.iso_other)
                & (axes['abs_dphi'] >= cuts.dphi_cut) & (axes['ljlj_mass'] >= cuts.mass_floor)
                & (axes['disp0'] < cuts.pixel_hit_max) & second_leg)
    return objs['id'][keep][ak.fill_none(selected, False)]


def run_file(path, sample, metadata):
    """Process both final states and verify all selected keys against raw output."""
    with uproot.open(path) as handle:
        tree = handle['Events']
        assert 'genWeight' in tree and tree.num_entries in (200, 500)
        arrays = tree.arrays(['run', 'luminosityBlock', 'event'], library='np')
        inputs = sorted(tuple(map(int, row)) for row in zip(
            arrays['run'], arrays['luminosityBlock'], arrays['event']))
    assert len(inputs) == len(set(inputs))
    meta = dict(metadata, dataset=sample, filename=path, entrystart=0, entrystop=len(inputs))
    events = NanoEventsFactory.from_root({path: 'Events'}, schemaclass=LLPNanoAODSchema,
                                         metadata=meta, mode='virtual').events()
    selections = {}
    for channel in CHANNELS:
        processor = SidmProcessor([channel], ['abcd_limits_data'], corrections=None, unweighted_hist=True,
                                  debug=True, include_default_debug_branches=False,
                                  debug_suppress_failures=False, debug_branches={
                                      'category': lambda objs, _: objs['id'],
                                      'region_A': partial(region_a, channel)})
        processor.obj_defs['id'] = event_ids
        result = processor.process(events)[sample]
        debug = result['debug']['0.4'][channel]
        category, nominal = [keys(debug[name].value) for name in ('category', 'region_A')]
        cutflow = {cut: int(row['raw']) for cut, row in result['cutflow'][channel].rows.items()}
        assert int(result['metadata']['n_evts']) == next(iter(cutflow.values())) == len(inputs)
        assert len(category) == len(set(category)) == next(reversed(cutflow.values()))
        assert len(nominal) == len(set(nominal)) and set(nominal) <= set(category) <= set(inputs)
        for plane in shape_tools.PLANES.values():
            shapes = shape_tools.region_shapes_6d(result, channel, plane, sample_name=sample,
                                                  regions=[shape_tools.SR_ABCD_REGION])
            count = shapes[shape_tools.SR_ABCD_REGION].sumw.sum()
            assert count == len(nominal), (path, channel, plane, count, len(nominal))
        selections[channel] = dict(category=category, region_A=nominal, cutflow=cutflow)
    assert not set(selections['SR_4mu']['category']) & set(selections['SR_2mu2e']['category'])
    return dict(path=path, input_ids=inputs, selections=selections)


def run(args, files, metadata, source):
    """Run the requested raw comparison from the registered simulation catalog."""
    assert source in ('signal_run3_matched_2024.yaml:exoNanoAOD_v2',
                      'signal_run3_matched_2024.yaml:miniaod_ws20')
    assert metadata['is_data'] is False and str(metadata['year']) == '2024' and metadata['production'] == 'run3_v2'
    assert (not args.allow_data and args.corrections == 'none' and args.unweighted_hist
            and not args.syst_hists and args.electron_id == 'default'
            and args.hist_collections == 'abcd_limits_data' and tuple(args.channels.split(',')) == CHANNELS
            and args.monitor_corrections in ('none', '') and args.selections_cfg == 'configs/selections.yaml')
    chunks = [run_file(path, args.sample, metadata) for path in files]
    util.save(dict(sample=args.sample, catalog=source, metadata=metadata, chunks=chunks), args.output)


def main():
    """Independently check raw selection in the two matched pilot pairs."""
    from sidm.tools.utilities import make_fileset

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    catalog = "signal_run3_matched_2024.yaml"
    points = ["2Mu2E_500GeV_1p2GeV_19p0mm", "4Mu_1000GeV_1p2GeV_0p96mm"]
    for route, dataset in (("reference", "exoNanoAOD_v2"), ("rebuilt", "miniaod_ws20")):
        target = args.out / route / "chunks"
        target.mkdir(parents=True, exist_ok=True)
        fileset = make_fileset(points, dataset, max_files=1, location_cfg=catalog, replace_xcache=True)
        for sample, record in fileset.items():
            metadata = record["metadata"]
            assert metadata["is_data"] is False and str(metadata["year"]) == "2024"
            assert metadata["production"] == "run3_v2"
            path, = record["files"]
            result = run_file(path, sample, metadata)
            util.save(dict(sample=sample, catalog=f"{catalog}:{dataset}", metadata=metadata,
                           chunks=[result]), str(target / f"{sample}.coffea"))
            print(f"Verified {sample}: {len(result['input_ids'])} input events in {route}.")


if __name__ == "__main__":
    main()
