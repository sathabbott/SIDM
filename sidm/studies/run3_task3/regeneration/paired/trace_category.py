# -----------------------------------------------------------------------------
# trace_category.py
# Inspect the selected lepton jets just before event cuts for one verified
# simulated CMS event in both formats.
# -----------------------------------------------------------------------------
import argparse
import csv
import json
from pathlib import Path

import awkward as ak
from coffea.nanoevents import NanoEventsFactory

from sidm.tools.llpnanoaodschema import LLPNanoAODSchema
from sidm.tools.sidm_processor import SidmProcessor


def describe(collection):
    """Return the available kinematics and constituents for one event."""
    fields = ('pt', 'eta', 'phi', 'mass', 'outerEta', 'outerPhi', 'displacedID',
              'muon_n', 'pfMu_n', 'dsaMu_n', 'electron_n', 'photon_n', 'egm_n',
              'nSegments', 'nDTSegments',
              'nCSCSegments', 'trkNumCSCHits', 'good_matched_muons')
    fields += tuple(f'muonMatch{slot}{suffix}' for slot in range(1, 6)
                    for suffix in ('', 'idx'))
    output = {}
    for name in fields:
        if name not in collection.fields:
            continue
        values = collection[name]
        if name == 'good_matched_muons':
            values = values[['pt', 'outerEta', 'outerPhi', 'numMatch']]
        output[name] = ak.to_list(values)
    return output


def describe_jets(jets):
    """Return jet four-momenta and the reconstructed constituents that set them."""
    result = describe(jets)
    for quantity in ('pt', 'eta', 'phi', 'mass'):
        result[quantity] = ak.to_list(getattr(jets, quantity))
    for constituent in ('pfMuons', 'dsaMuons', 'electrons', 'photons'):
        if constituent in jets.fields:
            result[constituent] = describe(jets[constituent])
    return result


class TraceCategory(SidmProcessor):
    """Record the lepton-jet candidates before the ordinary event selection."""

    def select_lepton_jets(self, objs, cuts, is_data, *, built_from=None):
        """Keep the existing algorithm and capture the objects it passes to event cuts."""
        selected = super().select_lepton_jets(objs, cuts, is_data, built_from=built_from)
        self.before_event_cuts = {
            key: describe_jets(selected[key]) if key.endswith('ljs') else describe(selected[key])
            for key in ('muons', 'dsaMuons', 'ljs', 'candidate_ljs',
                        'candidate_mu_ljs', 'candidate_egm_ljs')
            if key in selected
        }
        return selected


def trace(manifest, out, sample, chunk, run, lumi, event, channel):
    """Find one matched event and run its working channel in both formats."""
    with manifest.open(newline='') as handle:
        rows = [row for row in csv.DictReader(handle)
                if (row['sample'], row['chunk']) == (sample, chunk)]
    assert len(rows) == 1, (sample, chunk)
    row = rows[0]
    routes = {}
    for fmt, ntuple_format in [('reference', 'EXONanoAOD'), ('rebuilt', 'MiniAOD')]:
        path = row[fmt]
        meta = dict(dataset=sample, filename=path, entrystart=0, entrystop=int(row['expected']),
                    is_data=False, year='2024', production='run3_v2',
                    ntuple_format=ntuple_format, skim_factor=1.0)
        events = NanoEventsFactory.from_root({path: 'Events'}, schemaclass=LLPNanoAODSchema,
                                             metadata=meta, mode='virtual').events()
        event_mask = ((events.run == run) & (events.luminosityBlock == lumi)
                      & (events.event == event))
        events = events[event_mask]
        assert len(events) == 1, (fmt, run, lumi, event)
        proc = TraceCategory([channel], ['abcd_limits_data'], corrections=None,
                             unweighted_hist=True)
        output = proc.process(events)[sample]
        routes[fmt] = dict(
            input_pf=describe(events.Muon),
            input_dsa=describe(events.DSAMuon),
            before_event_cuts=proc.before_event_cuts,
            raw_cutflow={cut: int(value['raw'])
                         for cut, value in output['cutflow'][channel].rows.items()},
        )
    out.write_text(json.dumps(dict(sample=sample, chunk=chunk, run=run, lumi=lumi, channel=channel,
                                   event=event, formats=routes), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('sample')
    parser.add_argument('chunk')
    for name in ('run', 'lumi', 'event'):
        parser.add_argument(name, type=int)
    parser.add_argument('--channel', choices=('SR_4mu', 'SR_2mu2e'), default='SR_4mu')
    trace(**vars(parser.parse_args()))
