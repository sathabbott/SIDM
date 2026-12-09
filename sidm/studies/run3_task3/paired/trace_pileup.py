# -----------------------------------------------------------------------------
# trace_pileup.py
# Save simulation event keys, ABCD coordinates and pileup weights together.
# -----------------------------------------------------------------------------
import re
from functools import partial

import awkward as ak
from sidm.definitions.hists import hist_defs


# Encode the chunk in an integer column while preserving the prefix.
CHUNK_PREFIXES = ('s', 'h', 'L')


def decode_chunk(index):
    """Restore the chunk name stored with each worker trace row."""
    prefix, number = divmod(int(index), 1000)
    if not 0 <= prefix < len(CHUNK_PREFIXES):
        raise ValueError(f"Unknown encoded chunk {index}")
    return f'{CHUNK_PREFIXES[prefix]}{number:03d}'


def event_keys(events):
    """Keep the generated chunk with each CMS key because event numbers repeat."""
    match = re.search(r'_([hsL])(\d{3})\.root$', events.metadata['filename'])
    if not match:
        raise ValueError(f"Unknown matched file {events.metadata['filename']}")
    chunk = int(match[2]) + 1000 * CHUNK_PREFIXES.index(match[1])
    return ak.zip(dict(run=events.run, lumi=events.luminosityBlock, event=events.event,
                       chunk=ak.full_like(events.event, chunk)))


def trace(objs, events, histogram=None):
    """Read the selected objects, axes and variations used for the production fill."""
    definition = hist_defs[histogram] if histogram else None
    mask = definition.evt_mask(objs) if definition else slice(None)
    ids = objs['trace_id'][mask]
    fields = {name: ids[name] for name in ids.fields}
    fields['nominal'] = objs['evt_weights'][mask]
    variations = objs['evt_weight_variations'][mask]
    fields.update({name: variations[name] for name in variations.fields})
    if definition and len(ids):
        fields.update({axis.name: axis.fill_func(objs, mask) for axis in definition.axes})
    return ak.zip(fields)


def attach(processor, metadata, source):
    """Add only diagnostic branches to the ordinary simulation worker."""
    if (metadata.get('is_data') is not False or str(metadata.get('year')) != '2024'
            or metadata.get('production') != 'run3_v2'):
        raise ValueError(f"Paired tracing requires explicit 2024 run3_v2 simulation metadata ({source}).")
    if processor.corrections != ['pileup'] or not processor.syst_hists:
        raise ValueError("Paired tracing requires pileup-only corrections and systematic histograms.")
    processor.obj_defs['trace_id'] = event_keys
    processor.debug = True
    processor.debug_suppress_failures = False
    processor.debug_branches = {
        'category': trace,
        'cube_4mu': partial(trace, histogram='abcd6d_4mu'),
        'cube_2mu2e': partial(trace, histogram='abcd6d_2mu2e'),
    }
