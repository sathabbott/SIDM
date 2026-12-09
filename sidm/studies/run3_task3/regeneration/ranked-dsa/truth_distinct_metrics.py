"""Paired retention moments and flip identities within the existing truth class."""
import awkward as ak
import numpy as np


def measure(mask, keep_reference, keep_rebuilt, event_keys, event_fields):
    """Use signed Mini-minus-EXO retention changes and event as the cluster."""
    losses = mask & keep_reference & ~keep_rebuilt
    gains = mask & ~keep_reference & keep_rebuilt
    per_event = ak.sum(mask, axis=1)
    signed_change = ak.sum(gains, axis=1) - ak.sum(losses, axis=1)
    counts = dict(
        denominator=int(ak.sum(per_event)),
        eligible_events=int(ak.sum(per_event > 0)),
        both_kept=int(ak.sum(mask & keep_reference & keep_rebuilt)),
        both_removed=int(ak.sum(mask & ~keep_reference & ~keep_rebuilt)),
        reference_only=int(ak.sum(losses)),
        rebuilt_only=int(ak.sum(gains)),
        sum_n2=int(ak.sum(per_event**2)),
        sum_change2=int(ak.sum(signed_change**2)),
        sum_n_change=int(ak.sum(per_event * signed_change)),
    )
    changes = []
    for direction, selection in (("reference_only", losses), ("rebuilt_only", gains)):
        indices = ak.local_index(mask)[selection]
        for i in np.flatnonzero(ak.to_numpy(ak.num(indices))):
            identity = dict(zip(event_fields, map(int, event_keys[i])))
            for j in indices[i]:
                changes.append(dict(identity, dsa_index=int(j), direction=direction))
    assert len(changes) == counts["reference_only"] + counts["rebuilt_only"]
    return dict(counts=counts, changes=changes)
