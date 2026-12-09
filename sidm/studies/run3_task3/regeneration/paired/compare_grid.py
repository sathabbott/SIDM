# -----------------------------------------------------------------------------
# compare_grid.py
# Compare fresh paired results with the corresponding independently made v2
# EXONanoAOD points. Use the raw binomial counts and weighted MC precision.
# -----------------------------------------------------------------------------
import argparse
import csv
import math
from pathlib import Path

from scipy.stats import binomtest, fisher_exact


def read_csv(path):
    """Read a verified campaign or comparison table."""
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def mean_error(sumw, sumw2, n):
    """Use the sample variance of the per-generated-event weight, including zeros."""
    var = (sumw2 - sumw**2 / n) / (n * (n - 1))
    assert var >= -1e-12
    return math.sqrt(max(0., var))


def compare(paired, inventory, independence, grid_coverage, grid_yields):
    """Write the independent v2 grid comparison."""
    inventory_totals = {row['sample']: int(row['nano_events']) for row in read_csv(inventory)}
    grid = {}
    for path in grid_yields:
        for row in read_csv(path):
            key = tuple(row[k] for k in ('sample', 'reconstructed_channel', 'region', 'weight'))
            assert key not in grid, key
            grid[key] = row
    denominators = {
        (r['point'], r['format']): int(r['generated'])
        for r in read_csv(paired / 'coverage.csv')
    }
    independent = {r['sample']: r for r in read_csv(independence)}
    old_totals = {}
    for path in grid_coverage:
        for row in read_csv(path):
            assert row['sample'] not in old_totals, row['sample']
            old_totals[row['sample']] = int(row['generated_events'])

    comparison = []
    for row in read_csv(paired / 'regions.csv'):
        if row['plane'] != 'iso_dphi':
            continue
        sample, channel, region, variation = (
            row[k] for k in ('point', 'channel', 'region', 'variation')
        )
        n = denominators[sample, row['format']]
        count = int(row['raw'])
        key = sample, channel, region, variation
        old = grid[key]
        old_n = int(old['generated_events'])
        assert old_n == old_totals[sample] == inventory_totals[sample], sample
        check = independent[sample]
        assert int(check['fresh_old_overlap']) == 0 and int(check['fresh_unique']) == n
        assert int(check['old_unique']) == int(check['old_events']) == old_n, sample
        assert 0 <= count <= n
        old_raw = int(grid[sample, channel, region, 'uncorrected']['count'])
        assert 0 <= old_raw <= old_n
        sumw, sumw2 = float(row['sumw']), float(row['sumw2'])
        old_sumw, old_sumw2 = (float(old[k]) for k in ('pre_lumi_sumw', 'pre_lumi_sumw2'))
        delta = sumw / n - old_sumw / old_n
        error = math.hypot(mean_error(sumw, sumw2, n), mean_error(old_sumw, old_sumw2, old_n))
        effective_new = sumw**2 / sumw2 if sumw2 else 0.
        effective_old = old_sumw**2 / old_sumw2 if old_sumw2 else 0.
        # For sparse regions the observed weighted variance can be zero even
        # though the selection probability is uncertain. Use the exact raw test.
        compare_normal = min(effective_new, effective_old, n-count, old_n-old_raw) >= 10
        interval = binomtest(count, n).proportion_ci(confidence_level=0.682689492,
                                                   method='wilson')
        comparison.append(dict(
            sample=sample, channel=channel, region=region, variation=variation,
            format=row['format'], new_generated=n, new_raw=count, old_generated=old_n,
            old_raw=old_raw, new_yield_over_generated=sumw / n,
            old_yield_over_generated=old_sumw / old_n, difference=delta, mc_error=error,
            new_raw_68_low=interval.low, new_raw_68_high=interval.high,
            difference_over_mc_error=delta / error if compare_normal and error else '',
            raw_fisher_p=(
                fisher_exact([[count, n-count], [old_raw, old_n-old_raw]])[1]
                if variation == 'uncorrected' else ''
            )
        ))
    with (paired / 'independent-v2-comparison.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=comparison[0])
        writer.writeheader()
        writer.writerows(comparison)
    print(f'Compared {len(comparison)} rows against complete v2 sample yields.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paired', type=Path)
    parser.add_argument('inventory', type=Path)
    parser.add_argument('independence', type=Path)
    parser.add_argument('--grid-coverage', type=Path, nargs='+', required=True)
    parser.add_argument('--grid-yields', type=Path, nargs='+', required=True)
    compare(**vars(parser.parse_args()))
