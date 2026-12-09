# -----------------------------------------------------------------------------
# compare_mass.py
# Compare independent v2 and paired signal mass spectra using the same ABCD bins.
# -----------------------------------------------------------------------------
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from scipy.stats import binomtest, fisher_exact

from sidm.studies.run3_task3.regeneration.paired.compare_grid import mean_error, read_csv


def read_old_shapes(path):
    """Index the existing-bin v2 shapes by point, region, weight and mass bin."""
    shapes = {}
    for row in read_csv(path):
        key = (row['sample'], row['reconstructed_channel'], row['plane'], row['region'],
               row['weight'], float(row['mass_low_GeV']), float(row['mass_high_GeV']))
        if key in shapes:
            raise ValueError(f'Duplicate old v2 mass bin {key}.')
        shapes[key] = row
    return shapes


def raw_count(sumw, sumw2):
    """Recover an integer count after reversing the luminosity scale."""
    count = round(sumw)
    assert count >= 0 and math.isclose(sumw, count, rel_tol=1e-8, abs_tol=1e-8)
    assert math.isclose(sumw2, count, rel_tol=1e-8, abs_tol=1e-8)
    return count


def plot_primary_region(path, rows):
    """Draw the independent nominal mass comparison in region A for both channels."""
    plots = defaultdict(list)
    for row in rows:
        if (row['plane'], row['region'], row['weight']) == ('iso_dphi', 'A', 'nominal'):
            plots[row['sample'], row['reconstructed_channel'], row['format']].append(row)
    points = sorted({sample for sample, _, _ in plots})
    channels = [('SR_4mu', r'$4\mu$'), ('SR_2mu2e', r'$2\mu2e$')]
    with PdfPages(path) as pdf:
        for sample in points:
            fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), sharex=True)
            fig.subplots_adjust(top=.79, bottom=.22, left=.09, right=.97, wspace=.27)
            fig.suptitle(f'{sample}  |  Nominal region A', x=.09, y=.97, ha='left')
            for channel_index, (channel, label) in enumerate(channels):
                ax = axes[channel_index]
                exo = sorted(plots[sample,channel,'EXONanoAOD'], key=lambda r:r['low_GeV'])
                mini = sorted(plots[sample,channel,'MiniAOD_made'], key=lambda r:r['low_GeV'])
                edges = [r['low_GeV'] for r in exo] + [exo[-1]['high_GeV']]
                for rows_for_plot, prefix, name, color, offset, marker in (
                    (exo, 'old', 'Independent v2 EXONanoAOD', '#494E50', .50, 'D'),
                    (exo, 'new', 'Paired EXONanoAOD', '#2D6395', .43, 'o'),
                    (mini, 'new', 'Paired MiniAOD-made', '#A34C1C', .57, 's'),
                ):
                    values = [r[f'{prefix}_rate'] for r in rows_for_plot]
                    errors = [r[f'{prefix}_mc_error'] for r in rows_for_plot]
                    centers = [lo*(hi/lo)**offset for lo, hi in zip(edges,edges[1:])]
                    populated = [i for i,value in enumerate(values) if value > 0]
                    ax.stairs(values, edges, label=name, color=color,
                              linestyle='--' if marker=='s' else '-', linewidth=1.1)
                    ax.errorbar([centers[i] for i in populated], [values[i] for i in populated],
                                yerr=[errors[i] for i in populated], color=color, fmt=marker,
                                markersize=3, linewidth=.8, capsize=2)
                ax.set(xscale='log', xlim=(edges[0], edges[-1]), xlabel=r'$m_{\mathrm{LJ,LJ}}$ [GeV]',
                       title=f'Reconstructed {label}')
                ax.set_xticks([150,400,1000,2500], labels=['150','400','1000','2500'])
                ax.minorticks_off()
                ax.set_ylim(bottom=0., top=max(.002, ax.get_ylim()[1]))
                ax.grid(axis='y', alpha=.20)
                ax.spines[['top','right']].set_visible(False)
            axes[0].set_ylabel('Pileup-weighted yield / generated event / bin')
            handles, labels = axes[0].get_legend_handles_labels()
            fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(.08,.91),
                       frameon=False, ncols=3, fontsize=9)
            fig.text(.09,.055,'Bars show empirical Monte Carlo standard errors. The CSV gives '
                     'raw count intervals and exact tests, including empty bins.', fontsize=8.5)
            pdf.savefig(fig)
            plt.close(fig)


def compare_mass(paired, independence, inventory, old_shapes_path):
    """Write per-bin yield rates, raw interval/tests and conditional raw shape tests."""
    old = read_old_shapes(old_shapes_path)
    grid = {row['sample']: int(row['nano_events']) for row in read_csv(inventory)}
    checked = {row['sample']: row for row in read_csv(independence)}
    coverage = {(row['point'], row['format']): int(row['generated'])
                for row in read_csv(paired / 'coverage.csv')}
    selected = defaultdict(lambda: [0, 0])
    output = []
    for row in read_csv(paired / 'mass-shapes.csv'):
        point, channel, plane, region, weight = (
            row[k] for k in ('point', 'channel', 'plane', 'region', 'variation')
        )
        low, high = float(row['low']), float(row['high'])
        group = point, channel, plane, region, row['format']
        old_row = old[point, channel, plane, region, weight, low, high]
        n_new, n_old = coverage[point, row['format']], int(old_row['generated_events'])
        assert n_new == int(checked[point]['fresh_unique'])
        assert n_old == grid[point] == int(checked[point]['old_events']) == int(checked[point]['old_unique'])
        assert int(checked[point]['fresh_old_overlap']) == 0
        w_new, q_new = float(row['sumw']), float(row['sumw2'])
        w_old = float(old_row['pre_lumi_sumw'])
        q_old = float(old_row['pre_lumi_sumw2'])
        assert min(w_new, q_new, w_old, q_old) >= 0 and math.isfinite(w_new+q_new+w_old+q_old)
        record = dict(
            sample=point, reconstructed_channel=channel, plane=plane, region=region,
            format=row['format'], weight=weight, low_GeV=low, high_GeV=high,
            new_generated=n_new, old_generated=n_old,
            new_sumw=w_new, new_sumw2=q_new, old_sumw=w_old, old_sumw2=q_old,
            new_rate=w_new/n_new, old_rate=w_old/n_old,
            new_mc_error=mean_error(w_new,q_new,n_new), old_mc_error=mean_error(w_old,q_old,n_old),
            new_count='', old_count='', new_rate_68_low='', new_rate_68_high='',
            old_rate_68_low='', old_rate_68_high='', exact_rate_p='',
            new_region_raw='', old_region_raw='', new_bin_fraction_in_region='',
            old_bin_fraction_in_region='', exact_shape_p='',
        )
        if weight == 'uncorrected':
            k_new, k_old = raw_count(w_new,q_new), raw_count(w_old,q_old)
            selected[group][0] += k_new
            selected[group][1] += k_old
            new_interval = binomtest(k_new,n_new).proportion_ci(.682689492, method='wilson')
            old_interval = binomtest(k_old,n_old).proportion_ci(.682689492, method='wilson')
            record.update(
                new_count=k_new, old_count=k_old,
                new_rate_68_low=new_interval.low, new_rate_68_high=new_interval.high,
                old_rate_68_low=old_interval.low, old_rate_68_high=old_interval.high,
                exact_rate_p=fisher_exact([[k_new,n_new-k_new],[k_old,n_old-k_old]])[1],
            )
        output.append((group, record))

    for group, row in output:
        if row['weight'] != 'uncorrected':
            continue
        k_new, k_old = row['new_count'], row['old_count']
        s_new, s_old = selected[group]
        assert max(s_new, k_new) <= row['new_generated']
        assert max(s_old, k_old) <= row['old_generated']
        row.update(new_region_raw=s_new, old_region_raw=s_old,
                   new_bin_fraction_in_region=k_new/s_new if s_new else '',
                   old_bin_fraction_in_region=k_old/s_old if s_old else '')
        if s_new and s_old:
            row['exact_shape_p'] = fisher_exact([[k_new,s_new-k_new],
                                                  [k_old,s_old-k_old]])[1]
    with (paired / 'independent-v2-mass-comparison.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=output[0][1])
        writer.writeheader()
        writer.writerows(row for _, row in output)
    plot_primary_region(paired / 'independent-v2-mass-overlays.pdf',
                        [row for _, row in output])
    print(f'Compared {len(output)} mass-bin rows at the existing binning.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('paired', 'independence', 'inventory', 'old_shapes_path'):
        parser.add_argument(name, type=Path)
    compare_mass(**vars(parser.parse_args()))
