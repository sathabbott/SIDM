# -----------------------------------------------------------------------------
# plot_shapes.py
# Plot the two matched formats from verified, pre-luminosity mass-bin sums.
# -----------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


def plot(folder, efficiencies):
    """Draw both ABCD planes, one page per generated point and reconstructed channel."""
    with (folder / 'mass-shapes.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    points = sorted({r['point'] for r in rows})
    with efficiencies.open() as handle:
        settings = {r['point']: r for r in csv.DictReader(handle)}
    colors = ['#2D6395', '#A34C1C']
    formats = ['EXONanoAOD', 'MiniAOD_made']
    plane_labels = {'iso_dphi': r'Isolation vs. $|\Delta\phi|$', 'iso_iso': 'Two isolations'}
    with PdfPages(folder / 'mass-overlays.pdf') as pdf:
        for point in points:
            for ch, label in [('SR_4mu', r'$4\mu$'), ('SR_2mu2e', r'$2\mu 2e$')]:
                fig, axes = plt.subplots(2, 4, figsize=(12.2, 7.7))
                fig.subplots_adjust(top=.80, bottom=.15, left=.076, right=.986,
                                    hspace=.57, wspace=.36)
                fig.text(.075,.94,f'{point}  |  Reconstructed {label}',fontsize=22)
                s = settings[point]
                generated = {'2Mu2E': r'$2\mu 2e$', '4Mu': r'$4\mu$'}[s['generated']]
                subtitle = (f'2024 SIDM simulation     •     Generated {generated}     •     '
                            rf'$m_B={s["mB_GeV"]}$ GeV,  $m_{{Z_D}}={s["mZd_GeV"]}$ GeV,  '
                            rf'$c\tau={s["ctau_mm"]}$ mm     •     Tuned Winter22')
                fig.text(.075,.90,subtitle,
                         fontsize=10, color='#38495A')
                for col, region in enumerate('ABCD'):
                    for row_index, (plane, title) in enumerate(plane_labels.items()):
                        ax = axes[row_index,col]
                        subset = [r for r in rows if r['point']==point and r['channel']==ch and
                                  r['plane']==plane and r['region']==region]
                        for k, (fmt,color) in enumerate(zip(formats,colors)):
                            weight, variance = {}, {}
                            for variation in ('uncorrected','nominal','pileupUp','pileupDown'):
                                bins = sorted((r for r in subset if r['format']==fmt and
                                               r['variation']==variation), key=lambda r:float(r['low']))
                                edges = np.array([float(r['low']) for r in bins] + [float(bins[-1]['high'])])
                                weight[variation] = np.array([float(r['sumw']) for r in bins])
                                variance[variation] = np.array([float(r['sumw2']) for r in bins])
                            ax.stairs(weight['uncorrected'],edges,color=color,linestyle=':',lw=1.2)
                            ax.stairs(weight['nominal'],edges,color=color,linestyle=['-','--'][k],lw=1.4)
                            lower=np.minimum.reduce([weight[v] for v in ('nominal','pileupUp','pileupDown')])
                            upper=np.maximum.reduce([weight[v] for v in ('nominal','pileupUp','pileupDown')])
                            ax.stairs(upper,edges,baseline=lower,fill=True,color=color,alpha=.19)
                            centers=edges[:-1]*(edges[1:]/edges[:-1])**([.42,.58][k])
                            filled=weight['nominal']>0
                            errors = np.sqrt(variance['nominal'])
                            ax.errorbar(centers[filled],weight['nominal'][filled],yerr=errors[filled],
                                        fmt=['o','s'][k],color=color,ms=2.5,lw=.75,capsize=1.8)
                        ax.set_xscale('log')
                        ticks=[150,400,1000,2500]
                        ax.set_xticks(ticks,labels=['150','400','1000','2500'])
                        ax.minorticks_off()
                        ax.set_xlim(edges[0],edges[-1])
                        ax.set_ylim(bottom=0,top=max(1.,ax.get_ylim()[1]))
                        ax.set_title(f'{title}  ·  {region}',fontsize=10.5,loc='left')
                        ax.tick_params(labelsize=8.5)
                        ax.spines[['top','right']].set_visible(False)
                        ax.grid(axis='y',alpha=.16)
                        if col==0:
                            ax.set_ylabel('Weighted events / bin',fontsize=9)
                        if row_index==1:
                            ax.set_xlabel(r'$m_{\mathrm{LJ,LJ}}$ [GeV]',fontsize=10)
                handles=[Line2D([],[],color=colors[0],marker='o',ms=3,label='EXONanoAOD'),
                         Line2D([],[],color=colors[1],marker='s',ms=3,ls='--',label='MiniAOD-made'),
                         Line2D([],[],color='0.35',ls=':',label='Uncorrected'),
                         Patch(color='0.5',alpha=.2,label='Pileup up/down envelope')]
                fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.068,.883),
                           frameon=False,ncols=4,fontsize=9)
                fig.text(.075,.048,'Steps show weight sums before luminosity scaling. Bars show '
                         r'$\sqrt{\sum w^2}$ for each format. Overflow is included in the last bin.',
                         color='#38495A',fontsize=9)
                pdf.savefig(fig)
                plt.close(fig)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('efficiencies',type=Path,help='Eight-point normalization efficiencies.csv')
    args=parser.parse_args()
    plot(args.folder,args.efficiencies)
