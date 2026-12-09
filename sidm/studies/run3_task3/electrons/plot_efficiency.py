#!/usr/bin/env python3
# --------------------------------------------------------------------------
# plot_efficiency.py the SIDM electron-ID comparison
# Plot electron ID pass fractions in bins of dark-photon transverse flight.
# --------------------------------------------------------------------------
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(directory):
    """Draw each lifetime separately using the denominators in efficiency_vs_lxy.csv."""
    with (directory/"efficiency_vs_lxy.csv").open() as src:
        rows = [r for r in csv.DictReader(src) if r["format"]=="rebuilt"]
    choices = [
        ("wpl","Fall17V2 WPL","#182738","o"),
        ("tuned","Winter22 tuned","#b44a29","D"),
        ("wp90","Winter22 WP90","#00756f","s"),
        ("wp80","Winter22 WP80","#6975ad","^"),
    ]
    labels = ["0–1","1–5","5–15","15–30","30–60","≥60"]
    fig, axes = plt.subplots(1,3,figsize=(13.4,4.9),sharey=True)
    for ax, point, title in zip(axes, ["0p2","2p0","19p0"],["0.2 mm","2 mm","19 mm"]):
        for j,(key,name,color,marker) in enumerate(choices):
            bins = [r for r in rows if r["point"]==point and r["choice"]==key]
            assert len(bins)==len(labels)
            xs,ys,lower,upper = [],[],[],[]
            for k,row in enumerate(bins):
                if int(row["eligible"]):
                    p=float(row["efficiency"])
                    xs.append(k+(j-1.5)*0.10)
                    ys.append(100*p)
                    lower.append(max(0,100*(p-float(row["wilson95_low"]))))
                    upper.append(max(0,100*(float(row["wilson95_high"])-p)))
            ax.errorbar(xs,ys,yerr=[lower,upper],color=color,fmt=marker,
                        label=name,markersize=4.8,elinewidth=1.1,capsize=2)
        counts=[r["eligible"] for r in bins]
        ax.set_xticks(range(len(labels)),[f"{lab}\n({n})" for lab,n in zip(labels,counts)])
        ax.set_xlim(-0.55,5.55)
        ax.set_ylim(-2,102)
        ax.set_title(r"$c\tau$ = "+title,loc="left",fontweight="bold",fontsize=13)
        ax.grid(axis="y",alpha=0.20)
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(axis="x",length=0,labelsize=9)
    axes[0].set_ylabel("Electron ID efficiency (%)")
    fig.subplots_adjust(left=.075,right=.985,top=.75,bottom=.24,wspace=.17)
    fig.text(.075,.945,"2024 SIDM 2μ2e simulation",size=16,weight="bold")
    handles, names = axes[0].get_legend_handles_labels()
    fig.legend(handles,names,loc="upper left",bbox_to_anchor=(.064,.91),ncol=4,frameon=False)
    fig.text(.5,.10,r"Dark-photon $L_{xy}$ (cm)   ·   eligible reconstructed electrons in parentheses",ha="center")
    fig.text(.5,.046,"MiniAOD-made ntuples   ·   generator-matched electrons   ·   bars show 95% Wilson counting intervals",ha="center",size=9,color="#465568")
    fig.savefig(directory/"efficiency_vs_lxy.png",dpi=165,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("directory",type=Path)
    plot(parser.parse_args().directory)
