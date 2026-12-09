# -----------------------------------------------------------------------------
# plot_grid.py
# Plot the full verified Nano grid at 1 fb and under both model pole assignments.
# -----------------------------------------------------------------------------

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator, ScalarFormatter


parser = argparse.ArgumentParser(description="Plot both verified 2024 grid rankings")
parser.add_argument("directory", type=Path, help="Directory containing the two ranking CSVs")
directory = parser.parse_args().directory
with (directory / "grid-reference-ranking.csv").open(newline="") as source:
    reference = list(csv.DictReader(source))
with (directory / "grid-conditional-model-ranking.csv").open(newline="") as source:
    model = list(csv.DictReader(source))

masses = (100, 150, 200, 500, 800, 1000)
dark_masses = (0.25, 1.2, 5.0)
channels = (("SR_4mu", "4Mu", r"$4\mu$"), ("SR_2mu2e", "2Mu2E", r"$2\mu2e$"))
colors = ("#526077", "#00736E", "#0067A8", "#B04E00", "#A12269", "#563AA1")
markers = ("o", "s", "^", "o", "D", "v")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.labelsize": 11,
    "axes.titlesize": 12, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#778594", "axes.labelcolor": "#172C43",
    "xtick.color": "#31475C", "ytick.color": "#31475C", "text.color": "#172C43",
    "pdf.fonttype": 42,
})

with PdfPages(directory / "grid-rankings.pdf", metadata={
    "Title": "2024 SIDM signal grid", "Subject": "Verified EXONanoAOD projections and rankings",
}) as pdf:
    for conditional in (False, True):
        fig, axes = plt.subplots(2, 3, figsize=(11.7, 8.3), sharex="col", sharey="row")
        fig.subplots_adjust(left=0.091, right=0.977, bottom=0.147, top=0.765,
                            wspace=0.145, hspace=0.16)
        fig.text(0.091, 0.939, "2024 SIDM signal grid", fontsize=21, weight="bold")
        if conditional:
            subtitle = "Direct-channel ranks under two bound-state pole assignments"
            note = ("Rank 1 gives the highest direct yield per channel across all 90 hypotheses. "
                    "Lines use the pole selected by bound-state overlap.\n"
                    "Crosses show changed ranks with the original pole assignment. Dashed mass "
                    "curves flag the unresolved 800 and 1000 GeV rates.")
            source_note = (r"DarkCast branching and common $\beta=\mathrm{BR}(B\to Z_dZ_d)$. "
                           "Ranks assume fixed background within each channel. MC errors on yields are in the CSV.")
        else:
            subtitle = "Direct-channel yield at 1 fb of generated-channel cross section"
            note = ("Nominal pileup weights. Error bars give MC statistical precision "
                    "from the selected-event sum of squared weights.")
            source_note = (r"2024 EXONanoAOD v2 · 3,888,000 generated events · "
                           r"$109.29\,\mathrm{fb}^{-1}$ verified trigger exposure")
        fig.text(0.091, 0.885, subtitle, fontsize=13)
        keys = [Line2D([], [], color=c, marker=m, linewidth=1.35, markersize=4,
                       linestyle="--" if conditional and mass >= 800 else "-",
                       label=str(mass)) for mass, c, m in zip(masses, colors, markers)]
        fig.legend(handles=keys, title=r"$m_B$ [GeV]", ncol=6, frameon=False,
                   loc="center", bbox_to_anchor=(0.535, 0.829), columnspacing=2.0)

        points_plotted = 0
        for row, (channel, generated, channel_label) in enumerate(channels):
            for col, dark_mass in enumerate(dark_masses):
                ax = axes[row, col]
                ax.set_xscale("log")
                ax.grid(axis="y", color="#DCE4EA", linewidth=0.7)
                ax.set_axisbelow(True)
                if row == 0:
                    ax.set_title(rf"$m_{{Z_d}}={dark_mass:g}\ \mathrm{{GeV}}$", pad=8)
                if col == 0:
                    label = "Rank by expected signal yield" if conditional else "Expected events per 1 fb"
                    ax.set_ylabel(channel_label + "\n" + label)
                if conditional:
                    ax.set_yscale("log")
                    ax.set_ylim(107, 0.85)
                    ax.set_yticks([1, 3, 10, 30, 90])
                    ax.yaxis.set_major_formatter(ScalarFormatter())
                    ax.yaxis.set_minor_locator(NullLocator())
                else:
                    ax.set_ylim((-2.0, 58) if row == 0 else (-0.8, 24.5))

                for mass, color, marker in zip(masses, colors, markers):
                    table = model if conditional else reference
                    points = sorted(
                        (point for point in table
                         if point["reconstructed_channel"] == channel
                         and float(point["mZd_GeV"]) == dark_mass and int(point["mB_GeV"]) == mass
                         and (conditional or point["generated_channel"] == generated)),
                        key=lambda point: float(point["ctau_mm"]),
                    )
                    if len(points) != 5:
                        raise ValueError(f"Expected five lifetimes for {channel}, {mass}, {dark_mass}")
                    lifetime = [float(point["ctau_mm"]) for point in points]
                    points_plotted += len(points)
                    if conditional:
                        ranks = [int(point["rank_direct_overlap_assignment"]) for point in points]
                        original = [int(point["rank_direct_as_written"]) for point in points]
                        ax.plot(lifetime, ranks, marker=marker, color=color, linewidth=1.25,
                                markersize=3.8, linestyle="--" if mass >= 800 else "-")
                        for ctau, rank, alternative in zip(lifetime, ranks, original):
                            if rank != alternative:
                                ax.plot(ctau, alternative, marker="x", linestyle="none",
                                        color=color, markersize=3.7, alpha=0.70)
                    else:
                        events = [float(point["nominal_events_per_fb"]) for point in points]
                        error = [float(point["nominal_events_per_fb_mc_error"]) for point in points]
                        ax.errorbar(lifetime, events, yerr=error, marker=marker, color=color,
                                    linewidth=1.25, elinewidth=0.8, markersize=3.8, capsize=1.6)
        if points_plotted != 180:
            raise ValueError(f"Expected all 90 hypotheses in two channels, got {points_plotted}")
        fig.text(0.535, 0.091, r"Proper decay length $c\tau$ [mm]", ha="center", fontsize=12)
        fig.text(0.091, 0.049 if conditional else 0.057, note, fontsize=8.4, linespacing=1.3)
        fig.text(0.091, 0.018 if conditional else 0.027, source_note, fontsize=8.4)
        fig.text(0.977, 0.019, "2 / 2" if conditional else "1 / 2", ha="right", fontsize=8.4)
        pdf.savefig(fig)
        plt.close(fig)
