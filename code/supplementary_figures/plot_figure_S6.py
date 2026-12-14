"""Supplementary Figure S6. Native SEC-MS of nitrogen-starved wild-type lysate without added nucleotide (A) and with ATPgS (B).

The two panels are drawn by sec_panels.py (YeaG, YeaH, YcgB and the control HslU; profiles with the per-fraction loading
scale divided out, divided by their maximum; main peaks, monomer masses and hexamer positions on the calibration of each run).

Reads   the inputs of sec_panels.py (run sec_loading_scale_and_apparent_mass.py first)
Writes  output/figures/Figure_S6.png / .pdf and output/tables/Figure_S6_data.csv (the table behind the panels)

Usage:  python -I -B code/supplementary_figures/plot_figure_S6.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import paths
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import sec_panels as panelA_pm_atp

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}


def title(ax, lab, t, pad=6):
    ax.set_title(f"{lab}   {t}", loc="left", fontsize=8.6, fontweight="bold", pad=pad, color=INK)


def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)


# ================= Supplementary figure: native SEC-MS =================
fig = plt.figure(figsize=(9.6, 3.3))
gs = GridSpec(1, 2, figure=fig, wspace=.12, left=.075, right=.985, top=.80, bottom=.15)
axL, axR = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
table, cal = panelA_pm_atp.draw(axL, axR)
assert table.shape == (348, 7), table.shape          # 4 proteins x (34 + 50 fractions + 2 peak rows) + 2 x 2 hexamer rows
table.to_csv(paths.table("Figure_S6_data.csv"), index=False)
NAME = {"yeaG": "YeaG", "yeaH": "YeaH", "ycgB": "YcgB"}
h, l = axL.get_legend_handles_labels()
axL.legend(h, [NAME.get(x, x) for x in l], fontsize=6.2, frameon=False, loc="upper right")
axL.set_ylabel("Peak-normalized intensity", fontsize=7); axL.set_xlabel("Fraction", fontsize=7); axR.set_xlabel("Fraction", fontsize=7)
for ax in (axL, axR):
    for t in list(ax.texts):                                   # the run labels drawn by the panel module; the titles say it here
        if t.get_text() in ("no added nucleotide", "+ ATPγS"): t.remove()
    for ch in ax.child_axes: ch.set_xlabel("Apparent mass (kDa)", fontsize=6.4, labelpad=1)
title(axL, "A", "No added nucleotide", pad=24); title(axR, "B", "With ATPγS", pad=24)
fig.savefig(paths.figure("Figure_S6.pdf"), dpi=300); fig.savefig(paths.figure("Figure_S6.png"), dpi=250); plt.close(fig)
print(f"wrote {paths.figure('Figure_S6')}.png / .pdf")
