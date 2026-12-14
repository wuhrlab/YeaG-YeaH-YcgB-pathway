"""Supplementary Figure S7. Conservation across the YcgB family: per-column identity by position in E. coli YcgB.

One panel: identity of every position of E. coli YcgB across the two YcgB family alignments taken together (fraction of rows
carrying the E. coli residue among the rows with a residue at that position), the median over all positions (dashed line)
and the four residues of the predicted metal site (E95, H122, H127, E283; red points).

Reads   data/processed/structure/fig7_ycgB_conservation.tsv
Writes  output/figures/Figure_S7.png / .pdf and prints the median and the identity of the four site residues

Usage:  python -I -B code/supplementary_figures/plot_figure_S7.py
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"
CONS = "#c1272d"                                                            # the red of YcgB
SITE = [95, 122, 127, 283]
DPI = 250                                                                   # of the PNG
FIG_W, FIG_H = 7.10, 3.162

ycons = pd.read_csv(paths.data("structure", "fig7_ycgB_conservation.tsv"), sep="\t")

# The axes, in inches from the lower left corner of the figure: left, bottom, width, height (a plot of 5.70 x 2.42 in;
# the right margin holds the label of the median line).
AXES = (0.7192, 0.43974976296923396, 5.70, 2.422749229828875)

fig = plt.figure(figsize=(FIG_W, FIG_H))
ax = fig.add_axes([AXES[0] / FIG_W, AXES[1] / FIG_H, AXES[2] / FIG_W, AXES[3] / FIG_H])


def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)


ax.plot(ycons.pos, ycons.identity_gap_exclusive * 100, lw=.5, color=FAINT, zorder=2)
med = ycons.identity_gap_exclusive.median() * 100
ax.axhline(med, color=INK, lw=.9, ls=(0, (4, 3)), zorder=3)
ax.text(1.012, med, f"median {med:.0f}%", transform=ax.get_yaxis_transform(), fontsize=6.2, color=INK, ha="left", va="center",
        clip_on=False)   # in the right margin, at the end of its line
for r in SITE:
    row = ycons[ycons.pos == r].iloc[0]
    ax.scatter([r], [row.identity_gap_exclusive * 100], s=22, color=CONS, zorder=5, edgecolor="white", linewidth=.5)
    _dy = {95: 7, 122: 7, 127: 14, 283: 7}.get(r, 7)
    ax.annotate(f"{row.aa}{r}", (r, row.identity_gap_exclusive * 100), textcoords="offset points", xytext=(0, _dy), fontsize=5.8, color=CONS, ha="center")
ax.set_xlim(0, 511); ax.set_ylim(0, 118)
ax.set_xlabel("Position in YcgB", fontsize=7.2); ax.set_ylabel("Identity across the family (%)", fontsize=7.2); tidy(ax)
ax.set_title("Conservation across the YcgB family", loc="left", fontsize=8.6, fontweight="bold", pad=6, color=INK)

fig.savefig(paths.figure("Figure_S7.pdf"), dpi=300)
fig.savefig(paths.figure("Figure_S7.png"), dpi=DPI)
print(f"wrote {paths.figure('Figure_S7')}.png / .pdf: {FIG_W} x {FIG_H:.3f} in; axes {AXES[2]:.3f} x {AXES[3]:.3f} in")
x, y = ax.lines[0].get_data()
assert np.array_equal(x, ycons.pos.values) and np.array_equal(y, ycons.identity_gap_exclusive.values * 100) and len(x) == 510
print(f"  plotted: {len(x)} positions, median identity {med:.1f}%; site residues "
      + ", ".join(f"{ycons[ycons.pos == r].iloc[0].aa}{r} {ycons[ycons.pos == r].iloc[0].identity_gap_exclusive * 100:.2f}%" for r in SITE))
