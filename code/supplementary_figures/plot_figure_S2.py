"""Supplementary Figure S2. Co-evolution with YeaG across the proteome, and the module proteins in the deletion strains.

  A  example of a species-paired alignment, YeaG and YcgB (data/processed/coevolution/msa_panel.json)
  B  normalised co-evolution with YeaG, all scored proteins
  C  the ten highest-scoring proteins
  D  YeaG, YeaH and YcgB in wild type and the three deletion strains, label-free knockout set

The panels are drawn by code/figure4/panels_figure4.py; this script lays them out in two rows of 2.10 in, at the scale
of Figure 4 on a canvas of the same width with the block of panels in its middle, and saves the figure.

Reads   output/intermediate/coev_yeaG_normalised.tsv (code/figure4/normalize_coevolution.py), module_levels_per_run.csv
        (knockout_module_levels.py); data/processed/coevolution/msa_panel.json
Writes  output/figures/Figure_S2.png (250 dpi) and Figure_S2.pdf; prints the module levels of panel D (the folds of the
        text are asserted)

Usage:  python -I -B code/supplementary_figures/plot_figure_S2.py
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
paths.use("figure4")
import panels_figure4 as P4

# Row 1: the alignment in its slot of the reference grid, moved to the left margin, and the histogram as far to its
# right as the third slot of row 1 of the grid is from the second. Row 2: the ten highest-scoring proteins and the
# module levels.
W_HIST = 3.70                                                 # width of the histogram: its two labels stay clear of the bars
top1 = P4.TOP_IN; top2 = top1 + P4.H_ROW2 + P4.GAP_IN
x_hist = P4.LEFT_IN + (P4.SLOT["row1_right"][0] - P4.SLOT["row1_middle"][0]) / P4.DPI; x_right = x_hist + W_HIST
cv = P4.Canvas(top2 + P4.H_ROW2 + P4.BOT_IN, x_right + P4.RMARG_IN)
gutter = .85; w_levels = 3.00; x_levels = x_right - w_levels

P4.panel_alignment_example(cv.axes(cv.slot("row1_middle", top1, P4.LEFT_IN)), "A")
P4.panel_all_proteins(cv.axes(cv.box(x_hist, top1, W_HIST, P4.H_ROW2)), "B")
P4.panel_top_ten(cv.axes(cv.box(P4.LEFT_IN, top2, x_levels - gutter - P4.LEFT_IN, P4.H_ROW2)), "C")
out_D = P4.panel_module_levels(cv.axes(cv.box(x_levels, top2, w_levels, P4.H_ROW2)), "D")

cv.fig.savefig(paths.figure("Figure_S2.pdf"), dpi=300)
cv.fig.savefig(paths.figure("Figure_S2.png"), dpi=P4.DPI)
print("wrote", paths.figure("Figure_S2.png"), f"/ .pdf   canvas {cv.w_in:.3f} x {cv.h_in:.3f} in; "
      f"the block of panels is {(cv.W - 2 * cv.x_off) / P4.DPI:.2f} in wide")
print("D:", json.dumps(out_D))
P4.check_titles_and_edges(cv.fig)
