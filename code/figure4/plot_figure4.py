"""Figure 4. Co-evolution with YeaG nominates YcgB and YeaH.

  A  design of the screen (schematic)
  B  co-evolution against distance to the induction template of Figure 1
  C  YeaG, YeaH and YcgB across nitrogen starvation, fold change over the pre-onset baseline, mean +/- SEM of three replicates
  D  beta-galactosidase induction in the three deletions (the one experiment that carried all three)
  E  apparent half-lives in wild type against the yeaH and the ycgB deletion
  F  AlphaFold 3 model of the YcgB-YeaH heterodimer (image rendered with PyMOL, assets/figure4/)

The panels are drawn by panels_figure4.py; this script lays them out in two rows (2.10 and 1.86 in) and saves the figure.

Reads   output/intermediate/: coev_yeaG_normalised.tsv, coev_with_class.tsv (the builder scripts of this folder),
        template_distance_all_proteins.csv, fig1_trajectories_A1_k5.csv (Figure 1 chain), fig3_halflives_by_strain.tsv
        (Figure 3 chain); the time-course peptide tables (load_prefrac) and the beta-galactosidase plates (load_miller);
        assets/figure4/ycgB_yeaH_complex_cartoon.png and ycgB_yeaH_complex_marker.png
Writes  output/figures/Figure_4.png (250 dpi) and Figure_4.pdf; prints the numbers shown in panels B to E

Usage:  python -I -B code/figure4/plot_figure4.py
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
paths.use("figure4")
import panels_figure4 as P4

# Row 1: the design, the scatter (widest, because it carries labels on both sides) and the time course, each in its slot
# of the reference grid. Row 2: beta-galactosidase, the two half-life panels and the heterodimer in the four slots of
# the last row of the grid; the key of the half-life panels hangs in one line below the two.
top1 = P4.TOP_IN; top2 = top1 + P4.H_ROW2 + P4.GAP_IN
cv = P4.Canvas(top2 + P4.H_ROW3 + P4.BOT_IN)

P4.panel_design(cv.axes(cv.slot("row1_left", top1)), "A")
out_B = P4.panel_scatter(cv.axes(cv.slot("row2_middle", top1)), "B")
out_C = P4.panel_induction(cv.axes(cv.slot("row2_right", top1)), "C")
out_D = P4.panel_beta_galactosidase(cv.axes(cv.slot("row3_first", top2)), "D")
rect1, rect2 = cv.slot("row3_second", top2), cv.slot("row3_third", top2)
ax1, ax2 = cv.axes(rect1), cv.axes(rect2)
out_E = P4.panel_half_lives(ax1, ax2, "E", P4.key_anchor(rect1, rect2))
P4.panel_complex(cv.axes(cv.slot("row3_fourth", top2)), "F")

cv.fig.savefig(paths.figure("Figure_4.pdf"), dpi=300)
cv.fig.savefig(paths.figure("Figure_4.png"), dpi=P4.DPI)
print("wrote", paths.figure("Figure_4.png"), f"/ .pdf   canvas {cv.w_in:.3f} x {cv.h_in:.3f} in")
print(json.dumps({"C": out_C, "D": out_D, "E": out_E, "B_n": out_B["n"], "B_rho": out_B["rho"],
                  "Q99": out_B["Q99"], "D01": out_B["D01"]}, ensure_ascii=False, indent=1))
P4.check_titles_and_edges(cv.fig)
print(json.dumps(out_E))
