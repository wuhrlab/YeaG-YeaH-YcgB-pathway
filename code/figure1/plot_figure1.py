"""Figure 1. Proteome remodeling during nitrogen starvation and the nomination of the candidates.

  A  Experimental design: workflow drawing and growth curve of the three cultures (panel_a.py)
  B  All quantified candidates against the induction template, as fold over the pre-onset baseline (3 to 5.75 h)
  C  The ten closest candidates, shaded by class

The panels are drawn by the functions of panels_figure1.py, which reads the tables; this script places them and saves the
figure. Two rows: the design on top; below it the candidates from the left margin and the ten closest candidates at the
right margin, 1.0 in apart.

Checks (the script fails if one does not hold): the automatic ticks of C; the figure holds the axes of the three panels and
nothing else, lettered A, B, C in order; row 2 is aligned with panel A; no two texts overlap; no text is cut by the edge of
the saved image; no key covers data.

Reads   output/intermediate/fig1_trajectories_A1_k5.csv            (build_timecourse_matrix.py)
        output/intermediate/candidates_ranked.csv                  (build_candidate_ranking.py)
        output/intermediate/template_distance_all_proteins.csv     (build_candidate_ranking.py)
        assets/figure1/workflow_strip.png                          (drawing)
Writes  output/figures/Figure_1.png / .pdf and prints the numbers shown in the panels and the growth statistics.

Usage:  python -I -B plot_figure1.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # python -I leaves the script dir out
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import panels_figure1 as P                      # the tables, the panels and the boxes of the layout
from panels_figure1 import panel_a

DPI = 200

# ---------------- layout, in inches ----------------
H = 6.0                                         # canvas height; the saved image ends below the last label
ROW2_TOP, ROW2_H = P.ROW2_TOP, P.PANEL_H        # the row below the design panel
GAP = 1.0                                       # between the two axes of row 2
W_TRAJ = P.RIGHT - P.CLOSEST_W - GAP - P.LEFT   # the candidates panel takes the width that the ten-closest panel leaves
# The saved image: this box of the canvas, in inches ((left, bottom), (right, top)); 1,977 x 1,155 pixels at 200 dpi.
CROP = Bbox([[-0.026902777777777748, 0.12215416666666457], [9.860450000000002, 5.898277777777778]])

fig = plt.figure(figsize=(P.W, H))
# ---------------- A: workflow + growth curve ----------------
axA1, axA2, drawn = P.draw_design(fig, P.box(fig, P.A1_X, P.A_TOP, P.A1_W, P.A_H),
                                  P.box(fig, P.A2_X, P.A_TOP, P.A2_W, P.A_H))
# ---------------- B: the idealised vector against every candidate ----------------
axB = P.draw_trajectories(fig, P.box(fig, P.LEFT, ROW2_TOP, W_TRAJ, ROW2_H), "B")
# ---------------- C: the shortlist ----------------
x2 = P.LEFT + W_TRAJ + GAP; w2 = P.RIGHT - x2
assert abs(w2 - P.CLOSEST_W) < 1e-9
axC = P.draw_closest(fig, P.box(fig, x2, ROW2_TOP, w2, ROW2_H), "C", w2, ROW2_H)
P.assert_ticks(closest=axC)

fig.set_dpi(DPI)
rend = fig.canvas.get_renderer()
tight = fig.get_tightbbox(rend)                 # the box of everything drawn, in inches
assert CROP.x0 <= tight.x0 and tight.x1 <= CROP.x1 and CROP.y0 <= tight.y0 and tight.y1 <= CROP.y1, \
    "a label reaches beyond the saved image"
fig.savefig(paths.figure("Figure_1.pdf"), bbox_inches=CROP)
fig.savefig(paths.figure("Figure_1.png"), dpi=DPI, bbox_inches=CROP)
fig.draw_without_rendering()                    # savefig drew the figure in the cropped frame: put labels and keys back before measuring
print("wrote", paths.figure("Figure_1.png"), "/ .pdf")
print(f"  figure {P.W} x {H} in before the crop; saved image {CROP.width:.2f} x {CROP.height:.2f} in")
print(f"  growth curve: {drawn['n_times']} reading times x 3 cultures = {drawn['n_readings']} readings, "
      f"{len(panel_a.SAMPLING_T)} sampling times marked")
print(f"  B: {len(P.q)} candidates ({P.q.klass.value_counts().to_dict()}); "
      f"C: {P.NTOP} bars, {', '.join(g[0].upper() + g[1:] for g in P.q.head(P.NTOP).gene)}")

# ---------------- checks of the layout ----------------
assert fig.axes == [axA1, axA2, axB, axC], "the figure holds other axes than those of A, B, C"
letters = [(round(-a.get_position().y1, 3), round(a.get_position().x0, 3), a.get_title("left").split("   ")[0])
           for a in fig.axes if a.get_title("left")]
assert [l for _, _, l in sorted(letters)] == ["A", "B", "C"], letters
assert abs(axB.get_position().y1 - axC.get_position().y1) < 1e-12 and \
    abs(axB.get_position().y0 - axC.get_position().y0) < 1e-12, "row 2 is not aligned top and bottom"
assert abs(axB.get_position().x0 - axA1.get_position().x0) < 1e-12 and \
    abs(axC.get_position().x1 - axA2.get_position().x1) < 1e-12, "row 2 is not aligned with panel A left and right"
txt = P.visible_texts(fig, rend)
cropd = Bbox([[CROP.x0 * DPI, CROP.y0 * DPI], [CROP.x1 * DPI, CROP.y1 * DPI]])
for s_, b_, _, _ in txt:
    assert cropd.x0 + 1 <= b_.x0 and b_.x1 <= cropd.x1 - 1 and cropd.y0 + 1 <= b_.y0 and b_.y1 <= cropd.y1 - 1, f"cut by the edge: {s_!r}"
over = [(a_[0], b_[0]) for a_, b_ in P.overlapping(txt)]
assert not over, f"overlapping texts: {over}"
nkey = {k: P.key_covers_data(a, rend, DPI) for k, a in (("B", axB), ("C", axC))}
assert all(v == 0 for v in nkey.values()), f"a key covers data: {nkey}"
assert not axC.get_legend().get_window_extent(rend).overlaps(axC.get_window_extent(rend))
print(f"  layout: letters {'/'.join(l for _, _, l in sorted(letters))} in order; {len(txt)} texts, none overlap, none cut by the edge; "
      f"the key of B covers none of its {len(axB.lines)} lines, the key of C is below the axes")

panel_a.report()
