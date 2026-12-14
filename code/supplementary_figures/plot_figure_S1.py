"""Supplementary Figure S1. Trajectory clusters of the time course, three reference protein sets, all quantified
proteins and their distance to the induction template.

  A  k-means clusters (k = 5) of the trajectories: cluster means as relative abundance, line width ~ cluster size
  B  regulon membership by cluster: observed counts, log2(observed/expected), one-sided hypergeometric test with
     Benjamini-Hochberg correction (asterisk: q < 0.05)
  C  three reference sets (NtrC regulon, FliA regulon, ribosomal proteins) as fold change over the pre-onset baseline
     (the six timepoints from 3 to 5.75 h): mean and SEM across the proteins of a set, and named members
  D  all quantified proteins: relative abundance, one row per protein, ordered by the change between onset and 24 h
  E  distance to the induction template (log2 RMS) for all proteins; YeaG, PepE and ClpB marked

Rows 1 and 2 (A to C) are drawn here; row 3 (D, E) by the functions of code/figure1/panels_figure1.py. D starts at the
left margin, E at the left edge of the second plot of C and ends at the right edge of the third.

Checks (the script fails if one does not hold): the three reference sets have the n and the 24 h fold change given in
EXPECTED; the automatic ticks of E; the figure holds the axes of the five panels and nothing else, lettered A to E; no two
texts overlap and none is cut by the edge; rows 2 and 3 stay inside the left and right ends of row 1; the names in the
histogram lie on no bar and on no line of another protein.

Reads   output/intermediate/fig1_trajectories_A1_k5.csv, fig1_annotation_k5.csv   (code/figure1/build_timecourse_matrix.py)
        output/intermediate/candidates_ranked.csv, template_distance_all_proteins.csv (code/figure1/build_candidate_ranking.py;
        read by panels_figure1.py)
Writes  output/figures/Figure_S1.png / .pdf and prints the numbers shown in the panels

Usage:  python -I -B plot_figure_S1.py
"""
import os, sys, numpy as np, pandas as pd, matplotlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from matplotlib.transforms import Bbox
from scipy.stats import hypergeom
paths.use("figure1")
import panels_figure1 as P                      # the panels of row 3; sets the same rcParams as below

RC = {"font.family":"sans-serif","font.sans-serif":["DejaVu Sans"],
    "font.size":8,"axes.linewidth":.8,"axes.spines.top":False,"axes.spines.right":False,
    "xtick.major.width":.8,"ytick.major.width":.8,"pdf.fonttype":42,"ps.fonttype":42}
assert RC == P.RC
plt.rcParams.update(RC)

BLUE, ORANGE, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#d9d8d4"
ONSET = 6.25
STROKE = [pe.withStroke(linewidth=2.2, foreground="white")]

# the clusters of the paper: k = 5
K = 5
X = pd.read_csv(paths.need(paths.intermediate(f"fig1_trajectories_A1_k{K}.csv")), index_col=0)      # log2 relative to proteome median
lab = X.pop("cluster"); X.columns = [float(c) for c in X.columns]
ann = pd.read_csv(paths.need(paths.intermediate(f"fig1_annotation_k{K}.csv")), index_col=0)
assert (ann.index == X.index).all()
T = np.array(X.columns, float); N = len(X)
assert X.equals(P.X), "the trajectories of the clusters are not the trajectories of the heat map"

# ---- panel C, data handling ----
ONSET_NTR = 6.0
PRE = [t for t in T if t < ONSET_NTR]                           # 3 to 5.75 h, six timepoints
assert PRE == [3.0, 4.0, 5.0, 5.25, 5.5, 5.75]
F = X.sub(X[PRE].mean(axis=1), axis=0)                          # log2 fold over pre-onset baseline

def prot(g):                                                    # gene symbol -> protein name
    return g[0].upper() + g[1:]

SETS = [("NtrC regulon",                        "ntrc",      ["amtB", "glnK", "nac", "glnA"]),
        ("FliA / $\\sigma^{28}$ regulon",       "flia",      ["fliC", "cheY", "fliA"]),
        ("Ribosomal proteins",                  "ribosomal", ["rplB", "rpsB", "rpmA"])]
for _, key, egs in SETS:
    for g in egs:
        assert g in X.index and bool(ann.loc[g, key]), f"{g} is not a quantified member of {key}"
EXPECTED = [(39, "4.06"), (53, "0.39"), (53, "0.56")]           # n and 24 h fold of the three sets (asserted below)

def ra_axis(ax, ticks):
    """Linear y in relative-abundance units.
    Every panel starts at 0 so a 0.56x decline reads as a bit over half."""
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))

REGS = [("NtrC", "ntrc"), ("RpoN\n$\\sigma^{54}$", "rpoN"), ("RpoS\n$\\sigma^{38}$", "rpoS"),
        ("RpoH\n$\\sigma^{32}$", "rpoH"), ("RpoE\n$\\sigma^{24}$", "rpoE"),
        ("FliA\n$\\sigma^{28}$", "flia"), ("FecI\n$\\sigma^{19}$", "fecI"),
        ("RpoD\n$\\sigma^{70}$", "rpoD"), ("Ribo-\nsomal", "ribosomal")]
# cluster colours: green and pink for clusters 1 and 5, neutral tones for 2-4
CLUSTER_COLS = ["#1baf7a", "#52514e", "#0b0b0b", "#9b9a95", "#e87ba4"]

# ---------------- layout of rows 1 and 2, in inches ----------------
W_IN, ROW1_CANVAS_H = 9.8, 3.1                           # canvas of row 1 alone; its margins: left .055, right .94, top .80, bottom .20
# the three panel-C axes, read from a GridSpec on a 9.8 x 5.9 in canvas
_f1 = plt.figure(figsize=(9.8, 5.9))
_g1 = GridSpec(2, 13, figure=_f1, wspace=3.4, hspace=.62, left=.055, right=.955,
               top=.945, bottom=.085, height_ratios=[.74, 1])
POS = [(1, slice(5, 7)), (1, slice(8, 10)), (1, slice(11, 13))]
_b1 = [_g1[r, c].get_position(_f1) for r, c in POS]
F1_X = [b.x0 * 9.8 for b in _b1]; F1_W = _b1[0].width * 9.8; F1_H = _b1[0].height * 5.9   # inches
plt.close(_f1)
C_TITLE_DX, C_TITLE_DY = .42 * F1_W, .21 * F1_H          # panel title at (-.42, 1.21) of the first plot, here in inches
C_X0 = .055 * W_IN + C_TITLE_DX                          # first plot: its panel title starts at the left of panel A
C_X1 = 9.10                                              # right end of the third plot; its labels end before the color-bar labels
S = (C_X1 - C_X0) / (F1_X[2] + F1_W - F1_X[0])           # the factor that makes the row span the figure: widths and gaps
SY = 1.0                                                 # the height of the axes is kept (SY = S would keep their shape instead)
C_TOP = 3.75                                             # top of the three plots, inches below the top of the canvas

# ---------------- layout of row 3, in inches ----------------
DPI = 200
PAD = plt.rcParams["savefig.pad_inches"]
ROW3_GAP = 1.0                                           # white space between the axes of row 2 and of row 3
ROW3_TOP0 = C_TOP + SY * F1_H + ROW3_GAP                 # top of the axes of row 3, before it is moved up by less than one pixel
ROW3_H = P.PANEL_H                                       # the height of the data panels of Figure 1
E_X = C_X0 + S * (F1_X[1] - F1_X[0])                     # E starts at the left edge of the second plot of C
H_IN = round(ROW3_TOP0 + ROW3_H + 1.0, 2)                # canvas height: row 3 plus room for its labels
print(f"panel C axes: reference layout {F1_W:.3f} x {F1_H:.3f} in, gap {F1_X[1] - F1_X[0] - F1_W:.3f} in; "
      f"here x {S:.3f} = {S * F1_W:.3f} x {SY * F1_H:.3f} in, gap {S * (F1_X[1] - F1_X[0] - F1_W):.3f} in")

fig = plt.figure(figsize=(W_IN, H_IN))
gs = GridSpec(1, 11, figure=fig, wspace=1.9, left=.055, right=.94,
              top=1 - (1 - .80) * ROW1_CANVAS_H / H_IN, bottom=1 - (1 - .20) * ROW1_CANVAS_H / H_IN)   # top=.80, bottom=.20 of 3.1 in

# ---------------- A: all clusters overlaid, thickness ~ n ----------------
axA = fig.add_subplot(gs[0, :4])
sizes = lab.value_counts().sort_index()
lw = lambda n: 0.8 + 3.4 * (n - sizes.min()) / (sizes.max() - sizes.min())
axA.axhline(1, color=GRID, lw=.9, zorder=1)
_ends = []
for c in sorted(lab.unique()):
    mu = X.loc[lab[lab == c].index].mean(0)
    col = CLUSTER_COLS[c]
    axA.plot(T, 2 ** mu, color=col, lw=lw(sizes[c]), alpha=.9, zorder=2, solid_capstyle="round")
    _ends.append((mu.iloc[-1], c, col))
_step, _ys = 2.45 * .055, []                               # declutter as in panel C
for y, c, col in sorted(((2 ** m, c, col) for m, c, col in _ends), reverse=True):
    if _ys and _ys[-1] - y < _step: y = _ys[-1] - _step
    _ys.append(y)
    axA.text(24.0, y, f"{c+1}", color=col, fontsize=6.6, va="center", ha="right",
             fontweight="bold", path_effects=STROKE, zorder=6)
axA.axvline(ONSET, color=INK, lw=1.0, ls="--", zorder=1)
axA.set_xlim(3, 24); axA.set_ylim(0, 2.45); ra_axis(axA, [0,.5,1,1.5,2])
axA.set_xticks([3, ONSET, 11, 18, 24]); axA.set_xticklabels(["3", "6.25", "11", "18", "24"])
axA.set_xlabel("Time (h)"); axA.set_ylabel("Relative abundance")
axA.set_title(f"A   Trajectory clusters (k-means, k = {len(sizes)})",
              loc="left", fontsize=9, fontweight="bold", pad=5, linespacing=1.4)

# ---------------- B: cluster x regulon enrichment ----------------
axB = fig.add_subplot(gs[0, 5:])
E = np.zeros((len(sizes), len(REGS))); Pv = np.ones_like(E); OBS = np.zeros_like(E, int)
for i, c in enumerate(sorted(lab.unique())):
    idx = lab[lab == c].index
    for j, (_, key) in enumerate(REGS):
        nset = int(ann[key].sum()); hit = int(ann.loc[idx, key].sum()); n = len(idx)
        OBS[i, j] = hit; exp = n * nset / N
        E[i, j] = np.log2((hit + .5) / (exp + .5))
        # One-sided: ENRICHMENT only. With few clusters the depletions are largely the mirror image
        # of the enrichments, so marking them would add noise rather than information.
        Pv[i, j] = hypergeom.sf(hit - 1, N, nset, n)
q = Pv.flatten().argsort(); bh = np.empty(Pv.size)
bh[q] = np.minimum.accumulate(
    (Pv.flatten()[q] * Pv.size / (np.arange(Pv.size) + 1))[::-1])[::-1].clip(0, 1)
bh = bh.reshape(Pv.shape)
im2 = axB.imshow(E, cmap="RdBu_r", norm=TwoSlopeNorm(0, -3, 3), aspect="auto")
for i in range(E.shape[0]):
    for j in range(E.shape[1]):
        star = "*" if bh[i, j] < .05 else ""
        axB.text(j, i, f"{OBS[i,j]}{star}", ha="center", va="center", fontsize=7,
                 color="white" if abs(E[i, j]) > 1.6 else INK,
                 fontweight="bold" if star else "normal")
axB.set_xticks(range(len(REGS)))
axB.set_xticklabels([f"{nm}\n(n={int(ann[key].sum()):,})" for nm, key in REGS], fontsize=7.2)
axB.set_yticks(range(len(sizes)))
axB.set_yticklabels([f"Cluster {c+1} (n={sizes[c]:,})" for c in sorted(lab.unique())], fontsize=7.2)
for i, t in enumerate(axB.get_yticklabels()):          # row label carries the cluster colour
    t.set_color(CLUSTER_COLS[i]); t.set_fontweight("bold")
for i in range(len(sizes)):                            # and a swatch, so identity is not colour-alone
    axB.add_patch(plt.Rectangle((-0.92, i - .34), .34, .68, color=CLUSTER_COLS[i],
                                clip_on=False, zorder=5))
axB.set_xlim(-1.05, len(REGS) - .5)
axB.text(0, 1.06, "B   Regulon membership by cluster", transform=axB.transAxes,
         fontsize=9, fontweight="bold", color=INK)
for s in axB.spines.values(): s.set_visible(False)
axB.tick_params(length=0)
cbB = fig.colorbar(im2, ax=axB, pad=.035, fraction=.028, ticks=[-3, 0, 3])
cbB.ax.tick_params(labelsize=7); cbB.outline.set_visible(False)
cbB.ax.set_title("log$_2$\nobs/exp", fontsize=6.6, color=INK, pad=4, linespacing=1.2)

# ---------------- C: three reference sets ----------------
axC = []
report = []
for j, (name, key, egs) in enumerate(SETS):
    m = ann[key].values.astype(bool)
    ax = fig.add_axes([(C_X0 + S * (F1_X[j] - F1_X[0])) / W_IN, 1 - (C_TOP + SY * F1_H) / H_IN,
                       S * F1_W / W_IN, SY * F1_H / H_IN])
    axC.append(ax)
    D = F                                                       # log2 fold over the pre-onset baseline
    mu = D[m].mean(0); se = D[m].std(0) / np.sqrt(m.sum())      # SEM across the proteins of the set
    lines = {g: D.loc[g] for g in egs}
    tr = lambda v: 2 ** v                                       # log-spaced axis, fold labels
    lo = min(min(s.min() for s in lines.values()), (mu - se).min())
    hi = max(max(s.max() for s in lines.values()), (mu + se).max())
    cand = [1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2, 4, 8, 16, 32, 64, 128]
    lo_t = max(c for c in cand if c <= 2 ** lo * 1.0001) if 2 ** lo >= cand[0] else cand[0]
    hi_t = min(c for c in cand if c >= 2 ** hi * .9999)
    lo_t, hi_t = min(lo_t, .5), max(hi_t, 2)
    ticks = [c for c in cand if lo_t <= c <= hi_t]
    if len(ticks) > 6: ticks = ticks[::2] if 1 in ticks[::2] else ticks[1::2]
    ax.set_yscale("log", base=2); ax.set_ylim(lo_t / 1.15, hi_t * 1.15)
    ax.yaxis.set_major_locator(FixedLocator(ticks)); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FixedFormatter(
        [f"{t:g}" if t >= 1 else f"1/{round(1/t)}" for t in ticks]))
    ylabel, ref = "Fold change over pre-onset baseline", 1
    ax.axhline(ref, color=GRID, lw=.9, zorder=1)
    for g, s in lines.items():
        ax.plot(T, tr(s), color=MUTED, lw=.85, alpha=.8, zorder=2, solid_capstyle="round")
    ax.fill_between(T, tr(mu - se), tr(mu + se), color=INK, alpha=.18, lw=0, zorder=3)
    ax.plot(T, tr(mu), color=INK, lw=2.2, zorder=4, solid_capstyle="round")
    ax.axvline(ONSET, color=INK, lw=1.0, ls="--", zorder=1)
    # labels at the right edge, decluttered in the axis' own spacing
    y0, y1 = ax.get_ylim()
    pos = lambda v: np.log2(v)
    inv = lambda v: 2 ** v
    gap = (pos(y1) - pos(y0)) * .085
    ys_ = []
    for y, g in sorted(((pos(tr(s.iloc[-1])), g) for g, s in lines.items()), reverse=True):
        y = min(y, pos(y1) - gap * .6)
        if ys_ and ys_[-1] - y < gap: y = ys_[-1] - gap
        ys_.append(y)
        ax.text(24.6, inv(y), prot(g), color=MUTED, fontsize=6.4, va="center", ha="left",
                clip_on=False, zorder=6)
    ax.set_xlim(3, 24); ax.set_xticks([3, 11, 18, 24]); ax.set_xticklabels(["3", "11", "18", "24"])
    ax.set_xlabel("Time (h)")
    if j == 0: ax.set_ylabel(ylabel, labelpad=5, fontsize=7.2)       # same quantity in all three
    fold = 2 ** (X[m].mean(0).iloc[-1] - X[m].mean(0)[PRE].mean())
    ax.set_title(f"{name}\nn = {m.sum()},  {fold:.2f}$\\times$ at 24 h", loc="left", fontsize=7.6,
                 color=INK, fontweight="bold", pad=4, linespacing=1.35)
    if j == 0:                                                       # (-.42, 1.21) of the reference axes; same distance in inches here
        ax.text(-.42 / S, 1 + .21 / SY, "C   Expected starvation responses", transform=ax.transAxes,
                fontsize=9, fontweight="bold", color=INK)
    report.append((name, int(m.sum()), fold,
                   {prot(g): round(float(2 ** (F.loc[g].iloc[-1])), 2) for g in egs},
                   {prot(g): round(float(2 ** F.loc[g].max()), 1) for g in egs}))

mod = {g: int(lab[g]) + 1 for g in ("yeaG", "yeaH", "ycgB")}
print("module proteins, cluster:", mod)
print("reference sets of panel C (n, set mean at 24 h over the pre-onset mean):")
for name, n, fold, at24, peak in report:
    print(f"  {name:32s} n={n:4d}  set 24 h/pre {fold:5.2f}x  members at 24 h {at24}  peak {peak}")
assert [(n, f"{fold:.2f}") for _, n, fold, _, _ in report] == EXPECTED, \
    "n or the 24 h fold change of a reference set is not the one in the manuscript"

# ---------------- rows 1 and 2: row 1 on the pixel grid of its own crop (row 2 moved up by less than one pixel) ----------------
def measure():
    """At the saving DPI, in inches: the tight box of row 1 alone and that of everything drawn so far."""
    dpi0 = fig.dpi; fig.set_dpi(DPI)
    fig.draw_without_rendering()
    rend = fig.canvas.get_renderer()
    one = Bbox.union([a.get_tightbbox(rend) for a in (axA, axB, cbB.ax)]).transformed(fig.dpi_scale_trans.inverted())
    full = fig.get_tightbbox(rend).frozen()
    fig.set_dpi(dpi0)
    return one, full
one, full = measure()
up = (((full.height - one.height) * DPI) % 1.0) / DPI          # inches, less than one pixel
for ax in axC:
    p = ax.get_position(); ax.set_position([p.x0, p.y0 + up / H_IN, p.width, p.height])
one, full12 = measure()                                        # full12: the tight box of rows 1 and 2
taller = (full12.height - one.height) * DPI
assert abs(taller - round(taller)) < 1e-6, "rows 1 and 2 are not a whole number of pixels taller than row 1 alone"
assert abs(full12.y1 - one.y1) < 1e-9 and full12.x0 >= one.x0 - 1e-9 and full12.x1 <= one.x1 + 1e-9, \
    "row 2 reaches beyond the left or right end of row 1"

# ---------------- row 3: D, all quantified proteins, and E, distance to the template (panels_figure1.py) ----------------
# Row 3 is drawn, the figure is measured, and row 3 is moved up by less than one pixel, so that the image is a whole number
# of pixels taller than rows 1 and 2 alone and these rows fall on the same pixels with and without row 3.
axD, cbD = P.draw_heatmap(fig, P.box(fig, P.HEAT_X, ROW3_TOP0, P.HEAT_W, ROW3_H), "D")
E_W = C_X1 - E_X                                               # E ends at the right edge of the third plot of C
axE, names = P.draw_histogram(fig, P.box(fig, E_X, ROW3_TOP0, E_W, ROW3_H), "E")
P.assert_ticks(histogram=axE)
row3 = [axD, cbD.ax, axE]
fig.set_dpi(DPI); fig.draw_without_rendering()
rend = fig.canvas.get_renderer()
full = fig.get_tightbbox(rend)
up3 = (((full.height - full12.height) * DPI) % 1.0) / DPI      # inches, less than one pixel
for ax in row3:
    p = ax.get_position(original=True); ax.set_position([p.x0, p.y0 + up3 / H_IN, p.width, p.height])
fig.draw_without_rendering()
full = fig.get_tightbbox(rend)
taller = (full.height - full12.height) * DPI
assert abs(taller - round(taller)) < 1e-6, "the image is not a whole number of pixels taller than rows 1 and 2 alone"
assert abs(full.y1 - full12.y1) < 1e-9 and full.x0 >= full12.x0 - 1e-9 and full.x1 <= full12.x1 + 1e-9, \
    "row 3 reaches beyond the left or right end of rows 1 and 2"

fig.savefig(paths.figure("Figure_S1.pdf"), bbox_inches="tight")
fig.savefig(paths.figure("Figure_S1.png"), dpi=DPI, bbox_inches="tight")
fig.draw_without_rendering()                    # savefig drew the figure in the cropped frame: put the labels back before measuring
print(f"wrote {paths.figure('Figure_S1.png')} / .pdf  (canvas {W_IN} x {H_IN} in; saved box {full.width + 2 * PAD:.2f} x {full.height + 2 * PAD:.2f} in)")
print(f"  D: {P.N:,} proteins x {len(P.T)} samples; E: {len(P.D):,} proteins, YeaG at {P.D['yeaG']:.3f}, "
      f"cut at {P.CUT_AT} = {P.mk.loc[P.CUT_AT, 'dist']:.3f}; box of E {E_W:.2f} x {ROW3_H:.2f} in at x {E_X:.2f}")
print(f"  distances to the template used (log2 RMS; candidates_ranked.csv, column dist) "
      f"and rank among the {len(P.q)} candidates:")
for g in P.MARKED:
    print(f"    {g[0].upper() + g[1:]:5s} distance {P.mk.loc[g, 'dist']:.4f}   rank {P.mk.loc[g, 'rank']:2d} of {len(P.q)}   "
          f"class {P.mk.loc[g, 'klass']} ({P.KEY[P.mk.loc[g, 'klass']]}), colour {P.CLS_COL[P.mk.loc[g, 'klass']]}"
          + ("; gold line and label in E" if g == "yeaG" else "; line and name in E"))

# ---------------- checks of the layout ----------------
assert fig.axes == [axA, axB, cbB.ax] + axC + row3, "the figure holds other axes than those of A to E"
txt = P.visible_texts(fig, rend)
letters = sorted((-round(bb.y1 / DPI, 1), round(bb.x0 / DPI, 2), s.split("   ")[0]) for s, bb, kd, a in txt
                 if len(s.split("   ")[0]) == 1 and "   " in s)
assert [l for _, _, l in letters] in (["B", "A", "C", "D", "E"], ["A", "B", "C", "D", "E"]), letters   # the title of B sits a little higher than that of A
assert abs(axD.get_position().y1 - axE.get_position().y1) < 1e-12 and abs(axD.get_position().y0 - axE.get_position().y0) < 1e-12
crop = full.padded(PAD)
for s_, b_, _, _ in txt:
    assert crop.x0 * DPI + 1 <= b_.x0 and b_.x1 <= crop.x1 * DPI - 1 and crop.y0 * DPI + 1 <= b_.y0 and b_.y1 <= crop.y1 * DPI - 1, f"cut by the edge: {s_!r}"
over = [(a_[0], b_[0]) for a_, b_ in P.overlapping(txt)]
assert not over, f"overlapping texts: {over}"
t2, t3 = [t for t in txt if t[3] in axC], [t for t in txt if t[3] in row3]
gap12 = one.y0 - max(bb.y1 for _, bb, _, _ in t2) / DPI        # white space between the rows
gap23 = (min(bb.y0 for _, bb, _, a in txt if a not in row3) - max(bb.y1 for _, bb, _, _ in t3)) / DPI
assert gap12 > .25, f"row 2 is {gap12:.2f} in below the labels of row 1"
assert gap23 > .25, f"row 3 is {gap23:.2f} in below the labels of row 2"
gap_names = P.histogram_names_clear(axE, names, rend, DPI)
assert gap_names > .04
print(f"  row 2 moved up by {up * DPI:.3f} pixel, row 3 by {up3 * DPI:.3f} pixel; {len(txt)} texts ({len(t3)} in row 3), none overlap, "
      f"none cut by the edge; {gap12:.2f} in of white space between rows 1 and 2, {gap23:.2f} in between rows 2 and 3; "
      f"in E the names PepE, ClpB and YeaG are clear of the bars and of the other lines")
