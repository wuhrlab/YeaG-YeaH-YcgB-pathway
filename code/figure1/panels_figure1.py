"""Panels of the time course that are drawn from the trajectory matrix and the candidate table, as functions.

Figure 1 (plot_figure1.py) and Supplementary Fig. S1 (code/supplementary_figures/plot_figure_S1.py) share the tables, the
colours, the layout boxes and the layout checks of this module:

    draw_design(fig, spec_workflow, spec_growth)      workflow drawing and growth curves                    Fig. 1A
    draw_trajectories(fig, spec, letter)              the 60 candidates against the induction template      Fig. 1B
    draw_closest(fig, spec, letter, box_w, box_h)     the ten closest candidates, with its key              Fig. 1C
    draw_heatmap(fig, spec, letter)                   all 2,580 proteins, with its colour bar               Supplementary Fig. S1D
    draw_histogram(fig, spec, letter)                 distance to the template, all 2,580 proteins          Supplementary Fig. S1E

A caller chooses the letter in the title of a panel and the box, in inches, the panel is drawn in (box()). Because the key
of the ten-closest panel is anchored in fractions of its axes, draw_closest() takes the size of its box and converts, so
that the key keeps its distance from the axes in inches.

Reads   output/intermediate/fig1_trajectories_A1_k5.csv            (build_timecourse_matrix.py)
        output/intermediate/candidates_ranked.csv                  (build_candidate_ranking.py)
        output/intermediate/template_distance_all_proteins.csv     (build_candidate_ranking.py)
        assets/figure1/workflow_strip.png                          (drawing; draw_design)
Writes  nothing.

Usage: imported by plot_figure1.py and plot_figure_S1.py.
"""
import sys, os, itertools, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:                        # python -I leaves the script dir out
    sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import paths
import panel_a                                  # workflow drawing and growth curve of panel A
assert panel_a.STEPS[0][1].endswith("18 time points each")
from panel_a import draw_workflow, draw_growth
assert panel_a.CULTURE_COLOURS == ["#c9c8c3", "#9b9a95", "#6f6e69"]

# ---------------------------------------------------------------- style, colours, constants
RC = {"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
      "font.size": 8, "axes.linewidth": .8, "axes.spines.top": False, "axes.spines.right": False,
      "xtick.major.width": .8, "ytick.major.width": .8, "pdf.fonttype": 42, "ps.fonttype": 42}
plt.rcParams.update(RC)
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
ONSET = 6.25

CLS_COL = {"peptidase": "#9b9a95", "atp_protease": "#52514e", "unfoldase": "#52514e"}          # classes in greys
CLS_LS = {"peptidase": "-", "atp_protease": (0, (3, 1.6)), "unfoldase": "-"}
YEAG = "#eda100"                                                                                # gold means YeaG only
UP, ONSET_GROWTH, ONSET_NTR = np.log2(10), 6.25, 6.0
# The list of the ten-closest panel stops at ClpB; its length is computed from the data rather than hard-coded.
CUT_AT = "clpB"

# ---------------------------------------------------------------- data and their checks
X = pd.read_csv(paths.need(paths.intermediate("fig1_trajectories_A1_k5.csv")), index_col=0)     # log2 relative abundance
X.pop("cluster"); X.columns = [float(c) for c in X.columns]
T = np.array(X.columns, float); N = len(X)
PRE = [i for i, t in enumerate(T) if t < ONSET_NTR]             # 3 to 5.75 h, six timepoints (column positions)
assert [float(T[i]) for i in PRE] == [3.0, 4.0, 5.0, 5.25, 5.5, 5.75]
q = pd.read_csv(paths.need(paths.intermediate("candidates_ranked.csv")))
# Display class: the two putative peptidases (YieL, YgeY) join the MEROPS peptidase-family class; nothing else changes.
assert sorted(q.gene[q.klass == "uncharacterised"]) == ["ygeY", "yieL"], sorted(q.gene[q.klass == "uncharacterised"])
q["klass"] = q.klass.replace({"uncharacterised": "peptidase"})
assert q.klass.value_counts().to_dict() == {"peptidase": 52, "unfoldase": 6, "atp_protease": 2}, q.klass.value_counts().to_dict()
D = pd.read_csv(paths.need(paths.intermediate("template_distance_all_proteins.csv")), index_col=0)["dist_ramp"]
NTOP = int(q.reset_index(drop=True).index[q.gene.values == CUT_AT][0]) + 1
top = q.head(NTOP).iloc[::-1]

# The three proteins marked in the histogram. Distance and class are read from the candidate table that the ten-closest panel
# plots (column `dist`), the rank among the candidates is counted from that column and compared with the column `rank_cand`.
KEY = {"peptidase": "putative peptidase", "unfoldase": "putative unfoldase"}                    # the two entries of the key of the ten-closest panel
MARKED = ["yeaG", "pepE", "clpB"]
assert q.gene.is_unique and q.dist.notna().all() and q.dist.is_monotonic_increasing
mk = q.set_index("gene").loc[MARKED, ["dist", "klass", "rank_cand"]].copy()
mk["rank"] = [int((q.dist < d).sum()) + 1 for d in mk.dist]
assert (mk["rank"] == mk.rank_cand).all(), mk
assert mk.loc["clpB", "rank"] == 10 == NTOP, f"ClpB is not the tenth-closest candidate: {mk.loc['clpB', 'rank']}"
assert mk.klass.to_dict() == {"yeaG": "unfoldase", "pepE": "peptidase", "clpB": "unfoldase"}, mk.klass.to_dict()
assert set(top.klass) == set(KEY), f"the key has two entries, the bars have the classes {sorted(set(top.klass))}"
assert np.allclose(mk.dist.to_numpy(), D[MARKED].to_numpy(), rtol=0, atol=1e-12), \
    "candidate table and the table of all proteins (histogram) disagree on a marked distance"

tmpl = np.zeros(len(T))
i0, i1 = list(T).index(ONSET_NTR), list(T).index(7.0)
tmpl[i0:i1] = UP * np.linspace(.25, 1, i1 - i0); tmpl[i1:] = UP

# ---------------------------------------------------------------- the boxes of the layout, in inches
# The boxes of the design panel and of the heat map are read off a GridSpec on a 9.8 x 5.9 in canvas.
GRID_W, GRID_H = 9.8, 5.9
_fg = plt.figure(figsize=(GRID_W, GRID_H))
_gs = GridSpec(2, 13, figure=_fg, wspace=3.4, hspace=.62, left=.055, right=.955,
               top=.945, bottom=.085, height_ratios=[.74, 1])
def grid_box(spec):                                             # left edge, top edge from the top of the figure, width, height
    b = spec.get_position(_fg)
    return b.x0 * GRID_W, (1 - b.y1) * GRID_H, b.width * GRID_W, b.height * GRID_H
A1_X, A_TOP, A1_W, A_H = grid_box(_gs[0, :6])                   # workflow drawing
A2_X, _, A2_W, _ = grid_box(_gs[0, 7:])                         # growth curve
HEAT_X, _GRID_ROW2_TOP, HEAT_W, PANEL_H = grid_box(_gs[1, :4])  # heat map with its colour bar; PANEL_H: height of the data panels
plt.close(_fg)
LEFT, RIGHT = A1_X, A2_X + A2_W                                 # the side margins

# The width of the box of the ten-closest panel is read off a GridSpec on a 9.6 x 11.6 in canvas.
GRID2_W, GRID2_H = 9.6, 11.6
_fg2 = plt.figure(figsize=(GRID2_W, GRID2_H))
_gs2 = GridSpec(3, 1, figure=_fg2, height_ratios=[1, 1.16, .72], hspace=.50, left=.062, right=.985, top=.93, bottom=.11)
_b2 = _gs2[1].subgridspec(1, 2, width_ratios=[1, 2.25], wspace=.16)[0, 0].get_position(_fg2)
CLOSEST_W, CLOSEST_GRID_H = _b2.width * GRID2_W, _b2.height * GRID2_H      # 2.52 x 2.87 in
plt.close(_fg2)

W = 9.8                                                         # width of the canvas of both figures
_GRID_GAP = _GRID_ROW2_TOP - (A_TOP + A_H)                      # white space between the two rows of the 9.8 x 5.9 in layout, 1.2 in
ROW2_TOP = A_TOP + A_H + (_GRID_GAP - .2)                       # top of the row below the design panel in Figure 1


def box(fig, x0, top, w, h):
    """SubplotSpec of a box given in inches: left edge, top edge measured from the top of the figure, width, height."""
    Wf, Hf = fig.get_size_inches()
    return GridSpec(1, 1, figure=fig, left=x0 / Wf, right=(x0 + w) / Wf, top=1 - top / Hf, bottom=1 - (top + h) / Hf)[0, 0]


# ---------------------------------------------------------------- the panels
def draw_design(fig, spec_workflow, spec_growth):
    """Experimental design: workflow drawing and growth curve of the three cultures (panel_a.py). The letter is A."""
    axA1 = fig.add_subplot(spec_workflow)
    draw_workflow(axA1, paths.asset("figure1", "workflow_strip.png"), ink=INK, muted=MUTED)
    axA1.set_title("A   Experimental design", loc="left", fontsize=9, fontweight="bold", pad=2)
    axA2 = fig.add_subplot(spec_growth)
    assert ONSET == panel_a.ONSET
    drawn = draw_growth(axA2, onset=ONSET, ink=INK)  # three cultures, mean, sampling times, onset line
    return axA1, axA2, drawn


def draw_heatmap(fig, spec, letter):
    """Whole dataset, sorted by change, no model. Returns the axes and the colour bar."""
    ax = fig.add_subplot(spec)
    o = X.index.get_indexer((X[24.0] - X[ONSET]).sort_values().index)
    im = ax.imshow(X.values[o], aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0, -2, 2),
                    interpolation="nearest", extent=[0, len(T), N, 0])
    ax.axvline(list(T).index(ONSET), color=INK, lw=1.1, ls="--")
    ax.set_xticks([list(T).index(v) + .5 for v in (3.0, ONSET, 11.0, 24.0)])
    ax.set_xticklabels(["3", "6.25", "11", "24"])
    ax.set_xlabel("Time (h), one column per sample")
    ax.set_ylabel(f"Proteins (n = {N:,}), sorted by change"); ax.set_yticks([])
    ax.set_title(f"{letter}   All quantified proteins", loc="left", fontsize=9, fontweight="bold", pad=6)
    cb = fig.colorbar(im, ax=ax, pad=.03, fraction=.045, ticks=[-2, -1, 0, 1, 2])
    cb.ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
    cb.ax.set_title("Relative\nabundance", fontsize=6.6, color=INK, pad=4, linespacing=1.2)
    cb.ax.tick_params(labelsize=7); cb.outline.set_visible(False)
    return ax, cb


def fold(g):
    v = X.loc[g].to_numpy(); return 2 ** (v - v[PRE].mean())


def draw_trajectories(fig, spec, letter):
    """The idealised vector against every candidate.
    Linear y axis: log spacing would flatten the difference between the flat class and the one induced protein."""
    ax = fig.add_subplot(spec)
    ax.axhline(1, color=GRID, lw=.8, zorder=1)
    for _, r in q.iterrows():                       # all considered genes, coloured by class
        if r.gene == "yeaG": continue
        ax.plot(T, fold(r.gene), color=CLS_COL[r.klass], lw=.7, alpha=.6, zorder=2, ls=CLS_LS[r.klass],
                 solid_capstyle="round")
    ax.plot(T, 2 ** tmpl, color=INK, lw=2.2, ls=(0, (3, 2)), zorder=5,
             label="template")
    ax.plot(T, fold("yeaG"), color=YEAG, lw=2.4, zorder=6, solid_capstyle="round")
    ax.text(24.3, fold("yeaG")[-1], " YeaG", color=YEAG, fontsize=7.4,
             va="center", ha="left", fontweight="bold")
    ax.axvline(ONSET_GROWTH, color=INK, lw=1.0, ls="--", zorder=4)
    ax.set_xlim(3, 24); ax.set_ylim(0, 17.5)
    ax.set_yticks([0, 1, 5, 10, 15])
    ax.set_xticks([3, ONSET_GROWTH, 11, 18, 24]); ax.set_xticklabels(["3", "6.25", "11", "18", "24"])
    ax.set_xlabel("Time (h)"); ax.set_ylabel("Fold over pre-onset baseline")
    ax.set_title(f"{letter}   All {len(q)} candidates against the template",
                  loc="left", fontsize=9, fontweight="bold", pad=6)
    ax.legend(loc="upper right", fontsize=6.2, frameon=False, handlelength=1.8, borderpad=.1)
    ax.margins(x=.16)
    return ax


def draw_histogram(fig, spec, letter):
    """How deep the screen went: distance to the template for all proteins. Returns the axes and the two name texts."""
    ax = fig.add_subplot(spec)
    CUT = float(q.loc[q.gene == CUT_AT, "dist"].iloc[0])
    bins = np.linspace(0, D.max(), 46)
    ax.hist(D, bins=bins, color="#dcdbd6", lw=0, zorder=1)
    # PepE and ClpB are marked: a line at the distance of each (candidate table, as the bars of the ten-closest panel) in the
    # grey of its class and the name above the line in the style of the label of YeaG. The lines stop below the names.
    D_LINE_TOP, D_NAME_TOP = .925, .985                                                            # in fractions of the height of the axes
    assert mk.loc[CUT_AT, "dist"] == CUT
    for g in ("pepE", "clpB"):
        ax.axvline(mk.loc[g, "dist"], 0, D_LINE_TOP, color=CLS_COL[mk.loc[g, "klass"]], lw=1.2, zorder=4)
    D_NAMES = {g: ax.text(mk.loc[g, "dist"], D_NAME_TOP, g[0].upper() + g[1:], transform=ax.get_xaxis_transform(),
                           ha="center", va="top", fontsize=7, fontweight="bold", color=CLS_COL[mk.loc[g, "klass"]], zorder=6)
               for g in ("pepE", "clpB")}
    ax.axvline(D["yeaG"], color=YEAG, lw=1.6, zorder=5)
    ymax = ax.get_ylim()[1]
    ax.annotate("YeaG", xy=(D["yeaG"], ymax * .20), xytext=(D["yeaG"] + .30, ymax * .55),
                 fontsize=7, fontweight="bold", color=YEAG,
                 arrowprops=dict(arrowstyle="->", color=YEAG, lw=.9))
    ax.set_xlabel("Distance to template (log$_2$ RMS)"); ax.set_ylabel("Proteins")
    ax.set_title(f"{letter}   Distance to the template, all {len(D):,} proteins", loc="left", fontsize=9, fontweight="bold", pad=6)
    return ax, D_NAMES


def draw_closest(fig, spec, letter, box_w, box_h):
    """The shortlist: the ten candidates closest to the template. box_w, box_h: the box in inches."""
    ax = fig.add_subplot(spec)
    y = np.arange(len(top))
    ax.barh(y, top["dist"], color=[CLS_COL[k] for k in top.klass], height=.66,                     # every bar in the colour of its class,
             zorder=3, edgecolor="white", lw=.4)                                                    # YeaG (unfoldase) as ClpB
    assert CLS_COL[mk.loc["yeaG", "klass"]] == CLS_COL[mk.loc["clpB", "klass"]] == "#52514e" != CLS_COL["peptidase"]
    ax.set_yticks(y); ax.set_yticklabels([g[0].upper() + g[1:] for g in top.gene], fontsize=7.4)   # protein names
    ax.set_xlabel("Distance to template (log$_2$ RMS)")
    ax.set_ylim(-.7, len(top) - .3); ax.set_xlim(0, top["dist"].max() * 1.12)
    ax.set_title(f"{letter}   The {NTOP} closest candidates",
                  loc="left", fontsize=9, fontweight="bold", pad=6, linespacing=1.35)
    # only the classes actually drawn - FtsH and Lon fall below the ClpB cut, so their class
    # would otherwise sit in the key with no bar to point at
    _present = [k for k in ("peptidase", "atp_protease", "unfoldase")
                if k in set(top.klass)]
    assert _present == list(KEY), _present
    # the key is anchored 0.33 in left of the lower left corner of the axes and 0.43 in below it, whatever the size of the
    # box: two entries in one row, one per class drawn; no entry for YeaG
    ax.legend(handles=[Patch(fc=CLS_COL[k], label=KEY[k]) for k in _present],
               loc="upper left", bbox_to_anchor=(-.13 * CLOSEST_W / box_w, -.15 * CLOSEST_GRID_H / box_h), ncol=2, fontsize=6.0,
               frameon=False, handlelength=1.1, columnspacing=1.3, labelspacing=.5,
               handletextpad=.5, borderpad=.1)
    return ax


def shown(ticks, lim):
    return [float(round(v, 6)) for v in ticks if min(lim) - 1e-9 <= v <= max(lim) + 1e-9]


def assert_ticks(histogram=None, closest=None):
    """The automatic ticks of the histogram and of the ten-closest panel are the expected ones."""
    if histogram is not None:
        assert shown(histogram.get_xticks(), histogram.get_xlim()) == [0, 1, 2, 3, 4, 5, 6], histogram.get_xticks()
        assert shown(histogram.get_yticks(), histogram.get_ylim()) == [0, 100, 200, 300, 400], histogram.get_yticks()
    if closest is not None:
        assert shown(closest.get_xticks(), closest.get_xlim()) == [0, .5, 1, 1.5, 2], closest.get_xticks()


# ---------------------------------------------------------------- layout checks used by both scripts
def visible_texts(fig, rend):
    """(text, window box in pixels, kind, axes) of every text that is drawn: titles, axis labels, tick labels in view, texts,
    key entries. Call fig.draw_without_rendering() first: axis labels and key entries get their place when the figure is drawn."""
    out = []
    for a in fig.axes:
        items = [(t, "text") for t in a.texts] + [(t, "title") for t in (a.title, a._left_title, a._right_title)]
        if a.axison:
            items += [(a.xaxis.label, "axis label"), (a.yaxis.label, "axis label")]
            for axis, lim in ((a.xaxis, a.get_xlim()), (a.yaxis, a.get_ylim())):
                items += [(t, "tick label") for v, t in zip(axis.get_majorticklocs(), axis.get_majorticklabels())
                          if min(lim) - 1e-9 <= v <= max(lim) + 1e-9]
        if a.get_legend() is not None:
            items += [(t, "key") for t in a.get_legend().get_texts()]
        for t, kind in items:
            if t.get_visible() and t.get_text().strip():
                out.append((t.get_text(), t.get_window_extent(rend), kind, a))
    return out


def overlapping(txt):
    """Pairs of texts whose boxes overlap by more than half a pixel in both directions."""
    return [(a, b) for a, b in itertools.combinations(txt, 2)
            if a[1].x0 < b[1].x1 - .5 and b[1].x0 < a[1].x1 - .5 and a[1].y0 < b[1].y1 - .5 and b[1].y0 < a[1].y1 - .5]


def key_covers_data(a, rend, dpi):
    """Number of plotted points (lines sampled every 0.5 pixel) and bars under the key of an axes."""
    lg = a.get_legend()
    if lg is None: return 0
    kb = lg.get_window_extent(rend)
    n = 0
    for l in a.lines:
        xy = l.get_transform().transform(np.column_stack([np.asarray(l.get_xdata(), float), np.asarray(l.get_ydata(), float)]))
        hw = l.get_linewidth() / 72 * dpi / 2 + 1                                    # half the line width, and one pixel
        for (xa, ya), (xb, yb) in zip(xy[:-1], xy[1:]):
            m = max(2, int(np.hypot(xb - xa, yb - ya) * 2))
            xs, ys = np.linspace(xa, xb, m), np.linspace(ya, yb, m)
            n += int(((xs > kb.x0 - hw) & (xs < kb.x1 + hw) & (ys > kb.y0 - hw) & (ys < kb.y1 + hw)).sum())
    for p in a.patches:
        n += int(p.get_window_extent(rend).overlaps(kb))
    return n


def histogram_names_clear(ax, names, rend, dpi):
    """The names PepE, ClpB and YeaG of the histogram lie on no bar and are crossed by no line of another protein.
    Returns the white space between PepE and ClpB in inches."""
    inv = ax.transData.inverted()
    bars = [(p.get_x(), p.get_x() + p.get_width(), p.get_height()) for p in ax.patches]
    lines_x = {g: float(mk.loc[g, "dist"]) for g in ("yeaG", "pepE", "clpB")}
    labels = dict(names); labels["YeaG"] = ax.texts[-1]
    assert labels["YeaG"].get_text() == "YeaG"
    for g, t in labels.items():
        b = t.get_window_extent(rend)
        (dx0, dy0), (dx1, dy1) = inv.transform((b.x0, b.y0)), inv.transform((b.x1, b.y1))
        under = max([h for x0, x1, h in bars if x0 < dx1 and dx0 < x1] or [0])
        assert under < dy0, f"the name {g} lies on the histogram"
        crossed = [k for k, v in lines_x.items() if dx0 < v < dx1 and k.lower() != g.lower()]
        assert not crossed, f"the name {g} is crossed by the line of {crossed}"
    bp, bc = names["pepE"].get_window_extent(rend), names["clpB"].get_window_extent(rend)
    return (bc.x0 - bp.x1) / dpi
