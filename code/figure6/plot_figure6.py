"""Figure 6: raising the module lowers its substrates.

  A  drawing (made here with matplotlib): SdsR base-pairs with the 5' untranslated regions of yeaG and ycgB (RNA-RNA
     interaction data of McQuail et al. 2024, Supplementary Data 3); repression of yeaG translation is shown there by a
     reporter, repression of ycgB is inferred and drawn dashed; circles, about two-fold (YeaG, YeaH) and 1.6-fold (YcgB)
     more protein without SdsR
  B  protein change in the sdsR deletion relative to wild type by substrate class (data of McQuail et al. 2024)
  C  the same change against each protein's dependence on YeaG in the chemostats, with the medians of eight bins

Reads   output/intermediate/sdsR_limma_with_fig5_sets.tsv (written by
        code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py: Limma log2 sdsR deletion / wild type with the
        substrate classes of Figure 5)
Writes  output/figures/Figure_6.png / .pdf
The script asserts the numbers of the Results (156 / 333 / 1,523 proteins, medians -0.31 / 0.00 / +0.08, rho -0.39, n 1,611).
Usage:  python -I -B code/figure6/plot_figure6.py
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch, FancyArrowPatch, Arc
from scipy import stats
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT, ARROW = "#0b0b0b", "#52514e", "#9b9a95", "#666666"
BG, GRID = "#c9c8c3", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}; CANON = "#6a3d9a"
D = "Δ"; DS = D + r"$\it{sdsR}$"; DG = D + r"$\it{yeaG}$"
FIGW, FIGH = 10.6, 3.15
fig = plt.figure(figsize=(FIGW, FIGH))

def title(ax, lab, t): ax.set_title(f"{lab}   {t}", loc="left", fontsize=8.2, fontweight="bold", pad=6)
def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)

# ---------------------------------------------------------------- A: the cartoon
W, H = 100.0, 46.0
axK = fig.add_axes([0.030, 0.04, 0.475, 0.80]); axK.set_xlim(0, W); axK.set_ylim(0, H); axK.axis("off")
title(axK, "A", "SdsR and translation of the module")
ax = axK
Y0 = 24.0
# the two transcripts of the module in each state: start of the mRNA line, its genes (start, end, name), its end
LOCI = (dict(x=4.0, genes=((10.6, 18.1, "yeaG"), (18.6, 25.6, "yeaH")), end=26.6, known=True),
        dict(x=34.0, genes=((40.6, 47.1, "ycgB"),), end=48.1, known=False))
def xt_of(l): return (l["genes"][0][0] + l["genes"][-1][1]) / 2
def mrna(x0, l, y=Y0):
    ax.plot([x0 + l["x"], x0 + l["end"]], [y, y], color=INK, lw=1.3, solid_capstyle="butt", zorder=1)
    ax.text(x0 + l["x"] - 0.9, y, "5′", fontsize=6.4, color=MUTED, ha="right", va="center")
    ax.text(x0 + l["end"] + 0.7, y, "3′", fontsize=6.4, color=MUTED, ha="left", va="center")
    for (a, b, key) in l["genes"]:
        ax.add_patch(Rectangle((x0 + a, y - 2.5), b - a, 5.0, facecolor=PROT[key], edgecolor="none", zorder=2))
        ax.text(x0 + (a + b) / 2, y, key, fontsize=7.0, color="white", style="italic", ha="center", va="center", zorder=3)
def translation(x0, l, lw, y=Y0):
    xt = x0 + xt_of(l)
    ax.add_patch(FancyArrowPatch((xt, y - 3.4), (xt, y - 10.4), arrowstyle="-|>", mutation_scale=7 + 2.2 * lw, lw=lw,
                                 color=ARROW, shrinkA=0, shrinkB=0, zorder=2))
def proteins(x0, l, n, y=9.4, r=1.3, s=3.1):
    xt = x0 + xt_of(l); keys = [g[2] for g in l["genes"]]
    if len(keys) == 2: groups = ((keys[0], [xt - 1.6 - s * i for i in range(n)]), (keys[1], [xt + 1.6 + s * i for i in range(n)]))
    else: groups = ((keys[0], [xt + s * (i - (n - 1) / 2) for i in range(n)]),)
    for key, xs in groups:
        for x in xs: ax.add_patch(Circle((x, y), r, facecolor=PROT[key], edgecolor="none"))
        ax.text(sum(xs) / len(xs), y - 4.6, key[0].upper() + key[1:], fontsize=6.8, color=INK, ha="center", va="center")
def sdsr(x0, l, y=Y0):
    """SdsR paired with the leader of the transcript; the blunt line to translation is dashed where repression is inferred."""
    xl = x0 + l["x"]; yb = y + 3.3
    for i in range(5):
        x = xl + 1.6 + 1.1 * i; ax.plot([x, x], [y + 0.6, yb - 0.5], color=INK, lw=0.7, zorder=1)
    ax.plot([xl + 6.7, xl + 0.8, xl + 0.8], [yb, yb, yb + 5.0], color=INK, lw=1.3, solid_joinstyle="round", zorder=2)
    ax.add_patch(Arc((xl - 0.2, yb + 5.0), 2.0, 2.6, theta1=0, theta2=180, color=INK, lw=1.3, zorder=2))
    ax.plot([xl - 1.2, xl - 1.2], [yb + 5.0, yb + 1.6], color=INK, lw=1.3, zorder=2)
    for yy in (yb + 2.2, yb + 3.3, yb + 4.4): ax.plot([xl - 0.9, xl + 0.5], [yy, yy], color=INK, lw=0.7, zorder=1)
    ax.text(xl + 2.3, yb + 3.4, "SdsR", fontsize=7.0, color=INK, ha="left", va="center")
    xb = x0 + xt_of(l) - 1.7
    ax.plot([xl + 3.8, xl + 3.8, xb], [y - 1.2, y - 6.8, y - 6.8], color=ARROW, lw=1.1, solid_joinstyle="round", zorder=1,
            ls="-" if l["known"] else (0, (3.2, 2.2)))
    ax.plot([xb, xb], [y - 8.2, y - 5.4], color=ARROW, lw=1.6, zorder=2)
def rpos(x0, y=Y0):
    """RpoS above the first SdsR, with an arrow to each of the two."""
    yb = y + 3.3; xa = [x0 + l["x"] - 0.2 for l in LOCI]
    ax.add_patch(FancyBboxPatch((xa[0] - 2.4, y + 14.6), 8.4, 4.6, boxstyle="round,pad=0.02,rounding_size=0.7", facecolor="white",
                                edgecolor=ARROW, lw=1.0))
    ax.text(xa[0] + 1.8, y + 16.9, "RpoS", fontsize=6.8, color=INK, ha="center", va="center")
    ax.add_patch(FancyArrowPatch((xa[0], y + 14.4), (xa[0], yb + 6.9), arrowstyle="-|>", mutation_scale=8, lw=1.1, color=ARROW,
                                 shrinkA=0, shrinkB=0))
    ax.plot([xa[0] + 6.2, xa[1], xa[1]], [y + 16.9, y + 16.9, y + 13.0], color=ARROW, lw=1.1, solid_joinstyle="round", zorder=1)
    ax.add_patch(FancyArrowPatch((xa[1], y + 13.2), (xa[1], yb + 6.9), arrowstyle="-|>", mutation_scale=8, lw=1.1, color=ARROW,
                                 shrinkA=0, shrinkB=0))
N_PROT = {True: {"yeaG": 2, "ycgB": 2}, False: {"yeaG": 4, "ycgB": 3}}     # with SdsR, without: about 2-fold and 1.6-fold
for x0, name, has in ((0.0, "wild type", True), (50.0, None, False)):
    if name: ax.text(x0 + 12.5, 43.6, name, fontsize=7.4, fontweight="bold", color=INK, ha="left", va="center")
    else:
        _t = ax.text(x0 + 12.5, 43.6, D, fontsize=7.4, fontweight="bold", color=INK, ha="left", va="center")
        fig.canvas.draw(); _w = _t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi / (0.475 * FIGW) * W
        ax.text(x0 + 12.5 + _w, 43.6, "sdsR", fontsize=7.4, fontweight="bold", style="italic", color=INK, ha="left", va="center")
    if has: rpos(x0)
    for l in LOCI:
        mrna(x0, l)
        if has: sdsr(x0, l)
        translation(x0, l, 0.9 if has else (2.3 if l["known"] else 1.7))
        proteins(x0, l, N_PROT[has][l["genes"][0][2]])

# ---------------------------------------------------------------- data
L = pd.read_csv(paths.need(paths.intermediate("sdsR_limma_with_fig5_sets.tsv")), sep="\t")
sets = [("YeaG strict", "YeaG\nsubstrates", PROT["yeaG"]), ("canonical strict", "canonical\nsubstrates", CANON), ("other", "all\nother", BG)]
med = {k: float(L.logFC[L.set == k].median()) for k, _, _ in sets}; nn = {k: int((L.set == k).sum()) for k, _, _ in sets}
assert (nn["YeaG strict"], nn["canonical strict"], nn["other"]) == (156, 333, 1523), nn
assert abs(med["YeaG strict"] + 0.31) < .006 and abs(med["canonical strict"]) < .006 and abs(med["other"] - 0.08) < .006, med

# ---------------------------------------------------------------- B: change by set
axL = fig.add_axes([0.565, 0.215, 0.165, 0.625]); rng = np.random.default_rng(3)
for i, (k, lab, col) in enumerate(sets):
    v = L.logFC[L.set == k].to_numpy()
    axL.scatter(i + rng.uniform(-.30, .30, len(v)), v, s=3.2, c=col, lw=0, alpha=.75 if k != "other" else .6, rasterized=True, zorder=2)
    axL.plot([i - .36, i + .36], [med[k]] * 2, color=INK, lw=1.6, zorder=4)
axL.axhline(0, color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=1)
axL.set_xlim(-.6, 2.6); axL.set_ylim(-2.05, 1.62); axL.set_yticks([-1.5, -1, -.5, 0, .5, 1, 1.5]); axL.set_xticks(range(3)); axL.set_xticklabels([s[1] for s in sets], fontsize=5.9)
# The median of each set is written at its bar, as in Fig. 5E: directly above it, or directly below it where the dashed zero
# line would run through the number. A white outline keeps the number readable on the points.
_pt = (axL.get_ylim()[1] - axL.get_ylim()[0]) / (axL.get_position().height * fig.get_figheight() * 72)      # data units per point
for i, (k, _, _) in enumerate(sets):
    _above = not (med[k] < 0 <= med[k] + (1.5 + .74 * 6.0 + 1.5) * _pt)
    axL.text(i, med[k] + (1.5 if _above else -1.5) * _pt, f"{med[k]:+.2f}", fontsize=6.0, color=INK, fontweight="bold", ha="center",
             va="bottom" if _above else "top", zorder=5, path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
axL.set_ylabel(f"log$_2$ {DS} / wild type", fontsize=7.0, color=INK); tidy(axL); axL.tick_params(axis="x", length=0)
title(axL, "B", "Protein change without SdsR")

# ---------------------------------------------------------------- C: against dependence on YeaG
axM = fig.add_axes([0.815, 0.215, 0.165, 0.625])
d = L[["dep_log2", "logFC"]].dropna(); rho, p = stats.spearmanr(d.dep_log2, d.logFC)
assert len(d) == 1611 and abs(rho + 0.39) < .006, (len(d), rho)
axM.scatter(d.dep_log2, d.logFC, s=3.0, c=BG, lw=0, alpha=.7, rasterized=True, zorder=2)
d["bin"] = pd.qcut(d.dep_log2, 8, duplicates="drop"); t = d.groupby("bin", observed=True).agg(x=("dep_log2", "median"), y=("logFC", "median"))
axM.plot(t.x, t.y, "-o", color=INK, lw=1.4, ms=3.2, zorder=4)
axM.axhline(0, color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=1)
axM.text(.97, .95, f"ρ = {rho:.2f}", transform=axM.transAxes, fontsize=6.6, color=INK, fontweight="bold", ha="right", va="top")
axM.set_xlim(-1.5, 2.1); axM.set_ylim(-2.05, 1.62); axM.set_yticks([-1.5, -1, -.5, 0, .5, 1, 1.5])
axM.set_xlabel(f"log$_2$ half-life {DG} / wild type", fontsize=7.0, color=INK); axM.set_ylabel(f"log$_2$ {DS} / wild type", fontsize=7.0, color=INK)
tidy(axM); title(axM, "C", "Against YeaG dependence")
print("medians", {k: round(v, 3) for k, v in med.items()}, "n", nn, "rho %.3f n %d; beyond the axes L %d, M %d" % (
    rho, len(d), int((L.logFC[L.set.isin([s[0] for s in sets])].abs() > 1.5).sum()),
    int(((d.dep_log2 < -1.5) | (d.dep_log2 > 2.1) | (d.logFC.abs() > 1.5)).sum())))
for ext in ("png", "pdf"): fig.savefig(paths.figure(f"Figure_6.{ext}"), dpi=250)
print("wrote", paths.figure("Figure_6.png"), "/ .pdf")
