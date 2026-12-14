"""Figure 5. The YeaG pathway and the canonical proteases are two degradation pathways with largely distinct substrates.

  A  apparent half-lives by compartment, wild type and dyeaG (mean half-lives as delivered, up to 8 h)
  B  earlier survey (Gupta et al. 2024): wild type against dclpP dlon dhslV, YeaG-pathway substrates in gold
  C  this study: wild type against dyeaG, canonical substrates in purple
  D  batch nitrogen starvation of the ftsH deletion and of its parent strain (runs of Gupta et al. 2024): change of each
     protein over the starvation, centred on the cytoplasmic proteins in neither set (build_ftsh_batch.py)
  E  wild-type half-life of each set
  F  degradation left by each knockout (survival), running median, Spearman correlation
  G  partition of wild-type degradation: canonical (1 - a)(1 + b)/2, YeaG pathway (1 - b)(1 + a)/2, neither ab, with
     a, b = fraction of degradation left in the triple knockout and in dyeaG, each limited to 0..1; by mass flux and per protein
  H  predicted disorder (fraction of residues with AlphaFold pLDDT < 70) of each set
In E and H the median of each set is written at its bar.

The UniProt keywords, the sets in the protease-knockout runs of the earlier survey (a panel of this figure until 2026-12-10)
and the protein classes of that survey are drawn in Supplementary Fig. S3
(code/supplementary_figures/plot_figure_S3.py). Both figures take their style, their width and the height of a row of panels
from layout_figure5.py.

Substrates are the published thresholds (p < .05 degrading in wild type, p < .10 stabilised in the knockout, at least 60 % of
active degradation removed). MEMBERSHIP of the YeaG-pathway set is the pooled call (dyeaG, dyeaH, dycgB as six replicates);
every MEASURED quantity on the axes and in the partition is dyeaG alone. The gray group of panels D and E ("neither") is the set of
proteins assigned to neither pathway (they pass neither set of criteria even with both p thresholds doubled; in D its
cytoplasmic members); the gray groups of B, C and F are all other proteins.

Reads   output/intermediate/: fig5_meta.json, fig5_survival.tsv, fig5_halflives.tsv, fig5_gupta_halflives.tsv,
        fig5_escape_keywords.tsv, fig5_sets.tsv, fig5_tier_fdr.json, fig5_decomposition.json,
        fig3_halflives_by_strain.tsv, fig5_ftsh_batch.tsv
        data/processed/structure/fig5_structure.tsv, data/processed/annotation/UP000000625_83333.fasta
Writes  output/figures/Figure_5.png (250 dpi) and Figure_5.pdf
Usage:  python -I -B code/figure5/plot_figure5.py
"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.gridspec import GridSpec
from scipy.stats import spearmanr
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # python -I leaves the script dir out
import paths
import layout_figure5 as L                      # fonts (rcParams), colours, page geometry and the layout check
from layout_figure5 import INK, MUTED, FAINT, BG, GRID, PROT, CANON, DG, TKO, FIGW, title, tidy

CEIL = 6.0

I = lambda name: paths.need(paths.intermediate(name))
meta = json.load(open(I("fig5_meta.json")))
surv = pd.read_csv(I("fig5_survival.tsv"), sep="\t")
hl = pd.read_csv(I("fig5_halflives.tsv"), sep="\t")
gup = pd.read_csv(I("fig5_gupta_halflives.tsv"), sep="\t")
kw = pd.read_csv(I("fig5_escape_keywords.tsv"), sep="\t")
tiers = pd.read_csv(I("fig5_sets.tsv"), sep="\t").set_index("gl")
_fdr = json.load(open(I("fig5_tier_fdr.json")))
TIER = {"strict": "p < .05/.10", "loose": "p < .10/.20"}
TIERLAB = {(side, t): TIER[t] for side in ("yeaG", "canon") for t in TIER}
LIGHT = {"yeaG": "#f5d27e", "canon": "#b9a3d6"}        # loose-only tier, same hues lighter
_f3 = pd.read_csv(I("fig3_halflives_by_strain.tsv"), sep="\t").groupby("gl", as_index=False)[["WT", "dyeaG"]].median()
_n0 = len(hl); hl = hl.merge(_f3.rename(columns={"WT": "hl_WT", "dyeaG": "hl_dyeaG"}), on="gl", how="left")
assert len(hl) == _n0 == 996 and hl.hl_WT.notna().all() and hl.hl_dyeaG.notna().all()
for df in (gup, hl, surv):
    df["tier_path"] = df.gl.map(tiers.tier_pooled).fillna("none")
    df["tier_canon"] = df.gl.map(tiers.tier_canon).fillna("none")

# ---------------- layout: A B C D / E F G H, two rows of the page grid of layout_figure5.py ----------------
FIGH, _top, _bot = L.figure_rows(2)
fig = plt.figure(figsize=(FIGW, FIGH))
gs = GridSpec(2, 3, figure=fig, hspace=L.GRID_HSPACE, wspace=L.GRID_WSPACE, left=L.GRID_LEFT, right=L.GRID_RIGHT, top=_top, bottom=_bot)
# Row 2 holds four panels, named from left to right in ROW2_ORDER (panels E, F, G, H). Three have a fixed width (ROW2_W, in); the
# predicted-disorder panel, with four violins, takes what is left. The white space between two panels is the larger of what the
# right-hand panel needs left of its axes (ROW2_LEFT: its y-axis label or its row labels) and what the title of the left-hand
# panel needs beyond its axes (ROW2_TITLE: the width of the title at its font size, plus 0.15 in).
ROW2_ORDER = ("halflife", "survival", "partition", "disorder")
ROW2_W = dict(halflife=1.80, survival=1.95, partition=1.95)
ROW2_LEFT = dict(halflife=.45, survival=.50, partition=.58, disorder=.55)
ROW2_TITLE = dict(halflife=2.11, survival=2.41, partition=2.38, disorder=2.14)
_gaps = [max(ROW2_LEFT[b], ROW2_TITLE[a] + .15 - ROW2_W.get(a, 9.)) for a, b in zip(ROW2_ORDER[:-1], ROW2_ORDER[1:])]
ROW2_W["disorder"] = L.GRID_W - sum(ROW2_W.values()) - sum(_gaps)
assert ROW2_ORDER[-1] == "disorder" and ROW2_W["disorder"] >= 2.28, ROW2_W
_p2 = gs[1, :].get_position(fig); SLOT, _x = {}, L.GRID_LEFT * FIGW
for _k, _g in zip(ROW2_ORDER, _gaps + [0.]):
    SLOT[_k] = [_x / FIGW, _p2.y0, ROW2_W[_k] / FIGW, _p2.height]; _x += ROW2_W[_k] + _g
LETTER = {k: "EFGH"[i] for i, k in enumerate(ROW2_ORDER)}
# Row 1 holds four panels as well (A, B, C, D), laid out by the same rule: three fixed widths, the batch-starvation panel takes
# what is left.
ROW1_ORDER = ("compartments", "tko", "dyeaG", "ftsh")
ROW1_W = dict(compartments=2.50, tko=2.00, dyeaG=2.00)
ROW1_LEFT = dict(tko=.50, dyeaG=.50, ftsh=.55)
ROW1_TITLE = dict(compartments=2.37, tko=2.32, dyeaG=2.45, ftsh=1.69)
_gaps1 = [max(ROW1_LEFT[b], ROW1_TITLE[a] + .15 - ROW1_W.get(a, 9.)) for a, b in zip(ROW1_ORDER[:-1], ROW1_ORDER[1:])]
ROW1_W["ftsh"] = L.GRID_W - sum(ROW1_W.values()) - sum(_gaps1)
assert ROW1_W["ftsh"] >= ROW1_TITLE["ftsh"], ROW1_W
_p1 = gs[0, :].get_position(fig); SLOT1, _x = {}, L.GRID_LEFT * FIGW
for _k, _g in zip(ROW1_ORDER, _gaps1 + [0.]):
    SLOT1[_k] = [_x / FIGW, _p1.y0, ROW1_W[_k] / FIGW, _p1.height]; _x += ROW1_W[_k] + _g
print("Figure 5 row 1: " + ", ".join(f"{k} {ROW1_W[k]:.2f} in" for k in ROW1_ORDER) + "; gaps " + ", ".join(f"{g:.2f}" for g in _gaps1) + " in")
print(f"Figure 5: {FIGW} x {FIGH} in; row height {L.ROW_H:.3f} in; row 2: " + ", ".join(f"{LETTER[k]} {k} {ROW2_W[k]:.2f} in" for k in ROW2_ORDER)
      + "; gaps " + ", ".join(f"{g:.2f}" for g in _gaps) + " in")

def key_below(ax, ncol=2, y=-.215, left=False):
    """The key of a scatter panel on one or two lines under its x-axis label, outside the data area; centred under the panel,
    or starting at its left edge (left=True, for a panel at the left of its row)."""
    lg = ax.legend(fontsize=6.0, loc="upper left" if left else "upper center", bbox_to_anchor=(0. if left else .5, y), ncol=ncol,
                   frameon=False, handletextpad=.3, columnspacing=1.4, borderaxespad=0, labelspacing=.35)
    return lg

def ceiling(ax):
    ax.axhline(CEIL, color=MUTED, lw=.8, ls=(0, (3, 2)))
    ax.axvline(CEIL, color=MUTED, lw=.8, ls=(0, (3, 2)))
    ax.plot([0, 7.2], [0, 7.2], color=GRID, lw=1.0, zorder=0)

# ---------------- A: compartments ----------------
axA = fig.add_axes(SLOT1["compartments"])
comp = meta["compartment_turnover"]
ORDER = ["cytoplasm", "membrane", "periplasm / exported"]
COMPCOL = {"cytoplasm": "#e8000b", "membrane": "#00c000", "periplasm / exported": "#1010e0"}   # the compartment colours of Figures 3B-E and 4E
bins = np.linspace(0, 8.2, 42)                                  # axis to 8.2 h
for i, c in enumerate(ORDER):
    sub = hl[hl.compartment == c][["hl_WT", "hl_dyeaG"]].dropna()
    off = (len(ORDER) - 1 - i) * 1.25
    col = COMPCOL[c]
    for lab, sty, fill in (("hl_WT", (0, (3, 2)), False), ("hl_dyeaG", "-", True)):
        h, _ = np.histogram(sub[lab], bins=bins, density=True)
        h = h / max(h.max(), 1e-9)
        axA.plot(bins[:-1], off + h, ls=sty, color=col, lw=1.3)
        if fill:
            axA.fill_between(bins[:-1], off, off + h, color=col, alpha=.20, lw=0)
    axA.text(.12, off + 1.02, f"{c}  (n = {comp[c]['n']})", fontsize=6.3, color=col,
             fontweight="bold", va="top")
axA.axvline(CEIL, color=MUTED, lw=.8, ls=(0, (3, 2)))
axA.set_xlim(0, 8.4); axA.set_ylim(-.06, 3.95); axA.set_yticks([])
axA.set_xlabel("Apparent half-life (h)", fontsize=7.0, color=INK)
axA.plot([], [], ls=(0, (3, 2)), color=MUTED, lw=1.3, label="wild type")
axA.plot([], [], ls="-", color=MUTED, lw=1.3, label=DG)
axA.legend(fontsize=6.2, frameon=False, loc="lower left", bbox_to_anchor=(.02, .0))
for sp in ("top", "right", "left"): axA.spines[sp].set_visible(False)
axA.spines["bottom"].set_color(GRID); axA.tick_params(labelsize=6.6, colors=MUTED)
for _c in ORDER:
    _d = hl[hl.compartment == _c]
    print(f"panel A {_c}: n {len(_d)}, median wild type {_d.hl_WT.median():.2f} h, dyeaG {_d.hl_dyeaG.median():.2f} h, median gain per protein "
          f"{(_d.hl_dyeaG - _d.hl_WT).median():.2f} h, above 5.5 h {100 * (_d.hl_WT > 5.5).mean():.0f}% -> {100 * (_d.hl_dyeaG > 5.5).mean():.0f}%")
title(axA, "A", "Half-life by compartment, \u00b1 YeaG")

# ---------------- B: the earlier survey, with the YeaG-pathway substrates coloured ----------------
axB = fig.add_axes(SLOT1["tko"])
oth = gup[gup.tier_path != "strict"]                            # everything else is grey
axB.scatter(oth.wt, oth.tko, s=3, c=BG, lw=0, rasterized=True)
sub = gup[gup.tier_path == "strict"]
axB.scatter(sub.wt, sub.tko, s=7, c=PROT["yeaG"], lw=0, alpha=.85, zorder=3)
axB.scatter([], [], s=12, c=PROT["yeaG"], lw=0, label=f"YeaG substrates (n = {len(sub)})")
ceiling(axB)
axB.scatter([], [], s=12, c=BG, lw=0, label=f"all others (n = {len(oth):,})")
axB.set_xlim(0, 7.2); axB.set_ylim(0, 7.4)
lgB = key_below(axB, ncol=1)
print(f"panel B: YeaG substrates {len(sub)}, all others {len(oth):,}")
axB.set_xlabel("Half-life, wild type (h)", fontsize=7.0, color=INK)
axB.set_ylabel(f"Half-life, {TKO} (h)", fontsize=7.0, color=INK)
tidy(axB)
title(axB, "B", "YeaG substrates, triple knockout")

# ---------------- C: this study, with the canonical substrates highlighted ----------------
axC = fig.add_axes(SLOT1["dyeaG"])
b_ = hl.dropna(subset=["t_L_WT", "t_L_dyeaG"])
# mean half-lives as delivered (as in Fig. 3C), one row per gene symbol (median where a symbol occurs twice)
assert len(b_) == 996 and b_.hl_WT.notna().all() and b_.hl_dyeaG.notna().all()
_dd = (b_.t_L_WT - b_.hl_WT).abs()[b_.hl_WT < 5.8]
print(f"panel C: mean half-lives as delivered for {len(b_)} proteins; wild type above 6 h: {int((b_.hl_WT > 6).sum())}, dyeaG above 6 h: {int((b_.hl_dyeaG > 6).sum())}; "
      f"beyond the axes: {int(((b_.hl_WT > 7.2) | (b_.hl_dyeaG > 7.4)).sum())}; below 5.8 h they differ from the rate-derived values by a median {_dd.median():.3f} h")
axC.scatter(b_.hl_WT[b_.tier_canon != "strict"], b_.hl_dyeaG[b_.tier_canon != "strict"],
            s=3, c=BG, lw=0, rasterized=True)
sub = b_[b_.tier_canon == "strict"]
axC.scatter(sub.hl_WT, sub.hl_dyeaG, s=6, c=CANON, lw=0, alpha=.80, zorder=3)
axC.scatter([], [], s=12, c=CANON, lw=0, label=f"canonical substrates (n = {len(sub)})")
_nC = len(sub)
_nei = b_[(b_.tier_canon == "none") & (b_.tier_path == "none")
          & b_.gl.map(tiers.deg_yeaG_loose).fillna(False)]
nei_b = _nei[(_nei.t_L_WT < 4.5) & (_nei.t_L_dyeaG < 4.5)]
SELF = {"lexa"}
_sf = nei_b[nei_b.gl.isin(SELF)]
_ns = nei_b[~nei_b.gl.isin(SELF)]
OFF_B = {"hpf": (-9, 11), "lexa": (-9, -11), "ydfz": (10, -8), "ygib": (10, 9)}
ceiling(axC)
axC.scatter([], [], s=12, c=BG, lw=0,
            label=f"all others (n = {int((b_.tier_canon != 'strict').sum()):,})")
print("panel C: fast in wild type and in dyeaG and assigned to neither pathway (drawn as ordinary gray points):", sorted(nei_b.g))
axC.set_xlim(0, 7.2); axC.set_ylim(0, 7.4)
lgC = key_below(axC, ncol=1)
print(f"panel C: canonical substrates {_nC}, all others {int((b_.tier_canon != 'strict').sum()):,}")
axC.set_xlabel("Half-life, wild type (h)", fontsize=7.0, color=INK)
axC.set_ylabel(f"Half-life, {DG} (h)", fontsize=7.0, color=INK)
tidy(axC)
title(axC, "C", "Canonical substrates without YeaG")

def median_on_bar(ax, x, med, txt, fs, line_y):
    """Write the median at its bar: directly above it, or directly below it where the dashed reference line of the panel
    (at line_y) would run through the number."""
    pt = (ax.get_ylim()[1] - ax.get_ylim()[0]) / (ax.get_position().height * fig.get_figheight() * 72)   # data units per point
    above = not (med < line_y <= med + (1.5 + .74 * fs + 1.5) * pt)
    ax.text(x, med + (1.5 if above else -1.5) * pt, txt, fontsize=fs, color=INK, fontweight="bold", ha="center",
            va="bottom" if above else "top")
    return above


# ---------------- D: both sets in batch starvation, with and without FtsH ----------------
axD = fig.add_axes(SLOT1["ftsh"])
fb = pd.read_csv(I("fig5_ftsh_batch.tsv"), sep="\t")
FSETS = [("neither", FAINT), ("set_yeaG", PROT["yeaG"]), ("set_canonical", CANON)]       # the sets and their order as in panel E
FSTRAINS = [("parent", "parent"), ("ftsH", r"$\Delta$$\it{ftsH}$")]
_pos, _dat, _col = [], [], []
for _j, (_st, _) in enumerate(FSTRAINS):
    for _i, (_c, _cc) in enumerate(FSETS):
        _pos.append(_j * 3.7 + _i); _dat.append(fb.loc[fb[_c].astype(bool), _st].to_numpy()); _col.append(_cc)
_pv = axD.violinplot(_dat, positions=_pos, widths=.84, showextrema=False, showmedians=False)
for _pc, _cc in zip(_pv["bodies"], _col):
    _pc.set_facecolor(_cc); _pc.set_alpha(.45); _pc.set_edgecolor(_cc); _pc.set_linewidth(.9)
for _x0, _v, _cc in zip(_pos, _dat, _col):
    axD.plot([_x0 - .30, _x0 + .30], [np.median(_v)] * 2, color=_cc, lw=2.0, solid_capstyle="butt")
axD.axhline(0, color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=0)
axD.set_xticks([1, 4.7]); axD.set_xticklabels([lab for _, lab in FSTRAINS], fontsize=6.6)
for _t in axD.get_xticklabels(): _t.set_color(MUTED); _t.set_fontweight("bold")
axD.set_xlim(-.75, 7.15); axD.set_ylim(-1.3, .5)
axD.set_ylabel("Change over starvation (log$_2$)", fontsize=7.0, color=INK)
axD.tick_params(axis="x", length=0); tidy(axD)
print("panel D:", [(st, c, len(v), round(float(np.median(v)), 3), f"{100 * float(((v < -1.3) | (v > .5)).mean()):.1f}% beyond the axis")
                   for (st, _), vs in zip(FSTRAINS, (_dat[:3], _dat[3:])) for (c, _), v in zip(FSETS, vs)])
title(axD, "D", "Both sets without FtsH")

# ---------------- E: half-life by substrate class ----------------
axHL = fig.add_axes(SLOT["halflife"])
# Three violins: proteins assigned to neither pathway, YeaG-pathway substrates, canonical substrates.
SETS = [("neither", FAINT, None, None),
        ("YeaG\nsubstrates", PROT["yeaG"], "tier_path", "strict"),
        ("canonical\nsubstrates", CANON, "tier_canon", "strict")]
_none = (hl.tier_path == "none") & (hl.tier_canon == "none")
data = [hl.hl_WT[_none if c is None else hl[c] == v].dropna().to_numpy()
        for _, _, c, v in SETS]
parts = axHL.violinplot(data, positions=range(len(SETS)), widths=.78, showextrema=False,
                       showmedians=False)
for pc, (_, col, _c, _v) in zip(parts["bodies"], SETS):
    pc.set_facecolor(col); pc.set_alpha(.45); pc.set_edgecolor(col); pc.set_linewidth(.9)
for i, (v, (k, col, _c, _v)) in enumerate(zip(data, SETS)):
    axHL.plot([i - .21, i + .21], [np.median(v)] * 2, color=col, lw=2.0, solid_capstyle="butt")
axHL.axhline(CEIL, color=MUTED, lw=.8, ls=(0, (3, 2)))
axHL.set_xticks(range(len(SETS)))
axHL.set_xticklabels([k for k, _, _, _ in SETS], fontsize=5.6)
for t, (_, col, _c, _v) in zip(axHL.get_xticklabels(), SETS):
    t.set_color(col); t.set_fontweight("bold")
axHL.set_ylim(0, 8.75); axHL.set_ylabel("Half-life in wild type (h)", fontsize=7.0, color=INK)
for i, v in enumerate(data): median_on_bar(axHL, i, float(np.median(v)), f"{np.median(v):.2f}", 6.0, CEIL)
axHL.tick_params(axis="x", length=0); tidy(axHL)
print("panel E medians (as delivered):", [(k.replace(chr(10), " "), len(v), round(float(np.median(v)), 2)) for v, (k, _, _, _) in zip(data, SETS)])
title(axHL, LETTER["halflife"], "Wild-type half-life of each set")


# ---------------- F: per protein ----------------
axE = fig.add_axes(SLOT["survival"])
oth_f = surv[(surv.tier_path != "strict") & (surv.tier_canon != "strict")]      # everything that is in neither set
axE.scatter(oth_f.surv_canon, oth_f.surv_yeaG, s=3.5, c=BG, lw=0, rasterized=True)
for lab, c_, col in (("canonical substrates", "tier_canon", CANON), ("YeaG substrates", "tier_path", PROT["yeaG"])):
    sub = surv[surv[c_] == "strict"]
    axE.scatter(sub.surv_canon, sub.surv_yeaG, s=6, c=col, lw=0, alpha=.75, zorder=3)
    axE.scatter([], [], s=12, c=col, lw=0, label=f"{lab} (n = {len(sub)})")
axE.scatter([], [], s=12, c=BG, lw=0, label=f"all others (n = {len(oth_f)})")
print("panel F:", {t.get_text() for t in []} or [h.get_label() for h in axE.get_legend_handles_labels()[0]])
lg = key_below(axE, ncol=3, left=(ROW2_ORDER[0] == "survival"))
axE.set_xlabel(f"Fraction left behind by {TKO}", fontsize=6.8, color=INK)
axE.set_ylabel(f"Fraction left behind by {DG}", fontsize=6.8, color=INK)
_ok = surv.dropna(subset=["surv_canon", "surv_yeaG"])
_rho, _p = spearmanr(_ok.surv_canon, _ok.surv_yeaG)
# Running median in ten equal-count bins of x, each point placed at the bin's MEDIAN x (the axis
# is skewed, so edge midpoints would misplace them), connected, filled. The relationship is not linear (0.9 -> 0.6 -> 0.4 -> ~0 and
# flat), so no straight line is drawn.
_bin = pd.qcut(_ok.surv_canon.rank(method="first"), 10, labels=False)
_rm = _ok.groupby(_bin).agg(x=("surv_canon", "median"), y=("surv_yeaG", "median"))
axE.plot(_rm.x, _rm.y, "-", color=INK, lw=1.4, zorder=7)
axE.plot(_rm.x, _rm.y, "o", ms=4.2, mfc=INK, mec="white", mew=.8, zorder=8)
axE.text(.97, .50, f"\u03c1 = {_rho:.2f}", transform=axE.transAxes, fontsize=7.0,
         color=INK, fontweight="bold", ha="right", va="center")
axE.set_xlim(-.03, 1.25); axE.set_ylim(-.05, 1.35); tidy(axE)
assert len(surv) == 697
title(axE, LETTER["survival"], "Degradation left by each knockout")

# ---------------- G: where wild-type degradation goes ----------------
axF = fig.add_axes(SLOT["partition"])
_d = json.load(open(I("fig5_decomposition.json")))
# the symmetric split, exact values (see the docstring); checked against the stored one-decimal values of fig5_decomposition.json.
def _canonical_first():
    import re as _re
    _MW_AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", [71.08, 103.14, 115.09, 129.12, 147.18, 57.05, 137.14, 113.16, 128.17, 113.16,
                                             131.19, 114.10, 97.12, 128.13, 156.19, 87.08, 101.10, 99.13, 186.21, 163.18]))
    seqs, key, cur = {}, None, []
    for ln in open(paths.data("annotation", "UP000000625_83333.fasta")):
        if ln.startswith(">"):
            if key: seqs[key] = "".join(cur)
            m_ = _re.search(r"GN=(\S+)", ln); key = m_.group(1).lower() if m_ else None; cur = []
        elif key: cur.append(ln.strip())
    if key: seqs[key] = "".join(cur)
    mw = {g: sum(_MW_AA.get(c, 110) for c in q) + 18.0 for g, q in seqs.items()}
    t = pd.read_csv(I("fig5_survival.tsv"), sep="\t"); t["mw"] = t.gl.map(mw)
    mf = t.dropna(subset=["surv_canon", "surv_yeaG", "conc", "mw"]); assert len(mf) == 690, len(mf)
    a_, b_ = mf.surv_canon.clip(0, 1), mf.surv_yeaG.clip(0, 1)
    # the mean of the two orders of counting (what either deletion alone removes is split equally)
    parts = {"canonical": (1 - a_) * (1 + b_) / 2, "yeaG": (1 - b_) * (1 + a_) / 2, "unexplained": a_ * b_}
    assert np.allclose(sum(parts.values()), 1.0)
    out = []
    for w in (mf.conc * mf.mw * (mf.L_WT + mf.G_WT) / 2, pd.Series(1.0, index=mf.index)):
        tot = float(w.sum()); out.append({"total_pct": {k: 100 * float((w * v).sum()) / tot for k, v in parts.items()}})
    for got, key_ in zip(out, ("shapley_flux", "shapley_per_protein")):
        for k in parts: assert abs(got["total_pct"][k] - _d[key_]["total_pct"][k]) < 0.051, (key_, k)
    return out
dec, decn = _canonical_first()
print("panel G, mean of the two orders:", {k: round(v, 3) for k, v in dec["total_pct"].items()}, {k: round(v, 3) for k, v in decn["total_pct"].items()})
NAMES = [(TKO, "canonical", CANON),
         (DG, "yeaG", PROT["yeaG"]), ("neither", "unexplained", FAINT)]
for row, (src, rlab) in enumerate(((dec, "mass flux"), (decn, "per protein"))):
    y = -row * 0.62
    left = 0.0
    for _, key, col in NAMES:
        v = src["total_pct"][key]
        axF.barh([y], [v], left=[left], color=col, height=.40)
        axF.text(left + v / 2, y, f"{v:.0f}", fontsize=7.2,
                 color="white" if col == CANON else INK, fontweight="bold",
                 ha="center", va="center")
        left += v
    axF.text(-1.5, y, rlab, fontsize=6.2, color=MUTED, ha="right", va="center")

# names under the lower bar, placed by measured width - centring collided them
_r = fig.canvas.get_renderer()
left, placed = 0.0, []
for lab, key, col in NAMES:
    v = decn["total_pct"][key]
    t = axF.text(0, -1.02, lab, fontsize=6.4, color=col, fontweight="bold", va="center")
    w = t.get_window_extent(_r).width / fig.dpi / (axF.get_position().width * FIGW) * 100
    x = min(max(left + v / 2 - w / 2, 0.0), 100.0 - w)
    if placed and x < placed[-1] + 2.0:
        x = placed[-1] + 2.0
    t.set_x(x); placed.append(x + w); left += v

axF.set_xlim(0, 100); axF.set_ylim(-1.25, .38)
axF.set_yticks([]); axF.set_xticks([])
for sp in ("top", "right", "left", "bottom"): axF.spines[sp].set_visible(False)
title(axF, LETTER["partition"], "Partition of wild-type degradation")

# ---------------- H: structural order ----------------
st = pd.read_csv(paths.data("structure", "fig5_structure.tsv"), sep="\t")
axG = fig.add_axes(SLOT["disorder"])
st["tier_path"] = st.gl.map(tiers.tier_pooled).fillna("none")
st["deg_notpath"] = (st.gl.map(tiers.deg_yeaG_strict).fillna(False).astype(bool)
                     & (st.tier_path == "none"))
st["tier_canon"] = st.gl.map(tiers.tier_canon).fillna("none")
SETS2 = [("whole\nproteome", BG, None, None),
         ("degrading,\nnot YeaG", FAINT, "deg_notpath", True),
         ("canonical\nsubstrates", CANON, "tier_canon", "strict"),
         ("YeaG\nsubstrates", PROT["yeaG"], "tier_path", "strict")]
dat = [st.f_disorder.to_numpy() if c is None else st.f_disorder[st[c] == v].to_numpy()
       for _, _, c, v in SETS2]
pv = axG.violinplot(dat, positions=range(len(SETS2)), widths=.80, showextrema=False)
for pc, (_, col, _c, _v) in zip(pv["bodies"], SETS2):
    pc.set_facecolor(col); pc.set_alpha(.55); pc.set_edgecolor(col); pc.set_linewidth(.9)
for i, (v, (k, col, _c, _v)) in enumerate(zip(dat, SETS2)):
    axG.plot([i - .22, i + .22], [np.median(v)] * 2, color=col, lw=2.0, solid_capstyle="butt")
axG.axhline(np.median(dat[0]), color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=0)
axG.set_xticks(range(len(SETS2)))
axG.set_xticklabels([k for k, _, _, _ in SETS2], fontsize=5.6)
for t, (_, col, _c, _v) in zip(axG.get_xticklabels(), SETS2):
    t.set_color(col if col != BG else MUTED); t.set_fontweight("bold")
axG.set_ylim(-.022, .30)
for i, v in enumerate(dat): median_on_bar(axG, i, float(np.median(v)), f"{np.median(v):.3f}", 6.2, float(np.median(dat[0])))
axG.set_ylabel("Disordered fraction (pLDDT < 70)", fontsize=7.0, color=INK)
axG.tick_params(axis="x", length=0); tidy(axG)
title(axG, LETTER["disorder"], "Predicted disorder of each set")

fig.savefig(paths.figure("Figure_5.pdf"), dpi=300)
fig.savefig(paths.figure("Figure_5.png"), dpi=250)
print("wrote", paths.figure("Figure_5.pdf"), "/ .png")

# ------------------------------------------------------------------ the keys of B, C and F lie under their panel, outside every axes and on no other text
fig.canvas.draw(); _r = fig.canvas.get_renderer()
import matplotlib.text as _mt
_all_axes = fig.get_axes()
for _nm, _lg in (("B", lgB), ("C", lgC), (LETTER["survival"], lg)):
    _bb = _lg.get_window_extent(_r)
    _in = [a for a in _all_axes if a.get_window_extent(_r).overlaps(_bb)]
    _tx = [t.get_text() for t in fig.findobj(_mt.Text) if t.get_visible() and t.get_text().strip() and t not in _lg.get_texts()
           and t.get_window_extent(_r).overlaps(_bb) and t.get_text() not in [x.get_text() for x in _lg.get_texts()]]
    print(f"key of panel {_nm}: overlaps {len(_in)} axes, texts touched: {_tx}; width {_bb.width / fig.dpi:.2f} in")
    assert not _in and not _tx, _nm

# ------------------------------------------------------------------ no text is clipped or touches another text; the panels read A to H
L.check_layout(fig, "Figure 5", "ABCDEFGH")
