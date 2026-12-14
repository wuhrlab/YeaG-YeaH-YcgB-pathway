"""Supplementary Figure S3. Dependence on YeaG by UniProt keyword; the substrate sets in the protease knockouts and the protein
classes of the earlier survey without YeaG.

  A  UniProt keywords: share of each keyword's proteins that lose at least 60 % of their degradation in dyeaG
     (keywords selected by Mann-Whitney test on the fraction left, Benjamini-Hochberg q < 0.05; ribosomal proteins as their own row)
  B  each substrate set in the protease-knockout runs of the earlier survey (Gupta et al. 2024), by replicate run
     (code/figure5/panels_protease_knockouts.py)
  C  classes published in the earlier survey: fraction of active degradation removed by dyeaG, one point per protein
     (code/figure5/panels_protease_knockouts.py)

The figure has the style and the width of Figure 5, and its panels have the height of a row of panels of Figure 5
(code/figure5/layout_figure5.py). Row 1 holds A, row 2 holds B and C.

Reads   output/intermediate/: fig5_keywords_rank.tsv, fig5_keywords_rank.json, fig5_survival.tsv, and (through
        panels_protease_knockouts.py) fig5_gupta_classes.tsv, fig5_sets.tsv, per_protein_kdeg_lab_and_gupta_empiricalD.csv
        data/processed/annotation/uniprot_keywords_by_gene.csv
Writes  output/figures/Figure_S3.png (250 dpi) and Figure_S3.pdf
Usage:  python -I -B code/supplementary_figures/plot_figure_S3.py
"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
paths.use("figure5")
import layout_figure5 as L                      # fonts (rcParams), colours, page geometry and the layout check
from layout_figure5 import INK, MUTED, PROT, DG, TKO, FIGW, title, tidy
import panels_protease_knockouts

I = lambda name: paths.need(paths.intermediate(name))

# ---------------- layout: A / B C, two rows of the page grid of layout_figure5.py ----------------
FIGH, _top, _bot = L.figure_rows(2)
LEFT = 1.32                                                         # in; the keyword names stand left of the axes of A
WIDTH = L.GRID_RIGHT * FIGW - LEFT
fig = plt.figure(figsize=(FIGW, FIGH))
_rowh = L.ROW_H / FIGH                                              # one row, as a fraction of the figure height
# Row 1: A alone, with the width it has when it shares a row of two panels (its box in a 1 x 2 grid whose second box stays empty).
gs1 = GridSpec(1, 2, figure=fig, left=LEFT / FIGW, right=L.GRID_RIGHT, top=_top, bottom=_top - _rowh,
               wspace=L.wspace(L.GAP_PAIR, WIDTH), width_ratios=[L.W_KEYWORDS, L.W_CLASSES])
_k = (WIDTH - L.GAP_PAIR) / (L.W_KEYWORDS + L.W_CLASSES)
# Row 2: B and C between the outer axes edges of Figure 5, in the ratio of their base widths, with the gap of a row of two panels.
gs2 = GridSpec(1, 2, figure=fig, left=L.GRID_LEFT, right=L.GRID_RIGHT, top=_bot + _rowh, bottom=_bot,
               wspace=L.wspace(L.GAP_PAIR, L.GRID_W), width_ratios=[L.W_KNOCKOUT_RUNS, L.W_CLASSES])
_k2 = (L.GRID_W - L.GAP_PAIR) / (L.W_KNOCKOUT_RUNS + L.W_CLASSES)
print(f"Supplementary Fig. S3: {FIGW} x {FIGH} in; row height {L.ROW_H:.3f} in; A {_k * L.W_KEYWORDS:.2f} in wide; "
      f"B {_k2 * L.W_KNOCKOUT_RUNS:.2f} in wide, C {_k2 * L.W_CLASSES:.2f} in wide; gap {L.GAP_PAIR:.2f} in")

# ---------------- A: propensity for yeaG-dependent degradation ----------------
axA = fig.add_subplot(gs1[0, 0])
kr = pd.read_csv(I("fig5_keywords_rank.tsv"), sep="\t")
kr["q"] = multipletests(kr.p, method="fdr_bh")[1]
REDUNDANT = {"Transmembrane", "Transmembrane helix", "Cell membrane", "Cell inner membrane",
             "Transcription", "Cell shape"}          # each duplicates a kept keyword's proteins
k = kr[(kr.q < .05) & ~kr.keyword.isin(REDUNDANT)]
rib = json.load(open(I("fig5_keywords_rank.json")))["ribosomal"]
# the share of each keyword's proteins that lose at least 60 % of their degradation in the yeaG deletion
_sv = pd.read_csv(I("fig5_survival.tsv"), sep="\t")
_kw = pd.read_csv(paths.data("annotation", "uniprot_keywords_by_gene.csv"))[["g", "kw"]]; _kw["gl"] = _kw.g.str.lower()
_e = _sv.assign(gl=_sv.g.str.lower()).merge(_kw[["gl", "kw"]], on="gl", how="left").dropna(subset=["surv_yeaG"])
_e["kws"] = _e.kw.astype(str).apply(lambda s_: {x.strip() for x in s_.split(";")})
_e["rib"] = _e.kws.apply(lambda s_: "Ribosomal protein" in s_)
_nr = _e[~_e.rib]; assert len(_e) == 697 and len(_nr) == 678 and int(_e.rib.sum()) == rib["n"]
_dep = lambda v: 100 * float((v <= 0.4).mean())
SHARE_ALL = _dep(_e.surv_yeaG)
rows = [("Ribosomal protein", rib["r"], True, rib["n"], _dep(_e.surv_yeaG[_e.rib]))]
for _, r in k.iterrows():
    _m = _nr.kws.apply(lambda s_: r.keyword in s_); assert int(_m.sum()) == int(r.n), r.keyword
    rows.append((r.keyword, r.r, False, int(r.n), _dep(_nr.surv_yeaG[_m])))
assert all((r[4] > SHARE_ALL) == (r[1] > 0) for r in rows), "a keyword changes side between r and the share"
rows = sorted(rows, key=lambda r: (r[4], r[1]))
print(f"panel A: all {len(_e)} proteins {SHARE_ALL:.1f} % lose at least 60 %; " + "; ".join(f"{r[0]} {r[4]:.0f} % (n {r[3]})" for r in rows[::-1]))
yy = np.arange(len(rows))
ESCAPE = "#6f6e69"
axA.barh(yy, [r[4] - SHARE_ALL for r in rows], left=SHARE_ALL,
         color=[(PROT["yeaG"] if r[4] > SHARE_ALL else ESCAPE) for r in rows], height=.66)
axA.set_yticks(yy)
ABBR = {"Aminoacyl-tRNA synthetase": "Aminoacyl-tRNA synth.", "S-adenosyl-L-methionine": "SAM",
        "Transcription regulation": "Transcription reg.", "Carbohydrate metabolism": "Carbohydrate metab.",
        "Peptidoglycan synthesis": "Peptidoglycan synth.", "Amino-acid biosynthesis": "Amino-acid biosynth."}
axA.set_yticklabels([ABBR.get(r[0], r[0]) + ("  *" if r[2] else "") for r in rows], fontsize=6.1)
for t, r in zip(axA.get_yticklabels(), rows):
    if r[2]: t.set_fontweight("bold")
for i_, r in enumerate(rows):
    axA.text(r[4] + (1.2 if r[4] > SHARE_ALL else -1.2), i_, f"{r[3]}", fontsize=5.8,
             va="center", ha="left" if r[4] > SHARE_ALL else "right", color=MUTED)
axA.axvline(SHARE_ALL, color=MUTED, lw=.9, ls=(0, (3, 2)))
axA.set_xlim(0, 108); axA.set_xticks([0, 20, 40, 60, 80, 100])
axA.set_ylim(-.7, len(rows) - .3)
axA.set_xlabel(f"Proteins that lose at least 60% of their degradation in {DG} (%)",
               fontsize=7.0, color=INK)
axA.tick_params(axis="y", length=0); tidy(axA)
title(axA, "A", "Dependence on YeaG, by UniProt keyword")

# ---------------- B: the substrate sets in the protease knockouts, by replicate run (panels_protease_knockouts.py) ----------------
axB = fig.add_subplot(gs2[0, 0])
panels_protease_knockouts.draw_knockout_runs(axB); tidy(axB)
title(axB, "B", "Each set in the protease knockouts, by replicate run")
for _t in axB.get_legend().get_texts():
    _t.set_text(_t.get_text().replace("YeaG, p < .05/.10", "YeaG substrates").replace("canonical, p < .05/.10", "canonical substrates"))
axB.set_ylabel("Active degradation rate, knockout / wild type", fontsize=7, color=INK)
_D = lambda g: r"$\Delta$$\it{%s}$" % g
axB.set_xticklabels(["wild type", _D("clpP"), _D("lon"), _D("hslV"), _D("clpP") + " " + _D("lon") + "\n" + _D("hslV")], fontsize=6.6, style="normal")

# ---------------- C: the published classes of the earlier survey in the yeaG deletion (panels_protease_knockouts.py) ----------------
axC = fig.add_subplot(gs2[0, 1])
panels_protease_knockouts.draw_survey_classes(axC); tidy(axC)
title(axC, "C", "Classes of Gupta et al. 2024 without YeaG")
axC.set_ylabel(f"Fraction of active degradation removed by {DG}", fontsize=6.6, color=INK)
axC.set_xticklabels(["degrading in\n" + TKO, "redundant", "additive", "ClpP only", "Lon only"], fontsize=6.2)

fig.savefig(paths.figure("Figure_S3.pdf"), dpi=300)
fig.savefig(paths.figure("Figure_S3.png"), dpi=250)
print("wrote", paths.figure("Figure_S3.pdf"), "/ .png")

# ------------------------------------------------------------------ the key of panel B lies on no marker, no bar and no reference line of its panel
fig.canvas.draw(); _r = fig.canvas.get_renderer()
_PT = fig.dpi / 72                                                   # canvas pixels per point
_bb = axB.get_legend().get_window_extent(_r); _hit, _below = [], []
for _l in axB.lines:
    _x, _y = np.asarray(_l.get_xdata(), float), np.asarray(_l.get_ydata(), float)
    if not len(_x): continue
    _p = _l.get_transform().transform(np.column_stack([_x, _y]))
    if len(_p) == 2: _p = np.linspace(_p[0], _p[1], 201)
    _m = (_l.get_markersize() / 2 + _l.get_markeredgewidth() if str(_l.get_marker()) not in ("", "None") else _l.get_linewidth() / 2) * _PT
    _inx = (_p[:, 0] >= _bb.x0 - _m) & (_p[:, 0] <= _bb.x1 + _m)
    if (_inx & (_p[:, 1] >= _bb.y0 - _m) & (_p[:, 1] <= _bb.y1 + _m)).any(): _hit.append(_l)
    if _inx.any(): _below.append((_p[_inx, 1] + _m).max())
print(f"key of panel B: {len(_hit)} of the {len(axB.lines)} lines and markers of the panel under the key; nearest ink under it is "
      f"{(_bb.y0 - max(_below)) / _PT:.1f} pt below the key")
assert not _hit, "the key of panel B lies on data"

# ------------------------------------------------------------------ no text is clipped or touches another text; the panels read A, B, C
L.check_layout(fig, "Supplementary Fig. S3", "ABC")
