"""Figure 7. A proposed model for the YeaG-YeaH-YcgB pathway.

  A  abundance of YeaG, YeaH and YcgB across nitrogen starvation (CALIPER posterior medians with 95 % credible intervals;
     one culture, 34 label-free runs, 3 to 51 h), with the levels of one, two and three copies per six YeaG
  B  the TpkB hexamer (PDB 9XIQ), NorQ6:NorD1 (PDB 9QHD) and the predicted YeaG6:YeaH1:YcgB1, three renders from one view
     and one zoom, set on one canvas at their own pixels (one magnification, one 50 A scale bar)
  C  modeled metal site of YcgB superimposed on that of the T. thermophilus homolog (render)
  D  regulation and proposed action of the module (drawing, model_panels.py)

Layout: the panels are laid out on a grid of four rows on a canvas of 11.6 x 12.65 in. A and B fill the first row; C and D
stand side by side at the top of the second row. The figure is the upper 5.95 in of the canvas; the rest of the canvas is
empty and is not written.

Reads   output/intermediate/fig7_timecourse.csv (collect_module.py, then add_mole_fractions.py)
        assets/figure7/ (structure renders made in PyMOL and the JSON files that carry their frame and scale)
Writes  output/figures/Figure_7.png / .pdf

Usage:  python -I -B code/figure7/plot_figure7.py
"""
import os, sys, io, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.gridspec import GridSpec
from matplotlib.transforms import Bbox
from PIL import Image
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import model_panels

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}
NORD_DX, NORD_DY = -300, -260                                               # offset of the label "MIDAS (NorD)" from its site, canvas pixels
SITE_RENDER = paths.asset("figure7", "panelC_ycgB_site_superposition.png")
DPI = 250                                                                   # of the PNG
FIG_W, CANVAS_H = 11.6, 12.65                                               # the canvas on which the panels are laid out
ROWS = dict(height_ratios=[2.35, 2.45, 1.38, 3.99], hspace=.27, left=.062, right=.985, top=.968, bottom=.012)      # its grid of four rows
CUT_PX = 1675                                                               # pixel rows at the bottom of the canvas that are not written (6.70 in)
FIG_H = CANVAS_H - CUT_PX / DPI                                             # 5.95 in: the height of the figure as written
GAP_CD = .37                                                                # inches of white between the metal-site render and the scheme

fig = plt.figure(figsize=(FIG_W, CANVAS_H))
gs = GridSpec(4, 1, figure=fig, **ROWS)


def title(ax, lab, t, pad=6):
    ax.set_title(f"{lab}   {t}", loc="left", fontsize=8.6, fontweight="bold", pad=pad, color=INK)


def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)


# ---------------- panel B, prepared first because its width sets the width of panel A ----------------
# Three renders from ONE view and ONE zoom (made in PyMOL; the JSON files beside the pictures carry the frame, the scale and the
# projected positions of the marked sites).
_jb = json.load(open(paths.asset("figure7", "panelB_three_matched.json"))); _apx = _jb["angstrom_per_pixel"]
_jpair = json.load(open(paths.asset("figure7", "panelB_matched.json")))
assert _apx == _jpair["angstrom_per_pixel"] and all(_jb[k] == v for k, v in _jpair.items()), "the three-structure frame is not the frame of the existing panel"
_chk = _jb["checks"]["existing_renders_reproduced"]
assert all(v["md5_existing"] == v["md5_rendered_again"] for v in _chk.values()), _chk
_KEYS = ("tpkb", "exp", "pred")
_CAPS = {"tpkb": "TpkB$_6$\ncryo-EM (9XIQ)", "exp": "NorQ$_6$ : NorD$_1$\ncryo-EM (9QHD)", "pred": "YeaG$_6$ : YeaH$_1$ : YcgB$_1$\nAlphaFold 3 prediction"}
_FILE_B = {"tpkb": "panelB_tpkb_matched.png", "exp": "panelB_exp_midas_matched.png", "pred": "panelB_pred_matched.png"}      # NorQ6:NorD1 with the MIDAS of NorD marked
_imB = {k: mpimg.imread(paths.asset("figure7", _FILE_B[k]))[..., :3] for k in _KEYS}
_jm = json.load(open(paths.asset("figure7", "panelB_exp_midas.json")))
assert _jm["angstrom_per_pixel"] == _apx
_inkB = {k: im.min(axis=2) < .97 for k, im in _imB.items()}
_p = 25
for _k in _KEYS:                                              # the scale is checked against each picture
    assert _imB[_k].shape[:2] == (_jb["image_px"][1], _jb["image_px"][0]), (_k, _imB[_k].shape)
    _x = np.nonzero(_inkB[_k].any(axis=0))[0]
    assert abs((_x.max() - _x.min()) * _apx / _jb[f"{_k}_width_A"] - 1) < .05, (_k, (_x.max() - _x.min()) * _apx, _jb[f"{_k}_width_A"])
    print(f"panel B, {_k}: drawn width {(_x.max() - _x.min()) * _apx:.1f} A, all atoms {_jb[f'{_k}_width_A']} x {_jb[f'{_k}_height_A']} A")
_ys = np.nonzero(np.any([m.any(axis=1) for m in _inkB.values()], axis=0))[0]
_Y0, _Y1 = max(_ys.min() - _p, 0), _ys.max() + _p             # ONE vertical box for the three: the ring axes stay at one height
_hb = _Y1 - _Y0
_XB = {}
for _k in _KEYS:
    _x = np.nonzero(_inkB[_k].any(axis=0))[0]; _XB[_k] = (max(_x.min() - _p, 0), _x.max() + _p)
_GAP = 50                                                     # white pixels between neighbours
_xo, _acc = {}, 0
for _k in _KEYS:
    _xo[_k] = _acc; _acc += _XB[_k][1] - _XB[_k][0] + _GAP
_Wc = _acc - _GAP
_canvas = np.ones((_hb, _Wc, 3), dtype=_imB["exp"].dtype)
for _k in _KEYS:
    _canvas[:, _xo[_k]:_xo[_k] + _XB[_k][1] - _XB[_k][0]] = _imB[_k][_Y0:_Y1, _XB[_k][0]:_XB[_k][1]]
# the magnification of panel B: that of the renders of NorQ6:NorD1 and of the prediction in one common box, each in a cell of a two-column grid
_ink2 = _inkB["exp"] | _inkB["pred"]; _y2, _x2 = np.nonzero(_ink2)
_h2 = (_y2.max() + _p) - max(_y2.min() - _p, 0); _w2 = (_x2.max() + _p) - max(_x2.min() - _p, 0)
_row_pair = gs[0].subgridspec(1, 2, width_ratios=[1.12, 1], wspace=.10)
_cell_pair = _row_pair[1].subgridspec(2, 2, height_ratios=[.09, 1], wspace=.02, hspace=0)[1, 0].get_position(fig)
_ppi = max(_w2 / (_cell_pair.width * FIG_W), _h2 / (_cell_pair.height * CANVAS_H))       # pixels of the render per inch of the figure
_B_w, _B_h = _Wc / _ppi, _hb / _ppi
_ROW_W = (.985 - .062) * FIG_W; _GAP_AB = .50
_A_w = _ROW_W - _B_w - _GAP_AB
assert _A_w > 3.9, (_A_w, "panel A would become too narrow")

# ---------------- row 1: A abundance, B two solved rings and the predicted module ----------------
row0 = gs[0].subgridspec(1, 2, width_ratios=[_A_w, _B_w], wspace=_GAP_AB / ((_A_w + _B_w) / 2))
# Panel A: CALIPER on the 34 label-free runs of one culture of the time course (3 to 51 h). All three proteins have a point estimate
# in every run. Band = 95 % credible interval of each estimate (the mole_fraction_2.5 / mole_fraction_97.5 of the per-run tables).
# The time axis is broken between 24 and 44.25 h. Dashed vertical = growth arrest at 6.25 h, as in Figures 1 and 2.
_subA = row0[0].subgridspec(1, 2, width_ratios=[22.4, 3.3], wspace=.035)
axA = fig.add_subplot(_subA[0]); axA2 = fig.add_subplot(_subA[1], sharey=axA)
tc = pd.read_csv(paths.need(paths.intermediate("fig7_timecourse.csv"))).sort_values("hours").reset_index(drop=True)
# SCALE: the fraction of all protein molecules, in parts per million. Without a measured total protein concentration the mM
# values of the pipeline are on its conventional scale; ratios within a run do not depend on it.
for _k in ("YeaG", "YeaH", "YcgB"):
    tc[f"{_k}_v"], tc[f"{_k}_lo"], tc[f"{_k}_hi"] = tc[f"{_k}_molfrac"] * 1e6, tc[f"{_k}_molfrac_lo95"] * 1e6, tc[f"{_k}_molfrac_hi95"] * 1e6
_YLAB, _YLIM, _TITLE_A = "Fraction of all protein molecules (ppm)", (.25, 2600), "Abundance of YeaG, YeaH and YcgB"
assert len(tc) == 34 and (tc.status == "ok").all() and all((tc[f"{p}_tier"] == "point").all() for p in ("YeaG", "YeaH", "YcgB"))
_early, _late = tc[tc.hours <= 24], tc[tc.hours > 24]
assert len(_early) == 32 and len(_late) == 2
for _ax, _d in ((axA, _early), (axA2, _late)):
    for div in (2.0, 3.0, 6.0):
        _ax.plot(_d.hours, _d.YeaG_v / div, color=MUTED, lw=.7, ls=(0, (3, 2.5)), zorder=5)
    for nm, key in (("yeaG", "YeaG"), ("yeaH", "YeaH"), ("ycgB", "YcgB")):
        c = PROT[nm]
        _ax.fill_between(_d.hours, _d[f"{key}_lo"], _d[f"{key}_hi"], color=c, alpha=.13, lw=0, zorder=2)
        _ax.plot(_d.hours, _d[f"{key}_v"], color=c, lw=1.4, zorder=4, label=key)
        _ax.scatter(_d.hours, _d[f"{key}_v"], s=7, color=c, lw=0, zorder=6)
for div, lab in ((2.0, "6 : 3"), (3.0, "6 : 2"), (6.0, "6 : 1")):
    axA2.text(51.9, _late.YeaG_v.values[-1] / div, lab, fontsize=6.2, color=MUTED, va="center", ha="left", clip_on=False)
axA.axvline(6.25, color=FAINT, lw=.8, ls=(0, (2, 2)), zorder=1)
axA.set_yscale("log"); axA.set_ylim(*_YLIM); axA.set_xlim(2.3, 24.7); axA2.set_xlim(42.9, 52.3)
axA.set_xticks([3, 6, 9, 12, 15, 18, 21, 24]); axA2.set_xticks([44.25, 51]); axA2.set_xticklabels(["44.25", "51"])
axA.set_ylabel(_YLAB, fontsize=7.2)
# the three names, each in the colour of its protein (as the names above panel B), in the empty lower right corner
for _i, (nm, key) in enumerate((("yeaG", "YeaG"), ("yeaH", "YeaH"), ("ycgB", "YcgB"))):
    axA.text(.985, .185 - .066 * _i, key, transform=axA.transAxes, fontsize=6.8, color=PROT[nm], fontweight="bold", ha="right", va="center")
tidy(axA); tidy(axA2); axA2.spines["left"].set_visible(False); axA2.tick_params(left=False, labelleft=False, which="both")
_bk = dict(marker=[(-1, -1.6), (1, 1.6)], markersize=5.5, ls="none", color=MUTED, mec=MUTED, mew=.8, clip_on=False)
axA.plot([1], [0], transform=axA.transAxes, **_bk); axA2.plot([0], [0], transform=axA2.transAxes, **_bk)
_pa, _pa2 = axA.get_position(), axA2.get_position()
_txA = fig.text((_pa.x0 + _pa2.x1) / 2, _pa.y0 - .0215, "Time (h)", fontsize=7.2, ha="center", va="top", color=INK)
title(axA, "A", _TITLE_A)

axBt = fig.add_subplot(row0[1]); axBt.axis("off")          # carries the title and the colour key across the three renders
_bbB = axBt.get_position()
assert abs(_bbB.width * FIG_W - _B_w) < 1e-6 and _B_h <= _bbB.height * CANVAS_H * (1 / 1.09) + 1e-6, (_bbB.width * FIG_W, _B_w, _B_h, _bbB.height * CANVAS_H)
axB = fig.add_axes([_bbB.x0, _bbB.y0, _B_w / FIG_W, _B_h / CANVAS_H])       # the canvas, at the bottom of the row, at the pixels per inch computed above
axB.imshow(_canvas); axB.set_xlim(0, _Wc); axB.set_ylim(_hb, 0); axB.axis("off")
_pos = axB.get_position()
assert abs(_Wc / (_pos.width * FIG_W) / _ppi - 1) < 1e-6 and abs(_hb / (_pos.height * CANVAS_H) / _ppi - 1) < 1e-6, "panel B is not at the magnification computed above"
print(f"panel B: {_ppi:.1f} render pixels per inch = {_apx * _ppi:.1f} A per inch; canvas {_B_w:.2f} x {_B_h:.2f} in; panel A {_A_w:.2f} in wide")
for _k in _KEYS:
    axB.text(_xo[_k] + (_XB[_k][1] - _XB[_k][0]) / 2, _hb * 1.03, _CAPS[_k], fontsize=7.0, color=MUTED, ha="center", va="top", linespacing=1.3)
# The MIDAS of YeaH and the metal site of YcgB are green spheres in the render; they are named here.
_yel = (_imB["pred"][..., 1] > .55) & (_imB["pred"][..., 0] < .45) & (_imB["pred"][..., 2] < .5)
for _nm, _lab, _dx, _dy, _ha in (("midas", "MIDAS\n(YeaH)", 330, -330, "center"), ("ycgb_site", "metal site\n(YcgB)", -150, -330, "center")):
    _px, _py = _jb[f"{_nm}_pixel"]
    _yy, _xx = np.nonzero(_yel[int(_py) - 40:int(_py) + 40, int(_px) - 40:int(_px) + 40])
    print(f"panel B, {_nm}: {len(_xx)} green pixels within 40 px of the projected site")
    assert len(_xx) > 30, (_nm, "site not visible from this side")
    _cx, _cy = _xo["pred"] + _px - _XB["pred"][0], _py - _Y0
    axB.annotate(_lab, xy=(_cx, _cy), xytext=(_cx + _dx, _cy + _dy), fontsize=6.4, color=INK,
                 ha=_ha, va="bottom", linespacing=1.15, annotation_clip=False,
                 arrowprops=dict(arrowstyle="-", lw=.7, color=INK, shrinkA=1, shrinkB=1))
# the MIDAS of NorD in the solved complex (D463 and S465 of its DxSxS motif), named like the two sites of the prediction
_px, _py = _jm["nord_midas_pixel"]
_yelM = (_imB["exp"][..., 1] > .55) & (_imB["exp"][..., 0] < .45) & (_imB["exp"][..., 2] < .5)
_nyel = int(_yelM[int(_py) - 40:int(_py) + 40, int(_px) - 40:int(_px) + 40].sum())
print(f"panel B, MIDAS of NorD: {_nyel} green pixels within 40 px of the projected site"); assert _nyel > 30, "site not visible from this side"
_cx, _cy = _xo["exp"] + _px - _XB["exp"][0], _py - _Y0
axB.annotate("MIDAS\n(NorD)", xy=(_cx, _cy), xytext=(_cx + NORD_DX, _cy + NORD_DY), fontsize=6.4, color=INK, ha="center", va="bottom", linespacing=1.15,
             annotation_clip=False, arrowprops=dict(arrowstyle="-", lw=.7, color=INK, shrinkA=1, shrinkB=1))
# one magnification for the three (one view, one zoom, one canvas): one 50 A scale bar
_x0 = 54; _y0 = _hb * .97
assert not (_canvas[int(_y0 - _hb * .075):, :int(_x0 + 50 / _apx + 20)].min(axis=2) < .97).any(), "the scale bar would lie on a structure"
axB.plot([_x0, _x0 + 50 / _apx], [_y0, _y0], color=INK, lw=1.6, solid_capstyle="butt", clip_on=False)
axB.text(_x0 + 25 / _apx, _y0 - _hb * .02, "50 Å", fontsize=6.2, color=INK, ha="center", va="bottom")
title(axBt, "B", "Two solved rings and the predicted module")
for _x, nm, col in ((0.0, "TpkB, NorQ, YeaG", PROT["yeaG"]), (1.32, "NorD, YeaH", PROT["yeaH"]), (2.28, "YcgB", PROT["ycgB"])):
    axBt.text(_x / _B_w, .995, nm, transform=axBt.transAxes, fontsize=6.8, color=col, fontweight="bold", va="top", ha="left")

# ---------------- row 2: C metal site, D regulation and proposed action ----------------
# The size and the height of the metal-site axes are those of the render in the right cell of a 1.62 : 1 split of the second
# grid row, anchored at the top of the cell (measured on a scratch figure). The axes stand at the left margin of the figure,
# a whole number of pixels to the left of that cell.
_imC = mpimg.imread(SITE_RENDER)
_fs = plt.figure(figsize=(FIG_W, CANVAS_H))
_cell = GridSpec(4, 1, figure=_fs, **ROWS)[1].subgridspec(1, 2, width_ratios=[1.62, 1.0], wspace=.12)[1]
_axs = _fs.add_subplot(_cell); _axs.imshow(_imC); _axs.axis("off"); _axs.set_anchor("N"); _axs.apply_aspect()
_site = _axs.get_position()
plt.close(_fs)
_shift = int(round((_site.x0 - ROWS["left"]) * FIG_W * DPI))
_xC, _wC, _hC = _site.x0 * FIG_W - _shift / DPI, _site.width * FIG_W, _site.height * CANVAS_H
axC = fig.add_axes([_xC / FIG_W, _site.y0, _site.width, _site.height])
axC.imshow(_imC); axC.axis("off"); axC.set_anchor("N")
title(axC, "C", "Modeled metal site of YcgB")
axC.text(.02, .125, "E95/H122/H127/E283   on   E74/H101/H105/E256", transform=axC.transAxes, fontsize=5.6, color=MUTED, va="bottom", ha="left")
for _i, (nm, col) in enumerate((("$\\it{E. coli}$ YcgB", PROT["ycgB"]), ("$\\it{T. thermophilus}$ Q5SK11", MUTED))):
    axC.text(.02, .075 - _i * .06, nm, transform=axC.transAxes, fontsize=5.8, color=col, va="bottom", ha="left")
axC.apply_aspect(); _pC = axC.get_position()
assert abs(_pC.width * FIG_W - _wC) < 1e-9 and abs(_pC.height * CANVAS_H - _hC) < 1e-9 and abs(_pC.y1 - _site.y1) < 1e-12, "the metal-site render is not at the size and height computed above"

# Panel D: from the render to the right margin, as high as the render; the scheme is drawn at 0.01 in per unit.
_xD = _xC + _wC + GAP_CD; _wD = ROWS["right"] * FIG_W - _xD
axD = fig.add_axes([_xD / FIG_W, _site.y0, _wD / FIG_W, _site.height])
model_panels.draw_scheme(axD, _wD * 100, _hC * 100)
title(axD, "D", "Regulation and proposed action of the module")
axD.apply_aspect(); _pD = axD.get_position()
assert abs(_pD.width * FIG_W - _wD) < 1e-6 and abs(_pD.height * CANVAS_H - _hC) < 1e-6, "the scheme is not at 0.01 in per unit"

# ---------------- the figure: the upper FIG_H inches of the canvas ----------------
fig.savefig(paths.figure("Figure_7.pdf"), dpi=300, bbox_inches=Bbox.from_extents(0, CUT_PX / DPI, FIG_W, CANVAS_H))
_buf = io.BytesIO(); fig.savefig(_buf, format="png", dpi=DPI); _full = Image.open(_buf)                       # the whole canvas
_arr = np.asarray(_full); _keep = _arr.shape[0] - CUT_PX
assert _arr.shape[:2] == (int(CANVAS_H * DPI), int(round(FIG_W * DPI))), _arr.shape
assert (_arr[_keep - 8:] == 255).all(), "the part of the canvas that is not written is not empty"
_full.crop((0, 0, _arr.shape[1], _keep)).save(paths.figure("Figure_7.png"), dpi=(DPI, DPI))
print(f"wrote {paths.figure('Figure_7')}.png / .pdf: {FIG_W} x {FIG_H:.2f} in ({_arr.shape[1]} x {_keep} pixels); "
      f"panel C {_wC:.2f} x {_hC:.2f} in; panel D {_wD:.2f} x {_hC:.2f} in")
