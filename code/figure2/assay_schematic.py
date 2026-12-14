"""The endogenous beta-galactosidase assay as a vector schematic (panel A of Figure 2).

Protocol as in the Methods: cultures run out of the limiting ammonium, IPTG is added when growth stops, samples are taken
over time, cells are permeabilized, LacZ turns ONPG into yellow o-nitrophenol, absorbance is read.
draw_stacked(ax) draws the two-row form used in the figure into one axes (62.5 x 33 coordinate box, equal aspect);
draw(ax) draws the same elements in one row (100 x 24.8 box). The reaction is drawn as skeletal formulae from
assets/figure2/onpg_structures.json (2D coordinates in bond lengths, laid out with RDKit from the PubChem SMILES of ONPG,
beta-D-galactopyranose and 2-nitrophenol). Nothing is data, every element is illustration.
Imported by plot_figure2.py.
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Circle, FancyArrowPatch, Rectangle, Ellipse
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"
GOLD, BLUE, YELLOW, MEDIUM, GLASS = "#eda100", "#2a78d6", "#f7dc4a", "#f3ead2", "#c9c8c3"


def _arrow(ax, x0, x1, y, label=None, fs=6.0, dy=1.0, color=MUTED):
    ax.add_patch(FancyArrowPatch((x0, y), (x1, y), arrowstyle="-|>", mutation_scale=7, lw=.9, color=color, shrinkA=0, shrinkB=0, zorder=3))
    if label: ax.text((x0 + x1) / 2, y + dy, label, ha="center", va="bottom", fontsize=fs, color=MUTED)


def _tube(ax, x, y, w=2.6, h=6.2, fill=None, level=.55, cap=True):
    """a microcentrifuge tube: straight walls, conical bottom; liquid to `level` of the height"""
    body = np.array([[x - w / 2, y + h], [x - w / 2, y + h * .38], [x, y], [x + w / 2, y + h * .38], [x + w / 2, y + h]])
    if fill:
        top = y + h * level; lw_ = w / 2 if level >= .38 else (w / 2) * level / .38
        liq = [[x - lw_, top]] + ([[x - w / 2, y + h * .38]] if level >= .38 else []) + [[x, y]] + ([[x + w / 2, y + h * .38]] if level >= .38 else []) + [[x + lw_, top]]
        ax.add_patch(Polygon(liq, closed=True, fc=fill, ec="none", zorder=2))
    ax.add_patch(Polygon(body, closed=False, fc="none", ec=MUTED, lw=.9, zorder=3))
    if cap: ax.plot([x - w / 2 - .25, x + w / 2 + .25], [y + h, y + h], color=MUTED, lw=1.4, solid_capstyle="round", zorder=3)


def _molecule(ax, mol, x0, y0, s=1.15, fs=1.0, lw=.85, color=INK, bg="white"):
    """skeletal formula from assets/figure2/onpg_structures.json (coordinates in bond lengths); (x0, y0) = centre of the drawing; returns its half-width and half-height"""
    A = {a["i"]: a for a in mol["atoms"]}; xs = np.array([a["x"] for a in A.values()]); ys = np.array([a["y"] for a in A.values()]); cx, cy = (xs.min() + xs.max()) / 2, (ys.min() + ys.max()) / 2
    P = {i: np.array([x0 + s * (a["x"] - cx), y0 + s * (a["y"] - cy)]) for i, a in A.items()}
    nb = {i: [] for i in A}
    for b in mol["bonds"]: nb[b["a"]].append(b["b"]); nb[b["b"]].append(b["a"])
    arom = [i for i, a in A.items() if a["ring"] and a["el"] == "C" and all(A[j]["el"] != "O" or not A[j]["ring"] for j in nb[i]) and sum(A[j]["ring"] for j in nb[i]) == 2 and any(bb["order"] == 2 for bb in mol["bonds"] if i in (bb["a"], bb["b"]))]
    rc = np.mean([P[i] for i in arom], axis=0) if arom else None
    for b in mol["bonds"]:
        p, q = P[b["a"]], P[b["b"]]; d = q - p; n = np.array([-d[1], d[0]]) / np.hypot(*d)
        if b["dir"] == "BEGINWEDGE": ax.add_patch(Polygon([p, q + n * .13 * s, q - n * .13 * s], closed=True, fc=color, ec=color, lw=.3, zorder=3))
        elif b["dir"] == "BEGINDASH":
            for f in np.linspace(.18, 1.0, 6): c_ = p + d * f; w_ = .13 * s * f; ax.plot([c_[0] - n[0] * w_, c_[0] + n[0] * w_], [c_[1] - n[1] * w_, c_[1] + n[1] * w_], color=color, lw=.7, zorder=3, solid_capstyle="butt")
        else:
            ax.plot([p[0], q[0]], [p[1], q[1]], color=color, lw=lw, zorder=3, solid_capstyle="round")
            if b["order"] == 2:
                side = n if (rc is None or np.dot(rc - (p + q) / 2, n) > 0) else -n; p2, q2 = p + d * .14 + side * .17 * s, q - d * .14 + side * .17 * s
                ax.plot([p2[0], q2[0]], [p2[1], q2[1]], color=color, lw=lw, zorder=3, solid_capstyle="round")
    for i, a in A.items():
        if a["el"] == "C": continue
        v = np.mean([P[j] for j in nb[i]], axis=0) - P[i]; left = v[0] > .25 * s; right = v[0] < -.25 * s        # where the rest of the molecule is
        if a["el"] == "N": txt, ha, dx = ("O$_2$N", "right", .30) if left else ("NO$_2$", "left", -.30)
        elif a["h"] == 0: txt, ha, dx = "O", "center", 0
        elif left: txt, ha, dx = "HO", "right", .30
        elif right: txt, ha, dx = "OH", "left", -.30
        else: txt, ha, dx = "OH", "left", -.30
        ax.text(P[i][0] + dx * s, P[i][1], txt, ha=ha, va="center_baseline", fontsize=5.4 * fs, color=color, zorder=4, bbox=dict(fc=bg, ec="none", pad=.5))
    return s * (xs.max() - xs.min()) / 2, s * (ys.max() - ys.min()) / 2


def draw(ax, fs=1.0):
    ax.set_xlim(0, 100); ax.set_ylim(0, 24.8); ax.set_aspect("equal"); ax.axis("off")
    # ---- the reaction read out in step 4, drawn above it: ONPG -> galactose + o-nitrophenol
    M = json.load(open(paths.asset("figure2", "onpg_structures.json"))); yr = 20.8; HL = "#fbec9b"
    ax.add_patch(FancyBboxPatch((87.4, yr - 2.9), 9.2, 5.9, boxstyle="round,pad=0,rounding_size=.8", fc=HL, ec="none", zorder=0))
    _molecule(ax, M["ONPG"], 59.5, yr, fs=fs); _molecule(ax, M["galactose"], 78.5, yr, fs=fs); _molecule(ax, M["o-nitrophenol"], 92.0, yr, fs=fs, bg=HL)
    _arrow(ax, 67.6, 72.4, yr, None); ax.text(70.0, yr + .7, "LacZ", ha="center", va="bottom", fontsize=6.0 * fs, color=BLUE, fontweight="bold"); ax.text(70.0, yr - .7, "H$_2$O", ha="center", va="top", fontsize=5.4 * fs, color=MUTED)
    ax.text(85.2, yr, "+", ha="center", va="center", fontsize=7.5 * fs, color=MUTED)
    for x_, t_ in [(59.5, "ONPG, colorless"), (78.5, "galactose"), (92.0, "$o$-nitrophenol, yellow")]: ax.text(x_, yr - 3.5, t_, ha="center", va="top", fontsize=5.6 * fs, color=MUTED)
    cap = dict(ha="center", va="top", fontsize=6.4 * fs, color=INK); sub = dict(ha="center", va="top", fontsize=5.6 * fs, color=MUTED)
    # 1 ---- growth until the limiting ammonium is gone, then IPTG
    x0, y0, w, h = 2.5, 4.6, 13.0, 8.4
    ax.plot([x0, x0, x0 + w], [y0 + h, y0, y0], color=MUTED, lw=.9)
    t = np.linspace(0, 1, 120); g = 1 / (1 + np.exp(-(t - .34) * 16)); od = np.minimum(g, g[62]) / g[62]
    ax.plot(x0 + .4 + t * (w - .8), y0 + .5 + od * (h - 2.6), color=INK, lw=1.3)
    xi = x0 + .4 + .66 * (w - .8); yi = y0 + .5 + (h - 2.6)
    ax.add_patch(FancyArrowPatch((xi, yi + 2.6), (xi, yi + .25), arrowstyle="-|>", mutation_scale=7, lw=.9, color=BLUE, zorder=4))
    ax.text(xi, yi + 2.75, "+ IPTG", ha="center", va="bottom", fontsize=6.2 * fs, color=BLUE, fontweight="bold")
    ax.text(x0 - .6, y0 + h / 2, "OD$_{600}$", rotation=90, ha="right", va="center", fontsize=5.6 * fs, color=MUTED); ax.text(x0 + w / 2, y0 - .35, "time", ha="center", va="top", fontsize=5.6 * fs, color=MUTED)
    ax.text(x0 + w / 2, 2.6, "growth stops when the", **cap); ax.text(x0 + w / 2, 1.35, "limiting NH$_4$Cl is used up", **cap)
    _arrow(ax, 17.3, 21.3, 8.6)
    # 2 ---- the starved cell: old protein -> amino acids -> new LacZ
    cx, cy, cw, ch = 34.5, 8.9, 24.0, 7.6
    ax.add_patch(FancyBboxPatch((cx - cw / 2, cy - ch / 2), cw, ch, boxstyle=f"round,pad=0,rounding_size={ch / 2}", fc="#fbfaf6", ec=MUTED, lw=1.0, zorder=1))
    lab = dict(ha="center", va="center", fontsize=5.3 * fs)
    for dx, dy in [(-9.3, 1.3), (-7.6, .2), (-9.0, -.6)]: ax.add_patch(Ellipse((cx + dx, cy + .4 + dy), 1.7, 1.25, fc=GLASS, ec=MUTED, lw=.6, zorder=2))
    ax.text(cx - 8.3, cy - 2.35, "old protein", color=MUTED, **lab)
    ax.add_patch(FancyArrowPatch((cx - 5.6, cy + .4), (cx - 2.6, cy + .4), arrowstyle="-|>", mutation_scale=6, lw=1.0, color=GOLD, zorder=3)); ax.text(cx - 4.1, cy + 1.75, "turnover", color=GOLD, fontweight="bold", **lab)
    for dx, dy in [(-.9, .9), (.1, 1.2), (.9, .6), (-.6, -.1), (.4, .1), (1.0, -.5), (-1.0, -.9), (0.0, -.8), (.6, -1.2)]: ax.add_patch(Circle((cx + dx, cy + .4 + dy * .9), .2, fc=MUTED, ec="none", zorder=2))
    ax.text(cx, cy - 2.35, "amino acids", color=MUTED, **lab)
    ax.add_patch(FancyArrowPatch((cx + 2.6, cy + .4), (cx + 5.6, cy + .4), arrowstyle="-|>", mutation_scale=6, lw=1.0, color=MUTED, zorder=3)); ax.text(cx + 4.1, cy + 1.75, "synthesis", color=MUTED, **lab)
    for dx, dy in [(7.6, .2), (9.3, 1.3), (9.0, -.6)]: ax.add_patch(Ellipse((cx + dx, cy + .4 + dy), 1.7, 1.25, fc=BLUE, ec="none", alpha=.9, zorder=2))
    ax.text(cx + 8.3, cy - 2.35, "new LacZ", color=BLUE, fontweight="bold", **lab)
    ax.text(cx, 2.6, "new protein is made from", **cap); ax.text(cx, 1.35, "amino acids freed by turnover", **cap)
    _arrow(ax, 47.7, 51.7, 8.6)
    # 3 ---- samples over time, permeabilized
    for xx in [55.0, 58.6, 62.2]: _tube(ax, xx, 5.6, fill=MEDIUM, level=.5)
    ax.text(58.6, 13.0, "0 … 6.4 h after IPTG", ha="center", va="bottom", fontsize=5.6 * fs, color=MUTED)
    ax.text(58.6, 2.6, "sample over time,", **cap); ax.text(58.6, 1.35, "permeabilize cells", **cap)
    _arrow(ax, 65.4, 70.2, 8.6, "+ ONPG", fs=6.0 * fs)
    # 4 ---- LacZ turns ONPG yellow
    for xx, a in [(73.6, .25), (77.2, .6), (80.8, 1.0)]:
        _tube(ax, xx, 5.6, fill=None); _tube(ax, xx, 5.6, fill=(0.969, 0.863, 0.290, a), level=.62, cap=False)
    ax.text(77.2, 2.6, "yellow product in", **cap); ax.text(77.2, 1.35, "proportion to LacZ", **cap)
    # 5 ---- absorbance of the yellow product, given in Miller units
    ax.text(77.2, 13.0, "absorbance at 420 nm (Miller units)", ha="center", va="bottom", fontsize=5.6 * fs, color=MUTED)


def draw_stacked(ax, fs=1.0):
    """Two-row form for a narrower slot (62.5 x 33 box, equal aspect).
    Top: the culture and what happens in the starved cell. Bottom: what is done with each sample. Same elements as draw(), minus the
    three yellow tubes, whose place the reaction scheme takes."""
    ax.set_xlim(0, 62.5); ax.set_ylim(0, 33); ax.set_aspect("equal"); ax.axis("off")
    cap = dict(ha="center", va="top", fontsize=6.4 * fs, color=INK); sub = dict(ha="center", va="top", fontsize=5.6 * fs, color=MUTED); lab = dict(ha="center", va="center", fontsize=5.3 * fs)
    # ---- top left: growth until the limiting ammonium is gone, then IPTG
    x0, y0, w, h = 2.5, 21.0, 13.0, 8.4
    ax.plot([x0, x0, x0 + w], [y0 + h, y0, y0], color=MUTED, lw=.9)
    t = np.linspace(0, 1, 120); g = 1 / (1 + np.exp(-(t - .34) * 16)); od = np.minimum(g, g[62]) / g[62]
    ax.plot(x0 + .4 + t * (w - .8), y0 + .5 + od * (h - 2.6), color=INK, lw=1.3)
    xi = x0 + .4 + .66 * (w - .8); yi = y0 + .5 + (h - 2.6)
    ax.add_patch(FancyArrowPatch((xi, yi + 2.6), (xi, yi + .25), arrowstyle="-|>", mutation_scale=7, lw=.9, color=BLUE, zorder=4))
    ax.text(xi, yi + 2.75, "+ IPTG", ha="center", va="bottom", fontsize=6.2 * fs, color=BLUE, fontweight="bold")
    ax.text(x0 - .6, y0 + h / 2, "OD$_{600}$", rotation=90, ha="right", va="center", fontsize=5.6 * fs, color=MUTED); ax.text(x0 + w / 2, y0 - .35, "time", ha="center", va="top", fontsize=5.6 * fs, color=MUTED)
    ax.text(x0 + w / 2, 19.0, "growth stops when the", **cap); ax.text(x0 + w / 2, 17.75, "limiting NH$_4$Cl is used up", **cap)
    _arrow(ax, 17.6, 24.2, 25.2)
    # ---- top right: the starved cell
    cx, cy, cw, ch = 41.5, 25.2, 31.0, 7.6
    ax.add_patch(FancyBboxPatch((cx - cw / 2, cy - ch / 2), cw, ch, boxstyle=f"round,pad=0,rounding_size={ch / 2}", fc="#fbfaf6", ec=MUTED, lw=1.0, zorder=1))
    for dx, dy in [(-12.0, 1.3), (-10.3, .2), (-11.7, -.6)]: ax.add_patch(Ellipse((cx + dx, cy + .4 + dy), 1.7, 1.25, fc=GLASS, ec=MUTED, lw=.6, zorder=2))
    ax.text(cx - 11.0, cy - 2.35, "old protein", color=MUTED, **lab)
    ax.add_patch(FancyArrowPatch((cx - 7.7, cy + .4), (cx - 3.4, cy + .4), arrowstyle="-|>", mutation_scale=6, lw=1.0, color=GOLD, zorder=3)); ax.text(cx - 5.55, cy + 1.75, "turnover", color=GOLD, fontweight="bold", **lab)
    for dx, dy in [(-.9, .9), (.1, 1.2), (.9, .6), (-.6, -.1), (.4, .1), (1.0, -.5), (-1.0, -.9), (0.0, -.8), (.6, -1.2)]: ax.add_patch(Circle((cx + dx, cy + .4 + dy * .9), .2, fc=MUTED, ec="none", zorder=2))
    ax.text(cx, cy - 2.35, "amino acids", color=MUTED, **lab)
    ax.add_patch(FancyArrowPatch((cx + 3.4, cy + .4), (cx + 7.7, cy + .4), arrowstyle="-|>", mutation_scale=6, lw=1.0, color=MUTED, zorder=3)); ax.text(cx + 5.55, cy + 1.75, "synthesis", color=MUTED, **lab)
    for dx, dy in [(10.3, .2), (12.0, 1.3), (11.7, -.6)]: ax.add_patch(Ellipse((cx + dx, cy + .4 + dy), 1.7, 1.25, fc=BLUE, ec="none", alpha=.9, zorder=2))
    ax.text(cx + 11.0, cy - 2.35, "new LacZ", color=BLUE, fontweight="bold", **lab)
    ax.text(cx, 19.0, "new protein is made from", **cap); ax.text(cx, 17.75, "amino acids freed by turnover", **cap)
    # ---- down from the culture: samples over time
    ax.add_patch(FancyArrowPatch((7.0, 16.2), (7.0, 12.0), arrowstyle="-|>", mutation_scale=7, lw=.9, color=MUTED, zorder=3))
    ax.text(8.0, 14.1, "0 … 6.4 h after IPTG", ha="left", va="center", fontsize=5.6 * fs, color=MUTED)
    for xx in [3.4, 7.0, 10.6]: _tube(ax, xx, 4.9, fill=MEDIUM, level=.5)
    ax.text(7.0, 3.6, "sample over time,", **cap); ax.text(7.0, 2.35, "permeabilize cells", **cap)
    # ---- the reaction in each sample
    M = json.load(open(paths.asset("figure2", "onpg_structures.json"))); yr = 8.3; HL = "#fbec9b"; sc = 1.08
    _arrow(ax, 13.0, 17.4, yr, "+ ONPG", fs=6.0 * fs)
    ax.add_patch(FancyBboxPatch((42.0, yr - 2.8), 7.4, 5.7, boxstyle="round,pad=0,rounding_size=.8", fc=HL, ec="none", zorder=0))
    _molecule(ax, M["ONPG"], 23.2, yr, s=sc, fs=fs); _molecule(ax, M["galactose"], 36.3, yr, s=sc, fs=fs); _molecule(ax, M["o-nitrophenol"], 45.7, yr, s=sc, fs=fs, bg=HL)
    _arrow(ax, 28.3, 32.3, yr, None); ax.text(30.3, yr + .7, "LacZ", ha="center", va="bottom", fontsize=6.0 * fs, color=BLUE, fontweight="bold"); ax.text(30.3, yr - .7, "H$_2$O", ha="center", va="top", fontsize=5.4 * fs, color=MUTED)
    ax.text(40.9, yr, "+", ha="center", va="center", fontsize=7.5 * fs, color=MUTED)
    for x_, t_ in [(23.2, "ONPG, colorless"), (36.3, "galactose"), (45.7, "$o$-nitrophenol, yellow")]: ax.text(x_, yr - 3.4, t_, ha="center", va="top", fontsize=5.6 * fs, color=MUTED)
    # ---- readout: the absorbance of the yellow product, given in Miller units
    ax.text(45.7, yr + 3.2, "absorbance at 420 nm (Miller units)", ha="center", va="bottom", fontsize=5.6 * fs, color=MUTED)
