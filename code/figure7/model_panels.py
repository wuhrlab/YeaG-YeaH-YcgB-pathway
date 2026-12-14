"""The model panel of Figure 7 (D, regulation and proposed action of the module), drawn as one vector scheme.

draw_scheme(ax, W, H) draws into the axes supplied by the figure script, sets its own limits (equal aspect) and turns the
axis frame off. Nothing is data; every element is illustration.

Coordinates: 1 unit = 0.01 inch, x to the right, y downwards, origin at the top left of the axes. The axes must be W x H
units of 0.01 inch in size (plot_figure7.py makes it so); then text and boxes have the proportions designed here.

Regulation, top row, left to right: nitrogen exhaustion -> NtrC-sigma54 -> yeaG yeaH (Zimmer et al. 2000); RpoS -> ycgB and
RpoS -> yeaG yeaH (Weber et al. 2005); RpoS -> the small RNA SdsR, which represses translation of yeaG (McQuail et al.
2024). Numbers in the box of the induced proteins: maxima of the three proteins over the pre-onset baseline (3-5.75 h) in
the time course, YeaG 16.1, YeaH 10.4, YcgB 17.9 (the values that panel C of Figure 4 plots; code/figure4 prints them).
Proposed action, below: the induced proteins form the module (six YeaG in a ring, YeaH on its axis, YcgB beside YeaH),
which takes folded metabolic enzymes; the canonical proteases, a column at the right read top to bottom, take fast
regulatory proteins; both release amino acids for new protein synthesis.
"""
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Wedge, Circle

INK, EDGE = "#1a1a1a", "#6b6b6b"
GOLD, BLUE, RED, PURPLE = "#eda100", "#2a78d6", "#c1272d", "#6a3d9a"
FS = 7.4
ROUND = 7                       # corner radius of the boxes: 0.07 in
RING = 48 / 92                  # scale of the module drawing: its coordinates give the ring a radius of 92, drawn as 0.48 in
FRAME_W, FRAME_H = 144, 132     # the outline of the assembled module
LW_ARROW, LW_BOX, LW_BAR = 1.3, 1.1, 2.0
G = 2.0                         # white between an arrow head and the box it points to
INSET = 3.0                     # white between the outermost boxes and the edge of the axes, so that no outline is cut

# the labels, by element
TEXT = {"trigger": "nitrogen exhausted\ngrowth arrests", "ntrc": "NtrC–σ$^{54}$", "rpos": "RpoS",
        "induced": "YeaG 16×   YeaH 10×   YcgB 18×\ninduced within ~1 h of arrest", "sdsr": "small RNA SdsR",
        "folded": "folded metabolic\nenzymes", "ratio": "6 YeaG : 1 YeaH : 1 YcgB", "aa": "amino acids",
        "synth": "new protein synthesis", "fast": "fast regulatory\nproteins", "clpp": "ClpP · Lon · HslV"}
STYLE = {"trigger": dict(fc="#f0f0f0"), "ntrc": {}, "rpos": {}, "induced": dict(fc="#fafafa"), "sdsr": {},
         "folded": dict(fc="#fdf0d9", ec=GOLD), "aa": dict(fc="#fafafa"), "synth": dict(fc="#f0f0f0"),
         "fast": dict(fc="#efe8f5", ec=PURPLE), "clpp": dict(fc=PURPLE, ec=PURPLE, tc="white")}
GENES = (("yeaG", GOLD), ("yeaH", BLUE), ("ycgB", RED))
# the boxes (name -> x0, y0, x1, y1), before the inset
LAYOUT = dict(trigger=(0, 20, 116, 58), ntrc=(142, 8, 208, 34), rpos=(142, 44, 208, 70),
              yeaG=(234, 8, 281, 34), yeaH=(283, 8, 330, 34), ycgB=(234, 44, 330, 70), sdsr=(234, 82, 330, 108),
              induced=(356, 20, 544, 58), module=(398, 100, 398 + FRAME_W, 100 + FRAME_H),
              folded=(0, 147, 116, 185), fast=(604, 0, 696, 38), clpp=(600, 64, 700, 90),
              aa=(611, 153, 689, 179), synth=(585, 206, 715, 232))


def _box(ax, x0, y0, x1, y1, text="", fc="white", ec=EDGE, tc=INK, fs=FS, lw=LW_BOX):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle=f"round,pad=0,rounding_size={ROUND}", fc=fc, ec=ec, lw=lw, zorder=2))
    if text:
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, text, ha="center", va="center", fontsize=fs, color=tc, zorder=3, linespacing=1.25)


def _arrow(ax, p0, p1, color=EDGE):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=8, lw=LW_ARROW, color=color, zorder=4, shrinkA=0, shrinkB=0))


def _elbow(ax, pts, color=EDGE):
    """A connector with right angles: lines through pts, an arrow head on the last stretch."""
    xs, ys = zip(*pts[:-1])
    if len(xs) > 1:
        ax.plot(xs, ys, color=color, lw=LW_ARROW, zorder=4, solid_capstyle="butt", solid_joinstyle="miter")
    _arrow(ax, pts[-2], pts[-1], color=color)


def _blunt(ax, pts, bar):
    """A blunt-ended (repressing) connector: lines through pts; the bar is drawn through the last point, across the last stretch."""
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=EDGE, lw=LW_ARROW, zorder=4, solid_capstyle="butt", solid_joinstyle="miter")
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    if xa == xb: ax.plot([xb - bar / 2, xb + bar / 2], [yb, yb], color=EDGE, lw=LW_BAR, zorder=4, solid_capstyle="butt")
    else: ax.plot([xb, xb], [yb - bar / 2, yb + bar / 2], color=EDGE, lw=LW_BAR, zorder=4, solid_capstyle="butt")


def _module(ax, x0, y0):
    """The assembled module: six YeaG in a ring, YeaH on the axis, YcgB beside it, one outline, the ratio above."""
    f = RING
    ax.add_patch(FancyBboxPatch((x0, y0), FRAME_W, FRAME_H, boxstyle=f"round,pad=0,rounding_size={ROUND}", fc="white", ec=EDGE, lw=1.0, zorder=1))
    ax.text(x0 + FRAME_W / 2, y0 + 20 * f, TEXT["ratio"], ha="center", va="center", fontsize=FS - 0.4, color=INK)
    cx, cy = x0 + 130 * f, y0 + 146 * f                     # centre of the ring
    for k in range(6):
        ax.add_patch(Wedge((cx, cy), 92 * f, 60 * k + 5, 60 * k + 55, width=37 * f, fc=GOLD, ec="none", zorder=3))
    ax.text(cx, cy + 74 * f, "YeaG", ha="center", va="center", fontsize=FS - 1.2, color="white", zorder=4)
    ax.add_patch(Circle((cx, cy), 37 * f, fc=BLUE, ec="white", lw=0.8, zorder=5)); ax.text(cx, cy, "YeaH", ha="center", va="center", fontsize=FS - 1.0, color="white", zorder=6)
    ax.add_patch(Circle((cx + 66 * f, cy - 36 * f), 40 * f, fc=RED, ec="white", lw=0.8, zorder=7)); ax.text(cx + 66 * f, cy - 36 * f, "YcgB", ha="center", va="center", fontsize=FS - 1.0, color="white", zorder=8)
    assert cy + 92 * f < y0 + FRAME_H - 4 and cx + (66 + 40) * f < x0 + FRAME_W - 8 and cx - 92 * f > x0 + 8, "the ring does not fit its outline"


def _boxes(ax, P):
    """Every box at the places of P (name -> x0, y0, x1, y1), the three genes and the module."""
    for k, st in STYLE.items():
        _box(ax, *P[k], TEXT[k], **st)
    for k, col in GENES:
        x0, y0, x1, y1 = P[k]
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=col, ec="none", zorder=2))
        ax.text((x0 + x1) / 2, (y0 + y1) / 2, k, ha="center", va="center", fontsize=FS, color="white", style="italic", zorder=3)
    _module(ax, *P["module"][:2])


def _mid(b, side, t=.5, d=0.0):
    """A point on a side of the box b = (x0, y0, x1, y1): l, r, t or b; t = fraction along the side; d = distance outside the box."""
    x0, y0, x1, y1 = b
    return {"l": (x0 - d, y0 + t * (y1 - y0)), "r": (x1 + d, y0 + t * (y1 - y0)), "t": (x0 + t * (x1 - x0), y0 - d), "b": (x0 + t * (x1 - x0), y1 + d)}[side]


def draw_scheme(ax, W, H):
    """Regulation and proposed action of the module, in axes of W x H hundredths of an inch. Returns the boxes."""
    P = {k: (x0 + INSET, y0 + INSET, x1 + INSET, y1 + INSET) for k, (x0, y0, x1, y1) in LAYOUT.items()}
    assert max(b[2] for b in P.values()) <= W - INSET + 1e-6 and max(b[3] for b in P.values()) <= H - INSET + 1e-6, (W, H, "the scheme does not fit the axes")
    _boxes(ax, P)
    yeaGH = (P["yeaG"][0], P["yeaG"][1], P["yeaH"][2], P["yeaH"][3])
    # regulation, left to right
    _arrow(ax, _mid(P["trigger"], "r", .40), _mid(P["ntrc"], "l", .5, G))
    _arrow(ax, _mid(P["trigger"], "r", .60), _mid(P["rpos"], "l", .5, G))
    _arrow(ax, _mid(P["ntrc"], "r"), _mid(yeaGH, "l", .5, G))                    # NtrC-sigma54 -> yeaG yeaH
    _arrow(ax, _mid(P["rpos"], "r"), _mid(P["ycgB"], "l", .5, G))                # RpoS -> ycgB
    _arrow(ax, _mid(P["rpos"], "r", .27), _mid(yeaGH, "l", .77, G))              # RpoS -> yeaG yeaH
    _arrow(ax, _mid(yeaGH, "r", .55, 2), _mid(P["induced"], "l", .36, G))
    _arrow(ax, _mid(P["ycgB"], "r", .5, 2), _mid(P["induced"], "l", .66, G))
    # the small RNA: made under RpoS, lowers the three proteins
    xr, ys = _mid(P["rpos"], "b")[0], _mid(P["sdsr"], "l")[1]
    _elbow(ax, [_mid(P["rpos"], "b"), (xr, ys), _mid(P["sdsr"], "l", .5, G)])
    xb = P["induced"][0] + 20
    _blunt(ax, [_mid(P["sdsr"], "r"), (xb, ys), (xb, P["induced"][3] + 4)], bar=22)
    # the induced proteins are the module
    xl = P["module"][0] + FRAME_W / 2
    _arrow(ax, (xl, P["induced"][3]), (xl, P["module"][1] - G))
    # substrates of the module, and its products
    ym = _mid(P["folded"], "r")[1]
    _arrow(ax, _mid(P["folded"], "r"), (P["module"][0] - G, ym), color=GOLD)
    _arrow(ax, (P["module"][2], ym), _mid(P["aa"], "l", .5, G))
    _arrow(ax, _mid(P["aa"], "b"), _mid(P["synth"], "t", .5, G))
    # the canonical proteases
    _arrow(ax, _mid(P["fast"], "b"), _mid(P["clpp"], "t", .5, G), color=PURPLE)
    _arrow(ax, _mid(P["clpp"], "b"), _mid(P["aa"], "t", .5, G))
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.set_aspect("equal", adjustable="box", anchor="NW"); ax.axis("off")
    return P
