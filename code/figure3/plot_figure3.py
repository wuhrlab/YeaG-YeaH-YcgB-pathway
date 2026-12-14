"""Figure 3. YeaG is required for cytoplasmic protein turnover.

  A  Measuring protein turnover: heavy-isotope labeling, TMTpro multiplexing and TMTproC      (first row, full width)
       step 1  Heavy-isotope labeling   chemostat (feed in, effluent out), feed switched from 14N- to 15N-ammonium; time arrow
                                        with the samples as tubes, one colour per drawn sample
       step 2  TMTpro labeling          each sample gets its own tag, the tagged samples converge into one tube
       step 3  TMTproC                  MS1: overlap of the isotopic envelopes of the samples, M0 boxed ("isolate M0");
                                        MS2: complement reporter ions
       last    decay of pre-existing protein for three half-lives (schematic curves, no data)
     Panel A is a vector drawing made by this script; its values are schematic.
  B  Wild type, two replicates          C  delta-yeaG
  D  yeaG(K116A)                        E  yeaG(K426A)
     Apparent half-lives (h) of one protein per marker; contour = 50 % of the probability mass of a two-dimensional kernel
     density per compartment, dot = density maximum.

Reads   output/intermediate/fig3_halflives_by_strain.tsv   (build_halflife_table.py)
Writes  output/figures/Figure_3.png (300 dpi) and Figure_3.pdf

CHECKS at the end: n, the counts per compartment and the density maxima of the four scatter panels against the expected
values (EXPECTED below); the three decay curves; no two texts overlap; nothing is cut by the edge of the figure.
"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Polygon, Rectangle, PathPatch, FancyArrowPatch
from matplotlib.path import Path

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 8,
                     "axes.linewidth": .8, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED = "#0b0b0b", "#52514e"
MID, LIGHT, LIGHTER = "#9b9a95", "#c9c8c3", "#dcdbd6"              # the greys of the schematic
RAMP = ["#dcdbd6", "#a8a7a3", "#747370", "#3f3f3d", "#0b0b0b"]     # successive samples: light = early, dark = late
CHAN = ["#f2c12e", "#f0871a", "#e05fa8", "#7b3fa6", "#6b4423"]     # the five drawn samples (channels), early to late: gold, orange, pink, purple, brown

# Expected content of the four scatter panels (n, proteins per compartment, density maxima in h); asserted at the end.
EXPECTED = {"B": {"n": 1295, "cytoplasm": 1105, "membrane": 53, "periplasm": 137, "density_maximum_x_y": {"cytoplasm": [5.2, 5.2], "periplasm": [6.12, 6.0], "membrane": [5.8, 5.8]}},
            "C": {"n": 2176, "cytoplasm": 1822, "membrane": 120, "periplasm": 234, "density_maximum_x_y": {"cytoplasm": [5.3, 6.2], "periplasm": [6.1, 6.23], "membrane": [5.9, 6.0]}},
            "D": {"n": 1069, "cytoplasm": 913, "membrane": 27, "periplasm": 129, "density_maximum_x_y": {"cytoplasm": [5.33, 5.88], "periplasm": [6.08, 5.73], "membrane": [5.8, 5.75]}},
            "E": {"n": 1058, "cytoplasm": 911, "membrane": 29, "periplasm": 118, "density_maximum_x_y": {"cytoplasm": [5.3, 6.0], "periplasm": [6.05, 6.23], "membrane": [5.88, 6.03]}}}

# ------------------------------------------------------------------ layout, in inches
W, H = 9.6, 6.6
S = 2.00                                                           # side of a scatter panel
LEFT, GAP_X, BOT = .36, .38, .70                                   # left margin, white space between the scatter panels, their bottom
fig = plt.figure(figsize=(W, H))
def axes_in(x, y, w, h, **kw):
    """Axes from a rectangle in inches (origin: lower left corner of the figure)."""
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
XCOL = [LEFT + i * (S + GAP_X) for i in range(4)]                  # left edges of the four scatter panels

# ------------------------------------------------------------------ A: the workflow schematic, drawn in inches on one overlay
axS = fig.add_axes([0, 0, 1, 1], zorder=0); axS.set_xlim(0, W); axS.set_ylim(0, H); axS.axis("off")
FS, FSH = 6.8, 7.5                                                 # schematic labels; step headings
def txt(x, y, s, **kw):
    kw.setdefault("fontsize", FS); kw.setdefault("color", INK); kw.setdefault("ha", "center"); kw.setdefault("va", "center")
    return axS.text(x, y, s, **kw)
def line(xs, ys, color=INK, lw=1.2, **kw):
    kw.setdefault("solid_capstyle", "round"); kw.setdefault("solid_joinstyle", "round")
    return axS.plot(xs, ys, color=color, lw=lw, **kw)[0]
def arrow(p0, p1, color=INK, lw=1.2, ms=8, z=5):
    return axS.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=color, shrinkA=0, shrinkB=0,
                                         zorder=z, joinstyle="miter", capstyle="butt"))
def tube_path(cx, cy, w, h):
    x0, x1, yt, yb = cx - w / 2, cx + w / 2, cy + h / 2, cy - h / 2
    ys = yb + .40 * h                                              # where the cone begins
    v = [(x0, yt), (x0, ys), (cx - .20 * w, yb + .07 * h), (cx, yb - .05 * h), (cx + .20 * w, yb + .07 * h), (x1, ys), (x1, yt), (x0, yt)]
    c = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
    return Path(v, c)
def tube(cx, cy, w, h, fills, lw=.8):
    """A sample tube; fills = one colour, or several drawn as horizontal bands (top to bottom)."""
    p = tube_path(cx, cy, w, h); fills = [fills] if isinstance(fills, str) else fills
    outline = axS.add_patch(PathPatch(p, facecolor="white", edgecolor="none", zorder=4))
    y1, y0 = cy + h / 2 - .10 * h, cy - h / 2 - .02 * h           # the filling stops below the rim
    for k, f in enumerate(fills):
        r = axS.add_patch(Rectangle((cx - w / 2, y1 - (k + 1) * (y1 - y0) / len(fills)), w, (y1 - y0) / len(fills), facecolor=f,
                                    edgecolor="none", zorder=4.1)); r.set_clip_path(outline)
    axS.add_patch(PathPatch(p, facecolor="none", edgecolor=INK, lw=lw, zorder=4.2, joinstyle="round"))
    line([cx - w / 2 - .022, cx + w / 2 + .022], [cy + h / 2, cy + h / 2], lw=1.5, zorder=4.3, solid_capstyle="butt")   # rim

# panel title and the three step headings
fig.text(LEFT / W, 6.36 / H, "A   Measuring protein turnover: heavy-isotope labeling, TMTpro multiplexing and TMTproC",
         fontsize=9, fontweight="bold", ha="left", va="baseline")
Y_HEAD = 6.07
X_STEP = {"Heavy-isotope labeling": LEFT, "TMTpro labeling": 2.46, "TMTproC": 4.51}
for s, x in X_STEP.items():
    txt(x, Y_HEAD, s, fontsize=FSH, fontweight="bold", ha="left", va="baseline")

# ---- step 1, left: the chemostat and its two feeds
XA, XB, XV = .73, 1.57, 1.15                                       # 14N bottle, 15N bottle, the feed line and vessel centre
BW, BH, BY = .30, .26, 5.44                                        # bottle body: width, height, bottom
for x, fc, ec, lab, col in ((XA, LIGHT, MUTED, "$^{14}$N-ammonium", MUTED), (XB, INK, INK, "$^{15}$N-ammonium", INK)):
    axS.add_patch(FancyBboxPatch((x - BW / 2, BY), BW, BH, boxstyle="round,pad=0,rounding_size=0.04", facecolor=fc, edgecolor=ec, lw=.9, zorder=4))
    axS.add_patch(Rectangle((x - .055, BY + BH), .11, .05, facecolor=fc, edgecolor=ec, lw=.9, zorder=3.9))
    txt(x, BY + BH + .135, lab, color=col)
Y_VALVE = 5.31
line([XA, XA, XV], [BY, Y_VALVE, Y_VALVE], color=LIGHT, lw=1.5, zorder=3)
line([XB, XB, XV], [BY, Y_VALVE, Y_VALVE], color=INK, lw=1.5, zorder=3)
arrow((XA + BW / 2 + .07, BY + .10), (XB - BW / 2 - .07, BY + .10), color=MUTED, lw=1.0, ms=7)
txt(XV, BY + .19, "switch", color=MUTED)
VX0, VX1, VYT, VYB, VR, LEVEL = XV - .36, XV + .36, 5.03, 4.23, .16, 4.76   # vessel: walls, top, bottom, corner radius, liquid level
def vessel(top, closed):
    v = [(VX0, top), (VX0, VYB + VR), (VX0, VYB), (VX0 + VR, VYB), (VX1 - VR, VYB), (VX1, VYB), (VX1, VYB + VR), (VX1, top)]
    c = [Path.MOVETO, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO, Path.CURVE3, Path.CURVE3, Path.LINETO]
    return Path(v + [(VX0, top)], c + [Path.CLOSEPOLY]) if closed else Path(v, c)
axS.add_patch(PathPatch(vessel(LEVEL, True), facecolor=LIGHTER, edgecolor="none", zorder=2))
line([VX0, VX1], [LEVEL, LEVEL], color=MID, lw=.7, zorder=2.1)
axS.add_patch(PathPatch(vessel(VYT, False), facecolor="none", edgecolor=INK, lw=1.2, zorder=3, capstyle="butt", joinstyle="round"))
axS.add_patch(Rectangle((VX0 - .05, VYT), VX1 - VX0 + .10, .045, facecolor=INK, edgecolor=INK, lw=.5, zorder=3.2))        # lid
arrow((XV, Y_VALVE), (XV, LEVEL + .13), lw=1.5, ms=8, z=3.5)                                                         # feed, through the lid
axS.add_patch(Circle((XV, Y_VALVE), .038, facecolor="white", edgecolor=INK, lw=.9, zorder=6))                           # the switch valve
txt(XV + .08, (Y_VALVE + VYT + .045) / 2 - .005, "feed", ha="left")
txt(XV, (LEVEL + VYB) / 2, "chemostat", color=INK)

# ---- step 1, right: the time arrow and the samples, one colour per sample
ROWS = [5.70, 5.20, 4.70, 4.20, 3.70]                              # one row per drawn sample, early at the top
X_TIME, X_TUBE = 2.03, 2.32
arrow((X_TIME, ROWS[0] + .22), (X_TIME, ROWS[-1] - .24), lw=1.2, ms=9)
txt((X_TIME + X_TUBE + .07) / 2, ROWS[-1] - .345, "time after the switch")
Y_SMP = (ROWS[2] + ROWS[3]) / 2
arrow((VX1, LEVEL), (X_TIME - .07, LEVEL), lw=1.5, ms=8, z=3); T_EFF = txt((VX1 + X_TIME - .07) / 2, LEVEL + .085, "effluent")   # the effluent, which is what is sampled
for k, y in enumerate(ROWS):
    line([X_TIME, X_TIME + .05], [y, y], lw=1.0, solid_capstyle="butt")
    tube(X_TUBE, y, .14, .32, CHAN[k])

# ---- step 2: every sample gets its own tag, the tagged samples go into one tube
X_TAG, X_PEP0, X_PEP1, X_MERGE, X_MIX = 2.69, 2.75, 3.03, 3.48, 3.80
Y_MIX = ROWS[2]
for k, y in enumerate(ROWS):
    arrow((X_TUBE + .10, y), (X_TAG - .085, y), color=MUTED, lw=1.0, ms=7)
    line([X_PEP0, X_PEP1], [y, y], color=MUTED, lw=2.4, solid_capstyle="butt", zorder=4)                                 # peptide
    axS.add_patch(Polygon([(X_TAG - .062, y), (X_TAG, y + .062), (X_TAG + .062, y), (X_TAG, y - .062)], closed=True, facecolor=CHAN[k],
                          edgecolor=INK, lw=.8, zorder=5, joinstyle="miter"))                                            # its tag
    xm = (X_PEP1 + .05 + X_MERGE) / 2
    axS.add_patch(PathPatch(Path([(X_PEP1 + .05, y), (xm, y), (xm, Y_MIX), (X_MERGE, Y_MIX)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]),
                            facecolor="none", edgecolor=MUTED, lw=1.0, zorder=3, capstyle="round"))
arrow((X_MERGE - .02, Y_MIX), (X_MIX - .14, Y_MIX), color=MUTED, lw=1.0, ms=7)
txt(X_TAG, ROWS[0] + .155, "tag"); txt((X_PEP0 + X_PEP1) / 2 - .035, ROWS[0] - .125, "peptide")           # names of the two parts, at the first sample
tube(X_MIX, Y_MIX, .24, .56, CHAN, lw=.9)
txt(X_MIX, Y_MIX - .44, "TMTpro,\nsamples combined", linespacing=1.25)

# ---- step 3: MS1 (isolate M0) above, MS2 (complement reporter ions) below
X_SP, W_SP = 4.51, 1.97
ax1 = axes_in(X_SP, 5.00, W_SP, .82); ax2 = axes_in(X_SP, 3.70, W_SP, .74)
for a in (ax1, ax2):
    a.set_xticks([]); a.set_yticks([]); a.set_xlabel("Mass/charge", fontsize=FS, labelpad=2.5); a.set_ylabel("Intensity", fontsize=FS, labelpad=2.5)
    a.patch.set_alpha(0)
rep = [1.0, .70, .47, .30, .17]                                    # pre-existing (14N) peptide left in each sample, early to late
light = np.array([1.0, .62, .27, .09])                             # 14N envelope: M0, M1, M2, M3
CEN, SD = [None, 8.4, 10.4, 11.8, 12.7], [None, 2.3, 2.3, 2.1, 1.9]   # envelope of the peptide made after the switch, per sample
MZ = np.arange(0, 18)
env = np.zeros((len(CHAN), len(MZ)))                               # one isotopic envelope per sample; every sample has the same total
for k in range(len(CHAN)):
    env[k, :4] = rep[k] * light
    if CEN[k] is not None:
        g = np.where(MZ >= 4, np.exp(-.5 * ((MZ - CEN[k]) / SD[k]) ** 2), 0.0)
        env[k] += (1 - rep[k]) * light.sum() * g / g.sum()
bottom = np.zeros(len(MZ))
for k in range(len(CHAN) - 1, -1, -1):                              # stacked per isotopic peak, the latest sample at the bottom
    ax1.bar(MZ, env[k], bottom=bottom, width=.62, facecolor=CHAN[k], edgecolor=INK, linewidth=.3, zorder=3)
    bottom += env[k]
TOP = bottom[0]                                                    # height of the stacked M0 peak
ax1.set_xlim(-1.25, 18.4); ax1.set_ylim(0, TOP * 1.20)
ax1.add_patch(Rectangle((-.62, 0), 1.24, TOP * 1.07, fill=False, edgecolor=INK, lw=.9, ls=(0, (3, 2)), zorder=4, clip_on=False))
ax1.text(.95, TOP * 1.02, "isolate M$_0$", fontsize=FS, ha="left", va="center", color=INK)
ax1.text(2.0, bottom[2] + .22 * TOP, "$^{14}$N", fontsize=FS, ha="left", va="center", color=MUTED)
ax1.text(MZ[4:][bottom[4:].argmax()], bottom[4:].max() + .12 * TOP, "$^{15}$N", fontsize=FS, ha="center", va="center", color=INK)
ax2.bar(range(5), rep, width=.56, color=CHAN, edgecolor=INK, linewidth=.6, zorder=3)
ax2.set_xlim(-5.6, 7.2); ax2.set_ylim(0, 1.52)
ax2.text(.5, .97, "complement reporter ions", transform=ax2.transAxes, fontsize=FS, ha="center", va="top", color=INK)
for a, s in ((ax1, "MS1"), (ax2, "MS2")):
    a.text(1.0, 1.03, s, transform=a.transAxes, fontsize=FS + .2, fontweight="bold", ha="right", va="bottom", color=INK)
x_m0 = X_SP + W_SP * (0 - ax1.get_xlim()[0]) / (ax1.get_xlim()[1] - ax1.get_xlim()[0])                                # M0, in inches
arrow((x_m0, 5.00 - .035), (x_m0, 3.70 + .74 + .03), lw=1.0, ms=7)

# ---- last element of the row: the decay plot
axB = axes_in(XCOL[3], 3.70, S, 2.12)
t = np.linspace(0, 24, 400)
for hl, ls, lab in ((6.0, "-", "not degraded\n(dilution only)"), (3.5, (0, (5, 2)), "slowly degraded"),
                    (1.5, (0, (1, 1.6)), "rapidly degraded")):
    axB.plot(t, np.exp(-np.log(2) * t / hl), color=INK, lw=1.8, ls=ls, label=lab, solid_capstyle="round")
axB.set_xlim(0, 24); axB.set_ylim(0, 1.03); axB.set_xticks([0, 6, 12, 18, 24]); axB.set_yticks([0, .25, .5, .75, 1])
axB.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
axB.set_xlabel("Time after the switch to $^{15}$N (h)"); axB.set_ylabel("Fraction of pre-existing\n($^{14}$N) protein", fontsize=7.4)
axB.legend(loc="upper right", fontsize=6.4, frameon=False, handlelength=2.4, labelspacing=.6)
# the half-life read from a curve: where it crosses one half, dropped to the time axis; for the stable and the rapid curve
HL_SHOWN = (6.0, 1.5); HKW = dict(color=MUTED, lw=.8, zorder=1)
axB.plot([0, max(HL_SHOWN)], [.5, .5], **HKW)
for _h in HL_SHOWN: axB.plot([_h, _h], [0, .5], **HKW)
HL_TEXT = [axB.text(6.45, .515, "t$_{1/2}$ = 6 h", fontsize=6.4, color=INK, ha="left", va="bottom"),
           axB.text(.72, .03, "t$_{1/2}$ = 1.5 h", fontsize=6.4, color=INK, ha="center", va="bottom", rotation=90)]

# ---- the step arrows between the blocks (the last one ends before the axis label of the decay plot)
fig.canvas.draw()
x_lab = axB.yaxis.label.get_window_extent(fig.canvas.get_renderer()).x0 / fig.dpi
arrow((X_MIX + .19, Y_MIX), (X_SP - .28, Y_MIX), color=MUTED, lw=1.6, ms=10)
arrow((X_SP + W_SP + .06, Y_MIX), (x_lab - .06, Y_MIX), color=MUTED, lw=1.6, ms=10)

# ------------------------------------------------------------------ B-E: half-life scatters
COL = {"cytoplasm": "#e8000b", "membrane": "#00c000", "periplasm / exported": "#1010e0"}
SHORT = {"cytoplasm": "cytoplasm", "membrane": "membrane", "periplasm / exported": "periplasm"}
PANELS = [("B", "WT_1", "WT_2", "Wild type, replicate 1 (h)", "Wild type, replicate 2 (h)", "Wild type, two replicates"),
          ("C", "WT", "dyeaG", "Wild type (h)", r"$\Delta$$\it{yeaG}$ (h)", r"$\boldsymbol{\Delta}\mathbfit{yeaG}$"),
          ("D", "WT", "yeaG-K116A", "Wild type (h)", r"$\it{yeaG}$(K116A) (h)", r"$\mathbfit{yeaG}$(K116A)"),
          ("E", "WT", "yeaG-K426A", "Wild type (h)", r"$\it{yeaG}$(K426A) (h)", r"$\mathbfit{yeaG}$(K426A)")]
hl = pd.read_csv(paths.need(paths.intermediate("fig3_halflives_by_strain.tsv")), sep="\t")
def density50(ax, x, y, color, lw):
    """The outline used in the 2024 survey: contour enclosing 50 % of the probability mass of a two-dimensional kernel density
    (scipy gaussian_kde, Scott bandwidth, grid 0-8 h in 0.025 h steps) and a dot at the density maximum."""
    from scipy.stats import gaussian_kde
    g = np.linspace(0, 8, 321); XX, YY = np.meshgrid(g, g)
    Z = gaussian_kde(np.vstack([x, y]))(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
    z = np.sort(Z.ravel())[::-1]; level = z[np.searchsorted(np.cumsum(z) / z.sum(), 0.5)]
    ax.contour(XX, YY, Z, levels=[level], colors=[color], linewidths=lw, zorder=5)
    i = np.unravel_index(Z.argmax(), Z.shape); return float(XX[i]), float(YY[i])
out, axes = {}, {}
for i, (lab, xs, ys, xl, yl, ttl) in enumerate(PANELS):
    ax = axes[lab] = axes_in(XCOL[i], BOT, S, S)
    sub = hl.dropna(subset=[xs, ys])
    ax.plot([0, 8], [0, 8], ls=(0, (6, 4)), color="0.15", lw=1.0, zorder=2)
    ax.axhline(6, ls=(0, (6, 4)), color="0.15", lw=1.0, zorder=2); ax.axvline(6, ls=(0, (6, 4)), color="0.15", lw=1.0, zorder=2)
    ax.scatter(sub[xs], sub[ys], s=5, facecolor="0.72", edgecolor="0.45", linewidth=.25, alpha=.75, zorder=3)
    out_modes = {}
    for c in ("cytoplasm", "periplasm / exported", "membrane"):
        s = sub[sub.compartment == c]
        if len(s) >= 8:
            _m = density50(ax, s[xs].values, s[ys].values, COL[c], 2.4); out_modes[SHORT[c]] = [round(_m[0], 2), round(_m[1], 2)]
            ax.scatter([_m[0]], [_m[1]], s=46, marker="o", facecolor=COL[c], edgecolor="white", linewidth=1.0, zorder=7)
    ax.set_xlim(0, 8); ax.set_ylim(0, 8); ax.set_aspect("equal"); ax.set_xticks([0, 2, 4, 6, 8]); ax.set_yticks([0, 2, 4, 6, 8])
    ax.set_xlabel(xl); ax.set_ylabel(yl, labelpad=2)
    ax.set_title(f"{lab}   {ttl}", loc="left", fontsize=9, fontweight="bold", pad=6)
    out[lab] = dict(n=int(len(sub)), **{SHORT[c]: int((sub.compartment == c).sum()) for c in COL})
    out[lab]["density_maximum_x_y"] = out_modes

# ------------------------------------------------------------------ the compartment key of the scatter panels: one line below the row
key = fig.legend(handles=[plt.Line2D([], [], color=COL[c], lw=2.4, label=SHORT[c]) for c in ("cytoplasm", "membrane", "periplasm / exported")],
                 fontsize=6.4, loc="lower center", bbox_to_anchor=(.5, .055 / H), ncol=3, frameon=False, handlelength=1.6,
                 columnspacing=2.2, borderaxespad=0, borderpad=0)

fig.savefig(paths.figure("Figure_3.pdf")); fig.savefig(paths.figure("Figure_3.png"), dpi=300)
print("wrote", paths.figure("Figure_3.png"), "/ .pdf", f"({W} x {H} in)"); print(json.dumps(out))

# ------------------------------------------------------------------ checks
print("\nCHECK of the scatter panels against the expected values (n, proteins per compartment, density maxima in h):")
for lab in "BCDE":
    same = out[lab] == EXPECTED[lab]
    print(f"  {lab}: {'identical' if same else 'DIFFERENT'}   drawn {json.dumps(out[lab])}")
    if not same: print(f"{'':15s}expected  {json.dumps(EXPECTED[lab])}")
assert all(out[lab] == EXPECTED[lab] for lab in "BCDE"), "a scatter panel does not show the expected content"
# the decay plot: the three curves (half-lives 6.0, 3.5 and 1.5 h on t = 0 ... 24 h, 400 points), its limits, ticks and legend
ref_curves = [np.exp(-np.log(2) * np.linspace(0, 24, 400) / h_) for h_ in (6.0, 3.5, 1.5)]
assert len(axB.lines) == 6 and all(np.array_equal(l.get_ydata(), c) and np.array_equal(l.get_xdata(), np.linspace(0, 24, 400))
                                   for l, c in zip(axB.lines[:3], ref_curves)), "the decay curves are not exp(-ln2 t / h)"
assert axB.get_xlim() == (0, 24) and axB.get_ylim() == (0, 1.03) and list(axB.get_xticks()) == [0, 6, 12, 18, 24] and list(axB.get_yticks()) == [0, .25, .5, .75, 1]
assert [x.get_text() for x in axB.get_legend().get_texts()] == ["not degraded\n(dilution only)", "slowly degraded", "rapidly degraded"]
print("  decay plot: three curves exp(-ln2 t / h) with h = 6.0, 3.5, 1.5 h, limits, ticks and legend as expected")
fig.canvas.draw(); rend = fig.canvas.get_renderer()
size = {lab: (round(float(ax.get_position().width * W), 3), round(float(ax.get_position().height * H), 3)) for lab, ax in sorted(axes.items())}
print("  size of the scatter panels (in):", size, "  decay plot:", (round(axB.get_position().width * W, 3), round(axB.get_position().height * H, 3)))
assert set(size.values()) == {(S, S)}, "the scatter panels are not squares of the same size"
# every drawn text: inside the figure, and no two of them overlap
import matplotlib.text as mtext
texts = [o for o in fig.findobj(mtext.Text) if o.get_visible() and o.get_text().strip()]
boxes = [(o, o.get_window_extent(rend)) for o in texts]
Wp, Hp = fig.bbox.width, fig.bbox.height
cut = [o.get_text() for o, b in boxes if b.x0 < 1 or b.y0 < 1 or b.x1 > Wp - 1 or b.y1 > Hp - 1]
clash = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(boxes) for b, bb in boxes[i + 1:]
         if min(ba.x1, bb.x1) - max(ba.x0, bb.x0) > .5 and min(ba.y1, bb.y1) - max(ba.y0, bb.y0) > .5]
print(f"  texts drawn: {len(texts)};  cut by the edge: {cut};  overlapping pairs: {clash}")
assert not cut and not clash, "a text is cut or two texts overlap"
tb = {lab: ax.get_tightbbox(rend) for lab, ax in list(axes.items()) + [("decay", axB), ("MS1", ax1), ("MS2", ax2)]}
tb["key"] = key.get_window_extent(rend)
for lab, b in tb.items():
    assert b.x0 > 0 and b.y0 > 0 and b.x1 < Wp and b.y1 < Hp, f"{lab} is cut by the edge of the figure"
names = list(tb)
over = [(a, b) for i, a in enumerate(names) for b in names[i + 1:] if tb[a].overlaps(tb[b])]
print("  panels (with their labels) that overlap each other:", over)
assert not over, "two panels overlap"
print("  margins of the scatter row (in): left %.3f, right %.3f, bottom of the key %.3f" %
      (tb["B"].x0 / fig.dpi, W - tb["E"].x1 / fig.dpi, tb["key"].y0 / fig.dpi))
print("  nothing is cut by the edge of the figure; no two texts overlap; the key stands in one line below the scatter row")

bb = axB.get_window_extent(rend)
# the half-life texts touch no curve: no ink of a curve inside their boxes (checked on the curves' data)
tt = np.linspace(0, 24, 4801)
for _t in HL_TEXT:
    _b = _t.get_window_extent(rend).expanded(1.04, 1.04)
    for _h in (6.0, 3.5, 1.5):
        _p = axB.transData.transform(np.c_[tt, np.exp(-np.log(2) * tt / _h)])
        assert not ((_p[:, 0] > _b.x0) & (_p[:, 0] < _b.x1) & (_p[:, 1] > _b.y0) & (_p[:, 1] < _b.y1)).any(), (_t.get_text(), _h)
assert all(abs(np.exp(-np.log(2) * _h / _h) - .5) < 1e-12 for _h in HL_SHOWN)
print("  half-life lines at", HL_SHOWN, "h; their labels touch no curve")
assert sum(abs(env.sum(axis=1) - light.sum()) < 1e-9) == len(CHAN), "the envelopes of the samples do not have the same total"
assert np.allclose(env[:, 0], rep), "the M0 peak of a sample is not its MS2 reporter height"
print("  MS1: every sample has the same total; its M0 height equals its MS2 bar:", [round(float(v), 2) for v in env[:, 0]])
