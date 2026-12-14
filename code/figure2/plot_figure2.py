"""Figure 2: a beta-galactosidase screen singles out YeaG and its ATP site.

  A  The endogenous beta-galactosidase assay: a drawing (assay_schematic.py; nothing in it is data)
  B  Induction in one experiment: wild type and the yeaG deletion, rise in Miller units over the value at induction,
     mean and SD of three technical replicates
  C  The nominated candidates, screened: induction as per cent of the wild type of the same experiment; the bars of the
     eight experiments read by load_miller are means and SD of three technical replicates of one experiment, the six
     knockouts of the separate plate are means and SD of three biological replicates; dclpB is not scorable (no bar)
  D  Domain organization of YeaG (drawing) and two renders of the AlphaFold 3 model of the YeaG dimer with ATP: the
     dimer with a frame around one nucleotide site, and that site enlarged. The residue labels are drawn here, at
     positions read from the marker images of the render.

Reads
  output/intermediate/candidates_ranked.csv                          ranked candidates (written by the candidate ranking of Figure 1)
  data/processed/beta_galactosidase/                                 plate readings of the eight experiments (code/common/load_miller.py)
  data/processed/beta_galactosidase/plate_screen_six_knockouts.csv   six knockouts on one plate, three biological replicates
  assets/figure2/yeaG_dimer_overview.png, yeaG_site_closeup.png, the two *_markers.png and yeaG_dimer_render.json
                                                                     PyMOL renders of the top-ranked model and their record
  assets/figure2/onpg_structures.json                                2D coordinates of the three molecules of panel A (through assay_schematic.py)
Writes output/figures/Figure_2.png and Figure_2.pdf; prints the numbers of panels B and C and the checks of the layout.

Colours: gold (#eda100) is YeaG; green is the second protomer of the dimer; greys are neutral.

Usage:  python -I -B code/figure2/plot_figure2.py
"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.gridspec import GridSpec
from matplotlib.colors import to_rgb
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))                 # python -I leaves the script dir out
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import paths
sys.path.insert(0, HERE)
import load_miller
import assay_schematic

PLATE_CSV = paths.data("beta_galactosidase", "plate_screen_six_knockouts.csv")
ASSETS = paths.asset("figure2")                         # PyMOL renders of the AlphaFold 3 model of the YeaG dimer, with their record

plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["DejaVu Sans"],
    "font.size":8,"axes.linewidth":.8,"axes.spines.top":False,"axes.spines.right":False,
    "xtick.major.width":.8,"ytick.major.width":.8,"pdf.fonttype":42,"ps.fonttype":42})

INK, MUTED = "#0b0b0b", "#52514e"
CLS_COL = {"peptidase": "#9b9a95", "atp_protease": "#52514e", "unfoldase": "#52514e"}          # classes in greys
YEAG = "#eda100"                                                                                # gold means YeaG only
# The list stops at ClpB, computed from the data rather than hard-coded, so it stays correct if the ranking moves.
CUT_AT = "clpB"

q = pd.read_csv(paths.need(paths.intermediate("candidates_ranked.csv")))
# display class. The two putative peptidases (YieL, YgeY) join the MEROPS peptidase-family class; nothing else changes.
assert sorted(q.gene[q.klass == "uncharacterised"]) == ["ygeY", "yieL"], sorted(q.gene[q.klass == "uncharacterised"])
q["klass"] = q.klass.replace({"uncharacterised": "peptidase"})
assert q.klass.value_counts().to_dict() == {"peptidase": 52, "unfoldase": 6, "atp_protease": 2}, q.klass.value_counts().to_dict()
NTOP = int(q.reset_index(drop=True).index[q.gene.values == CUT_AT][0]) + 1

# ---------------- layout, in inches ----------------
# The boxes of the panels and the side margins are read off a reference grid (figure 9.6 x 11.6 in).
DPI = 300
R8_W, R8_H = 9.6, 11.6
_f8 = plt.figure(figsize=(R8_W, R8_H))
_g8 = GridSpec(3, 1, figure=_f8, height_ratios=[1, 1.16, .72], hspace=.50, left=.062, right=.985, top=.93, bottom=.11)
_pD = _g8[1].subgridspec(1, 2, width_ratios=[1, 2.25], wspace=.16)[0, 1].get_position(_f8)       # the box the schematic is fitted into
_gEF = _g8[2].subgridspec(1, 3, width_ratios=[1.05, 1.0, 1.05], wspace=.42)
_pE, _pF = _gEF[0, 0].get_position(_f8), _gEF[0, 1:].get_position(_f8)                           # the two boxes of the row below it
A_X8, A_W, A_H = _pD.x0 * R8_W, _pD.width * R8_W, _pD.height * R8_H                               # 5.68 x 2.87 in
B_X, B_W, BC_H = _pE.x0 * R8_W, _pE.width * R8_W, _pE.height * R8_H                               # 2.34 x 1.78 in
C_X, C_W = _pF.x0 * R8_W, _pF.width * R8_W                                                       # 5.55 in wide
R8_GAP = (_pD.y0 - _pE.y1) * R8_H                               # white space between the schematic and the row below it in the reference grid, 1.19 in
R8_SPAN = (_g8[0].get_position(_f8).y1 - _pE.y0) * R8_H         # top of the first row of the reference grid to the bottom of its last row
plt.close(_f8)
LEFT, RIGHT = B_X, C_X + C_W                                    # the side margins of the reference grid

# the height of a row of a second reference grid (figure 10.6 x 6.3 in), read off its GridSpec
_f3 = plt.figure(figsize=(10.6, 6.3))
_g3 = GridSpec(2, 12, figure=_f3, height_ratios=[.62, 1], hspace=.42, wspace=1.5, left=.05, right=.985, top=.93, bottom=.085)
_p3A = _g3[0, :8].get_position(_f3)
F3A_W, ROW3_H = _p3A.width * 10.6, _p3A.height * 6.3             # box of the second reference grid: 6.43 x 1.68 in
plt.close(_f3)

# ---------------- the two pictures of panel D (read here because the layout needs their sizes) ----------------
meta = json.load(open(f"{ASSETS}/yeaG_dimer_render.json"))
_dA = meta["closest_heavy_atoms_A"]
assert abs(_dA["K116_ATP"] - 2.9) <= .15 and abs(_dA["K426_ATP"] - 10.0) <= .3 and abs(_dA["R323p_ATP"] - 2.4) <= .2 and _dA["K426NZ_Q104p"] < 3.6, _dA
def on_white(path):
    im = mpimg.imread(path); al = im[..., 3:4]
    return (np.clip(im[..., :3] * al + (1 - al), 0, 1) * 255 + .5).astype(np.uint8), im[..., 3]
def find_marks(path, names, expected, size):
    mk = mpimg.imread(path); out = {}
    for n in names:
        hit = (np.abs(mk[..., :3] - np.array(meta["marker_colours"][n])).sum(-1) < .35) & (mk[..., 3] > .5)
        assert hit.sum() > 200, f"marker {n} not found in {path}"
        yy, xx = np.nonzero(hit); seen = np.array([xx.mean() + .5, yy.mean() + .5])
        out[n] = np.array(expected[n]) * size                    # the position the render script computed; the marker pass confirms it
        assert np.abs(seen - out[n]).max() < 8, (n, seen, out[n])   # 8 pixels: two spheres overlap in the picture (K116 and R323 both sit at the phosphates), which moves the visible centroid
    return out
OV, OV_A = on_white(f"{ASSETS}/yeaG_dimer_overview.png"); CU, CU_A = on_white(f"{ASSETS}/yeaG_site_closeup.png")
OVW, OVH = meta["overview"]["size_px"]; CUW, CUH = meta["closeup"]["size_px"]
assert OV.shape[:2] == (OVH, OVW) and CU.shape[:2] == (CUH, CUW)
MKO = find_marks(f"{ASSETS}/yeaG_dimer_overview_markers.png", ["atp", "atp2"], meta["overview"]["marks_expected"], [OVW, OVH])
MK = find_marks(f"{ASSETS}/yeaG_site_closeup_markers.png", ["atp", "k116", "k426", "r323", "q104"], meta["closeup"]["marks_expected"], [CUW, CUH])
_ys, _xs = np.nonzero(OV_A > .02); PAD = 10
OX0, OX1, OY0, OY1 = max(_xs.min() - PAD, 0), min(_xs.max() + 1 + PAD, OVW), max(_ys.min() - PAD, 0), min(_ys.max() + 1 + PAD, OVH)

# ---------------- layout in two rows. All lengths in inches; "top" is measured from the top of the figure ----------------
W = 9.6                                                         # page width
PT = 1 / 72
A_TOP = .35
# Row 1. A: a box A_W x A_H at the left margin; the drawing (62.5 x 33 units, equal aspect) is anchored at its upper
# left corner. B: the rest of the row, as high as the schematic.
A_X = LEFT
RIGHT17 = RIGHT - .06                                           # the axis label of C stands left of LEFT and is longer:
                                                                # the right edge moves in, so that the cropped figure is not wider than 9.6 in
A_DRAWN_W = min(A_W, A_H * 62.5 / 33)                           # 5.44 in: the height of the box limits the drawing
B_LABEL_W, ROW1_GAP = .45, .36                                  # room for the axis label and tick labels of B; white between A and them
B17_X = A_X + A_DRAWN_W + ROW1_GAP + B_LABEL_W; B17_W = RIGHT17 - B17_X
B17_TOP = A_TOP + 4 * PT                                        # titles: pad 2 pt (A) and 6 pt (B), so the two titles share a baseline
B17_H = A_H - 4 * PT - .47                                      # the axis label of B ends where the lowest text of the schematic ends
# Row 2. C at the left margin, D at the right. The width of D is set by its domain bar (the label "C-terminal region" must fit
# its segment); C takes the rest. The title of D has two lines; its first line shares the baseline of the title of C.
C17_TOP = A_TOP + A_H + .46
D_W, CD_GAP = 4.65, .24
D_X = RIGHT17 - D_W; C17_X = LEFT; C17_W = D_X - CD_GAP - LEFT
TITLE_FS, TITLE_LINE = 9, 9 * 1.2 * PT                          # the font size of the panel titles and one line of it
D_BASE1 = C17_TOP - 6 * PT; D_BASE2 = D_BASE1 + TITLE_LINE      # baselines of the two lines of the title of D (top-down)
D_YLO, D_YHI, D_YLO16 = -1.65, 3.75, -3.6                       # draw_domains sets y = -3.6 ... 3.75; the part from -3.6 to -1.65 is empty and is left out
D_BAR_TOP = D_BASE2 + 5 * PT
D_BAR_H = ROW3_H * (D_YHI - D_YLO) / (D_YHI - D_YLO16)          # one unit of y keeps the length it has in the full box
BAR_X0, BAR_X1 = D_X + D_W * 14 / (644 + 28), D_X + D_W * (644 + 14) / (644 + 28)     # where the bar starts and ends
PIC_TOP = D_BAR_TOP + D_BAR_H + .06; PIC_GAP = .12
E_H = 1.43                                                      # height of the picture of the dimer (in)
E_W = E_H * (OX1 - OX0) / (OY1 - OY0)
F_W = D_W - PIC_GAP - E_W; F_H = F_W * CUH / CUW                # the enlarged site takes the rest of the width of D
E_X, F_X = D_X, RIGHT17 - F_W                                   # the dimer starts below the letter D, the frame of the site ends at the right margin
E_TOP = PIC_TOP + (F_H - E_H) / 2                               # the dimer at mid-height of the site
ROW2_BOTTOM = PIC_TOP + F_H
C_TICK_ROT = 45                                                 # rotation of the tick labels of C (0.27 in per bar)
C_TICKLAB_H = .62                                               # height of the rotated tick labels of C
C17_H = ROW2_BOTTOM - C_TICKLAB_H - C17_TOP                     # the tick labels of C end where the pictures of D end
H = ROW2_BOTTOM + .12
fig = plt.figure(figsize=(W, H))
def box(x0, top, w, h):
    """SubplotSpec of a box given in inches: left edge, top edge measured from the top of the figure, width, height."""
    return GridSpec(1, 1, figure=fig, left=x0 / W, right=(x0 + w) / W, top=1 - top / H, bottom=1 - (top + h) / H)[0, 0]

# ---------------- A: how the beta-galactosidase assay works ----------------
# A vector schematic that follows the protocol in the Methods and shows the ONPG reaction as skeletal formulae (assay_schematic.py).
axS = fig.add_subplot(box(A_X, A_TOP, A_W, A_H))
assay_schematic.BLUE = "#52514e"   # IPTG and LacZ in dark grey, blue is YeaH elsewhere
assay_schematic.GOLD = INK         # the "turnover" arrow and word in ink; gold means YeaG only in this figure
assay_schematic.draw_stacked(axS); axS.set_anchor("NW")           # at the left of its box
# the title starts at the left margin; it is set on an empty box as wide as the drawing
axT = fig.add_subplot(box(LEFT, A_TOP, A_DRAWN_W, A_H)); axT.axis("off")
axT.set_title("A   The endogenous β-galactosidase assay", loc="left", fontsize=9,
              fontweight="bold", pad=2)

# ---------------- B and C: one experiment per bar, as in Figure 4D ----------------
MAIN = "2026-04-07"
GOLD = YEAG
D_ = lambda g: r"$\Delta$$\it{%s}$" % g
bg = load_miller.load()
_wall = load_miller.wells()

# B: the time course of the one experiment; mean +/- SD of the three technical replicates,
# each strain relative to its own mean at t = 0
axB = fig.add_subplot(box(B17_X, B17_TOP, B17_W, B17_H))            # at the right of A
_w = _wall[_wall.exp == MAIN]
out_B = {}
for st, col, lab in [("WT", INK, "Wild type"), ("ΔyeaG", GOLD, D_("yeaG"))]:
    _g = _w[_w.strain == st]
    _base = _g[_g.time_min == _g.time_min.min()].miller.mean()
    _s = _g.assign(d=_g.miller - _base).groupby("time_min").d.agg(["mean", "std", "count"])
    assert (_s["count"] == 3).all(), (st, _s["count"].tolist())
    axB.errorbar(_s.index, _s["mean"], yerr=_s["std"], color=col, lw=1.5, marker="o", ms=4,
                 mec="white", mew=.5, capsize=2, zorder=3)
    axB.text(_s.index[-1] + 14, _s["mean"].iloc[-1], lab, color=col, fontsize=7.6,
             fontweight="bold", va="center")
    out_B[st] = dict(end_min=int(_s.index[-1]), rise=round(float(_s["mean"].iloc[-1]), 1))
axB.set_xlabel("Time after IPTG induction (min)"); axB.set_ylabel("Rise in Miller units")
axB.set_xlim(-15, 450)
axB.set_title("B   Induction in one experiment", loc="left", fontsize=9, fontweight="bold", pad=6)

# C: the ten nominees (Figure 1C) in their order, the two yeaG alleles after the deletion, and the two
# references at left. A strain without a bar was not screened.
axC = fig.add_subplot(box(C17_X, C17_TOP, C17_W, C17_H))            # at the left of the second row
NOM = list(q.head(NTOP).gene)
ALLELES = ["yeaG(K116A)", "yeaG(K426A)"]


def pick(strain):
    """The experiment of Figure 4D if it holds the strain, otherwise the strain's only experiment."""
    e = sorted(bg[bg.strain == strain].exp)
    if not e: return None
    if MAIN in e: return MAIN
    assert len(e) == 1, (strain, e)
    return e[0]


def one(strain):
    e = pick(strain)
    if e is None: return None
    r = bg[(bg.strain == strain) & (bg.exp == e)]
    assert len(r) == 1 and r.n_wells.iloc[0] == 3, (strain, e, len(r))
    return e, float(r.pct_wt.iloc[0]), float(r.sd_wells_pct.iloc[0])


# The six knockouts assayed on one plate. The statistic of code/statistics_in_text/beta_galactosidase_plate_screen.py, recomputed from the table:
# rise = Miller units at 300 min minus Miller units at 0 min, per biological replicate, as per cent of the mean wild-type rise
# of the same plate set; a bar is the mean of the three biological replicates, its error bar their SD (n - 1).
_d = pd.read_csv(PLATE_CSV, float_precision="round_trip"); _d.columns = [c.strip() for c in _d.columns]
_mu = "Miller Units (scatter corrected)"
assert _d.shape[0] == 180 and _d.Strain.nunique() == 10 and (_d.groupby("Strain")["Replicate (biological)"].nunique() == 3).all(), _d.shape
assert sorted(_d["Time (min)"].unique()) == [0, 70, 130, 180, 250, 300] and _d["Assay Date"].nunique() == 1
assert not _d.duplicated(["Strain", "Replicate (biological)", "Time (min)"]).any(), "more than one well per strain, replicate and time"
NEW_EXP = "plate of the six knockouts (assay date in the table: %s)" % pd.Timestamp(_d["Assay Date"].iloc[0]).date()
_wv = _d.pivot_table(index=["Strain", "Replicate (biological)"], columns="Time (min)", values=_mu)
_rise = (_wv[300] - _wv[0]).unstack()                              # strains x biological replicates
assert _rise.shape == (10, 3) and _rise.notna().all().all(), _rise
NEW_WT_RISE = float(_rise.loc["WT"].mean())
assert abs(NEW_WT_RISE - 11.79) < .005, NEW_WT_RISE
_pct = 100 * _rise / NEW_WT_RISE
NEW = {g: (float(_pct.loc[g].mean()), float(_pct.loc[g].std()), int(_pct.loc[g].count())) for g in _pct.index if g != "WT"}
NEW_EXPECTED = {"asnB": 55.1, "hchA": 91.3, "yhbO": 116.8, "hybD": 138.8, "yieL": 126.1, "clpB": -16.7}
for _g, _e in NEW_EXPECTED.items(): assert abs(NEW[_g][0] - _e) < .05 and NEW[_g][2] == 3, (_g, NEW[_g], _e)
NOT_SCORABLE = "ΔclpB"                                              # poor growth in minimal medium; no bar, the words "not scorable"
_od = _d.groupby("Strain")["OD600 (background corrected)"].mean()
assert abs(_od["clpB"] - .18) < .005 and abs(_od["WT"] - .56) < .005, (_od["clpB"], _od["WT"])

BARS = [(-2, "WT", INK, "Wild type"), (-1, "WT, no IPTG", MUTED, "Wild type,\nno IPTG"),
        (0, "ΔyeaG", GOLD, D_("yeaG"))]
BARS += [(1 + k, a, GOLD, r"$\it{yeaG}$" + a[4:]) for k, a in enumerate(ALLELES)]
BARS += [(i2 + len(ALLELES), "Δ" + g, CLS_COL[q.loc[q.gene == g, "klass"].iloc[0]], D_(g))
         for i2, g in enumerate(NOM) if g != "yeaG"]
out_C, never, rows_C, from_new = {}, [], [], []
ERR_KW = dict(lw=.9, capsize=2.2, capthick=.9)
for x, strain, col, lab in BARS:
    v = one(strain)
    if v is None:                                                      # not among the experiments of load_miller: the bar comes from the plate of the six knockouts
        assert strain[0] == "Δ" and strain[1:] in NEW_EXPECTED, f"{strain}: neither in load_miller nor one of the six new knockouts"
        m, sd, n = NEW[strain[1:]]; from_new.append(strain[1:])
        if strain == NOT_SCORABLE:                                     # no bar; the value stays in the printed table only
            NS_TEXT = axC.text(x, 5, "not scorable", rotation=90, ha="center", va="bottom", fontsize=6.6, color=MUTED, zorder=3)
            rows_C.append((strain, NEW_EXP, m, sd, n, "biological replicates", "NOT DRAWN: not scorable"))
            continue
        else:
            axC.bar(x, m, yerr=sd, color=col, width=.64, zorder=2, edgecolor="white", lw=.5,
                    error_kw=dict(ecolor=MUTED if col != MUTED else INK, **ERR_KW))
        out_C[strain] = dict(experiment=NEW_EXP, pct=round(m, 1), sd=round(sd, 1))
        rows_C.append((strain, NEW_EXP, m, sd, n, "biological replicates", ""))
        continue
    e, m, sd = v
    _open = strain == "WT, no IPTG"                                    # open bar, so that dark grey is a class only
    axC.bar(x, m, yerr=sd, color="white" if _open else col, width=.64, zorder=2, edgecolor=INK if _open else "white", lw=.9 if _open else .5,
            error_kw=dict(ecolor=MUTED if (col != MUTED and not _open) else INK, lw=.9, capsize=2.2, capthick=.9))
    out_C[strain] = dict(experiment=e, pct=round(m, 1), sd=round(sd, 1))
    rows_C.append((strain, e, m, sd, 3, "technical replicates", ""))
assert sorted(from_new) == sorted(NEW_EXPECTED), from_new              # the six, and only the six, come from the new plate
assert not never and len(rows_C) == len(BARS) == 14, (never, len(rows_C))
axC.axhline(100, color=INK, lw=.9, ls="--", zorder=1)
axC.axhline(0, color=INK, lw=.8, zorder=1)
axC.axvline(-.5, color="#d9d8d4", lw=.9, zorder=1)
axC.set_xticks([x for x, *_ in BARS])
axC.set_xticklabels([lab for *_, lab in BARS], fontsize=6.8, rotation=C_TICK_ROT, ha="right")
for _t in axC.get_xticklabels()[:2]: _t.set_color(MUTED)
C_YLIM = (-12, 180)
axC.set_xlim(-2.7, len(NOM) + len(ALLELES) - .3); axC.set_ylim(*C_YLIM); axC.set_yticks([0, 50, 100, 150])
_drawn = [r for r in rows_C if not r[6].startswith("NOT DRAWN")]; assert len(_drawn) == 13 and NOT_SCORABLE not in out_C
_lo, _hi = min(m - sd for _, _, m, sd, *_ in _drawn), max(m + sd for _, _, m, sd, *_ in _drawn)
assert C_YLIM[0] < _lo - 2 and _hi + 3 < C_YLIM[1], (_lo, _hi, C_YLIM)   # every bar and error bar inside the axis
axC.set_ylabel("β-galactosidase induction\n(% of wild type)", fontsize=7.2)
axC.set_title("C   The nominated candidates, screened", loc="left", fontsize=9, fontweight="bold", pad=6)

# ================= panel D =================
# The whole dimer in one picture leaves the site unreadable (it lies in the interface), so the model is drawn twice from one
# direction: the dimer, with a frame around the site, and the framed site enlarged, with the two segments of the second
# protomer that reach it. The domain bar runs across the top of D, the two pictures stand below it side by side.
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
D_TITLE = "D   YeaG: domain organization, and the ATP site in an AlphaFold 3 model of the dimer"   # one panel, one title
D_TITLE_LINES = ("D   YeaG: domain organization, and the ATP site", "in an AlphaFold 3 model of the dimer")   # the same words on two lines
assert " ".join(D_TITLE_LINES) == D_TITLE

# ---------------- D: domain organization of YeaG ----------------
D_FS_DOM, D_FS_N = 7.1, 6.1                                        # font sizes of the domain labels
COLD = {"N": "#eda100", "AAA": "#eda100", "C": "#eda100"}          # the whole bar in YeaG gold
LABD = {"N": INK, "AAA": INK, "C": INK}                # dark label text on all three
def draw_domains(axA, letter, fs_dom=7.6, fs_n=6.6):
    """The domain bar of YeaG with the two substituted lysines; the font sizes of the domain labels are arguments."""
    L, FADE = 644, 14
    DOMAINS = [("N-term", 1, 59, "N", False, True),
               ("AAA+ module (ATPase domain and lid)", 60, 490, "AAA", True, True),
               ("C-terminal region", 491, 644, "C", True, False)]
    #          position, name, role, mutated here, label x-offset (residues)
    MARKS = [(116, "K116", "Walker A", True, 0),                       # the two substituted lysines only
             (426, "K426", "", True, 0)]
    MS, MEW = 4.8, 1.0                                                 # marker size and edge (filled = substituted here)
    for lab, s, e, ck, sl, sr in DOMAINS:
        n = max(int(e - s), 2); a = np.ones(n)
        if sl: a[:FADE] = np.linspace(.15, 1, min(FADE, n))
        if sr: a[-FADE:] = np.linspace(1, .15, min(FADE, n))
        img = np.zeros((1, n, 4)); img[0, :, :3] = to_rgb(COLD[ck]); img[0, :, 3] = a
        axA.imshow(img, extent=[s, e, 0, 1], aspect="auto", interpolation="bilinear", zorder=2)
        axA.text((s + e) / 2, .5, lab, ha="center", va="center", fontsize=fs_dom if ck != "N" else fs_n,
                 fontweight="bold", color=LABD[ck], zorder=4)
    for pos, name, role, is_mut, dx in MARKS:
        c = INK                                                       # no red; substituted residues filled, the others open
        top = 1 + .95                                                 # both names at one height
        axA.plot([pos, pos, pos + dx], [1, 1.35, top], color=c, lw=1.1, zorder=3)
        axA.plot([pos], [1], marker="o", ms=MS, ls="", zorder=6 if is_mut else 5, markerfacecolor=c if is_mut else "white",
                 markeredgecolor=c, markeredgewidth=MEW)
        axA.text(pos + dx, top + .06, name, ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=c)
        if role: axA.text(pos + dx, top + .82, role, ha="center", va="bottom", fontsize=6.4, color=MUTED, linespacing=1.05)
    axA.plot([1, L], [-.30] * 2, color=MUTED, lw=.8, zorder=1)
    for x, lab in ((1, "1"), (60, "~60"), (490, "~490"), (L, str(L))):
        axA.plot([x, x], [-.30, -.46], color=MUTED, lw=.8, zorder=1)
        axA.text(x, -.58, lab, ha="center", va="top", fontsize=6.6, color=MUTED)
    axA.text(L, -1.05, "residue", ha="right", va="top", fontsize=6.8, color=MUTED)
    axA.set_xlim(-14, L + 14); axA.set_ylim(-3.6, 3.75); axA.axis("off")
    return MARKS




axD = fig.add_subplot(box(D_X, D_BAR_TOP, D_W, D_BAR_H))
D_MARKS = draw_domains(axD, "D", fs_dom=D_FS_DOM, fs_n=D_FS_N)
assert axD.get_ylim() == (D_YLO16, D_YHI); axD.set_ylim(D_YLO, D_YHI)       # the empty lower part of the box is left out; the box is lower by the same share
# the title of D on two lines, set on the figure; the second line starts below the first word of the title
_tk = dict(fontsize=TITLE_FS, fontweight="bold", ha="left", va="baseline")
_r0 = fig.canvas.get_renderer()
_probe = [fig.text(0, 0, _s, **_tk) for _s in ("D   Y", "Y")]
D_INDENT = (_probe[0].get_window_extent(_r0).width - _probe[1].get_window_extent(_r0).width) / fig.dpi   # width of "D   ", inches
for _p in _probe: _p.remove()
D_T1 = fig.text(D_X / W, 1 - D_BASE1 / H, D_TITLE_LINES[0], **_tk)
D_T2 = fig.text((D_X + D_INDENT) / W, 1 - D_BASE2 / H, D_TITLE_LINES[1], **_tk)

# ---------------- E: the dimer, with a frame around the site ----------------
axE = fig.add_subplot(box(E_X, E_TOP, E_W, E_H))
axE.imshow(OV[OY0:OY1, OX0:OX1], extent=(OX0, OX1, OY1, OY0), interpolation="hanning", zorder=1)
axE.set_xlim(OX0, OX1); axE.set_ylim(OY1, OY0); axE.set_aspect("equal", adjustable="box", anchor="NW"); axE.axis("off")
bx0, by0, bx1, by1 = np.array(meta["overview"]["closeup_box_fraction_x0_y0_x1_y1"]) * [OVW, OVH, OVW, OVH]
axE.add_patch(Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fill=False, ec=INK, lw=.8, zorder=5))
assert bx0 < MKO["atp"][0] < bx1 and by0 < MKO["atp"][1] < by1, "the frame in E does not contain the ATP of the site"
ATP2_IN_FRAME = bool(bx0 < MKO["atp2"][0] < bx1 and by0 < MKO["atp2"][1] < by1)   # the second ATP lies 28 A away but may fall inside the frame in this projection; F does not draw it (it belongs to the site of protomer 2), and the legend says so
print("  panel E: the second ATP falls inside the frame of F in this projection:", ATP2_IN_FRAME)

# ---------------- F: the framed site ----------------
RES_FS = 8.0                                                    # the residue labels of panel D: 8.0 pt, bold, ink
axF = fig.add_subplot(box(F_X, PIC_TOP, F_W, F_H))
axF.imshow(CU, extent=(0, CUW, CUH, 0), interpolation="hanning", zorder=1)
axF.set_xlim(0, CUW); axF.set_ylim(CUH, 0); axF.set_aspect("equal", adjustable="box", anchor="N"); axF.axis("off")
axF.add_patch(Rectangle((0, 0), CUW, CUH, fill=False, ec=INK, lw=.8, zorder=5, clip_on=False))
u = CUW / 1500.0                                                # the offsets below were set on a render 1500 pixels wide
HALO = [pe.withStroke(linewidth=2.2, foreground="white")]
#        text, marker, dx, dy (pixels of the 1500-wide render, y downwards), ha, va
LABELS = [("ATP", "atp", 16, -215, "center", "bottom"),
          ("K116", "k116", -135, -55, "right", "center"),
          ("K426", "k426", 55, -95, "left", "center"),
          ("R323′", "r323", 100, 60, "center", "top"),
          ("Q104′", "q104", 65, 50, "center", "top")]             # placed clear of the end of the side chain of R323′
F_TEXTS = []
LAB_COL = {"ATP": INK, "K116": meta["closeup"]["colour_side_chains_protomer_1"], "K426": meta["closeup"]["colour_side_chains_protomer_1"],
           "R323′": meta["closeup"]["colour_side_chains_protomer_2"], "Q104′": meta["closeup"]["colour_side_chains_protomer_2"]}   # the colour of the sticks
assert LAB_COL["K116"] == "#a86f00" and LAB_COL["R323′"] == "#0f6f55", LAB_COL
for _txt, _m, _dx, _dy, _ha, _va in LABELS:
    F_TEXTS.append(axF.text(MK[_m][0] + _dx * u, MK[_m][1] + _dy * u, _txt, ha=_ha, va=_va, fontsize=RES_FS, fontweight="bold", color=LAB_COL[_txt],
                            zorder=7, path_effects=HALO))

stem = paths.figure("Figure_2")
fig.savefig(stem + ".pdf", dpi=600, bbox_inches="tight")        # dpi: the resolution of the pictures of D inside the pdf
fig.savefig(stem + ".png", dpi=DPI, bbox_inches="tight")
print("wrote", stem + ".png / .pdf")
print("  numbers of panels B and C:")
print(json.dumps({"B": out_B, "C": out_C, "not_screened": never}, ensure_ascii=False, indent=1))
print(f"\nBARS OF PANEL C ({len(rows_C)}; per cent of the wild-type rise of the same experiment; new plate: wild-type rise {NEW_WT_RISE:.2f} Miller units, "
      f"mean OD600 clpB {_od['clpB']:.2f}, wild type {_od['WT']:.2f}); y-axis {C_YLIM[0]} to {C_YLIM[1]}, lowest bar-SD {_lo:.1f}, highest bar+SD {_hi:.1f}")
print(f"  {'strain':<13}{'experiment':<66}{'per cent':>9}{'SD':>7}{'n':>4}  kind of replicates")
for _s, _e, _m, _sd, _n, _k, _note in rows_C:
    print(f"  {_s:<13}{_e:<66}{_m:>9.1f}{_sd:>7.1f}{_n:>4}  {_k}{' (' + _note + ')' if _note else ''}")
print("  on the plate of the six knockouts as well, not drawn from it (their bars are those of the other experiments): " +
      ", ".join(f"Δ{g} {NEW[g][0]:.1f} ± {NEW[g][1]:.1f}" for g in ("pepT", "pepE", "ygeY")))
print(f"  panel D, pictures: {meta['model']}, protomer 1 = chain {meta['protomer_1']}, protomer 2 = chain {meta['protomer_2']}; closest heavy atoms (A) {meta['closest_heavy_atoms_A']} (asserted by the render script, not drawn)")

# ================= checks of the layout =================
import matplotlib.text as mtext
from matplotlib.transforms import Bbox
fig.set_dpi(DPI); fig.canvas.draw()
rend = fig.canvas.get_renderer()
Wp, Hp = fig.bbox.width, fig.bbox.height
print("\nCHECKS OF THE LAYOUT")

# 1. the data (the assertions above ran: the six values of the new plate, the OD600 of clpB and wild type, the
#    14 positions of panel C with 13 bars and the words "not scorable", the class counts, three replicates per point of B)
assert len(rows_C) == 14 and len(_drawn) == 13 and len(axC.patches) == 13 and NS_TEXT.get_text() == "not scorable"
assert [t.get_text() for t in axC.get_xticklabels()] == [lab for *_, lab in BARS] and axC.get_ylim() == C_YLIM
assert len(axB.lines) >= 2 and axB.get_xlim() == (-15, 450)
print(f"  1. data assertions passed: NEW_EXPECTED {NEW_EXPECTED}, OD600 clpB {_od['clpB']:.2f} / wild type {_od['WT']:.2f}, "
      f"{len(rows_C)} positions in C ({len(axC.patches)} bars + 'not scorable' at {NOT_SCORABLE})")

# 2. every drawn text: inside the canvas, and no two of them overlap. A text that is rotated (the tick labels of C) is tested
#    as the rotated rectangle it is, not as the upright box around it (separating-axis test).
def drawn_texts():
    out = [(None, t) for t in fig.texts]
    for ax in fig.axes:
        out += [(ax, t) for t in list(ax.texts) + [ax.title, ax._left_title, ax._right_title]]
        if ax.axison:                                                 # with the axis off, tick labels and axis labels are not drawn
            out += [(ax, ax.xaxis.label), (ax, ax.yaxis.label)]
            for axis, lim in ((ax.xaxis, sorted(ax.get_xlim())), (ax.yaxis, sorted(ax.get_ylim()))):
                for tick in axis.get_major_ticks():
                    if lim[0] <= tick.get_loc() <= lim[1]: out.append((ax, tick.label1))
    return [(ax, t) for ax, t in out if t.get_visible() and t.get_text().strip()]
def text_poly(t):
    """The four corners of the rectangle of a text, in pixels, turned with the text."""
    bb = t.get_window_extent(rend); rot = t.get_rotation() % 360
    if rot % 90 == 0: return np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]])
    t.set_rotation(0); b0 = t.get_window_extent(rend); t.set_rotation(rot)
    th = np.deg2rad(rot); u, v = np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)])
    P = np.array([0 * u, b0.width * u, b0.width * u + b0.height * v, b0.height * v])
    return P + [bb.x0 - P[:, 0].min(), bb.y0 - P[:, 1].min()]          # the upright box around the turned rectangle is the window extent
def polys_overlap(P, Q, tol=.5):
    for poly in (P, Q):
        for k in range(4):
            e = poly[(k + 1) % 4] - poly[k]; n = np.array([-e[1], e[0]]) / np.hypot(*e)
            a, b = P @ n, Q @ n
            if min(a.max(), b.max()) - max(a.min(), b.min()) <= tol: return False
    return True
TEXTS = drawn_texts()
polys = [(t, text_poly(t)) for _, t in TEXTS]
cut = [t.get_text() for t, P in polys if P[:, 0].min() < 1 or P[:, 1].min() < 1 or P[:, 0].max() > Wp - 1 or P[:, 1].max() > Hp - 1]
clash = [(a.get_text(), b.get_text()) for i, (a, Pa) in enumerate(polys) for b, Pb in polys[i + 1:] if polys_overlap(Pa, Pb)]
print(f"  2. texts drawn: {len(polys)}; cut by the edge of the figure: {cut}; overlapping pairs: {clash}")
assert not cut and not clash, "a text is cut or two texts overlap"
# the labels of the enlarged site lie inside its frame; the domain labels lie inside their segments
_fb = axF.get_window_extent(rend)
for _t in F_TEXTS:
    _b = _t.get_window_extent(rend)
    assert _fb.contains(_b.x0, _b.y0) and _fb.contains(_b.x1, _b.y1), f"label {_t.get_text()} leaves the picture"
assert [t.get_text() for t in F_TEXTS] == ["ATP", "K116", "K426", "R323′", "Q104′"]
_seg = {"N-term": (1, 59), "AAA+ module (ATPase domain and lid)": (60, 490), "C-terminal region": (491, 644)}
_dom = {t.get_text(): t.get_window_extent(rend) for t in axD.texts if t.get_text() in _seg}
assert len(_dom) == 3
SEG_MARGIN = {}
for _n, (_s0, _s1) in _seg.items():
    _p0, _p1 = axD.transData.transform((_s0, .5))[0], axD.transData.transform((_s1, .5))[0]
    SEG_MARGIN[_n] = round(float(min(_dom[_n].x0 - _p0, _p1 - _dom[_n].x1)) / DPI * 72, 1)
assert min(SEG_MARGIN.values()) >= 2.0, f"a domain label does not fit its segment (margins in pt: {SEG_MARGIN})"
print(f"     the five labels of the enlarged site lie inside its frame; the domain labels fit their segments (smallest margin, pt: {SEG_MARGIN})")

# 3. the four panels, each with its title, tick labels and axis labels, do not overlap each other and lie inside the canvas
_tbox = lambda t: t.get_window_extent(rend)
PANEL = {"A": Bbox.union([axS.get_tightbbox(rend), _tbox(axT._left_title)]),
         "B": axB.get_tightbbox(rend),
         "C": axC.get_tightbbox(rend),
         "D": Bbox.union([_tbox(D_T1), _tbox(D_T2), axD.get_tightbbox(rend), axE.get_tightbbox(rend), axF.get_tightbbox(rend)])}
for _n, _b in PANEL.items():
    assert _b.x0 > 0 and _b.y0 > 0 and _b.x1 < Wp and _b.y1 < Hp, f"panel {_n} is cut by the edge of the figure"
_names = list(PANEL)
over = [(a, b) for i, a in enumerate(_names) for b in _names[i + 1:] if PANEL[a].overlaps(PANEL[b])]
_gap = lambda a, b: max(PANEL[b].x0 - PANEL[a].x1, PANEL[a].x0 - PANEL[b].x1, PANEL[a].y0 - PANEL[b].y1, PANEL[b].y0 - PANEL[a].y1) / DPI
print("  3. panels (with titles and labels) that overlap each other: %s; white between them (in): A-B %.2f, C-D %.2f, A-C %.2f, B-D %.2f"
      % (over, _gap("A", "B"), _gap("C", "D"), _gap("A", "C"), _gap("B", "D")))
assert not over, "two panels overlap"
# inside D: the bar, the dimer and the site do not overlap; the frame on the dimer is drawn and holds the ATP of the site
_dE, _dF = axE.get_window_extent(rend), axF.get_window_extent(rend)
_dbar = Bbox.union([t.get_window_extent(rend) for t in axD.texts])
assert not _dE.overlaps(_dF) and _dbar.y0 > max(_dE.y1, _dF.y1) and _tbox(D_T2).y0 > _dbar.y1, "the elements of D overlap"
assert len(axE.patches) == 1 and bx0 < MKO["atp"][0] < bx1 and by0 < MKO["atp"][1] < by1
# the titles: the letters of a row share a baseline, A and C start at one x
_anchor = lambda t: t.get_transform().transform(t.get_position())
_yA, _yB, _yC, _yD = (_anchor(t)[1] for t in (axT._left_title, axB._left_title, axC._left_title, D_T1))
_xA, _xC = _anchor(axT._left_title)[0], _anchor(axC._left_title)[0]
assert all(t.get_va() == "baseline" for t in (axT._left_title, axB._left_title, axC._left_title, D_T1))
assert abs(_yA - _yB) < .5 and abs(_yC - _yD) < .5 and abs(_xA - _xC) < .5, (_yA, _yB, _yC, _yD, _xA, _xC)
print("     titles: A and B share a baseline, C and D (first line) share a baseline, A and C start at the same x; "
      "inside D the bar, the dimer (with its frame) and the site do not overlap")

# 4. the two pictures and the schematic are drawn undistorted
for _n, _ax, (_pw, _ph) in (("dimer", axE, (OX1 - OX0, OY1 - OY0)), ("site", axF, (CUW, CUH))):
    _b = _ax.get_window_extent(rend); _x0, _x1, _y0, _y1 = _ax.images[0].get_extent()
    assert abs(_x1 - _x0) == _pw and abs(_y1 - _y0) == _ph, f"{_n}: the extent of the picture is not its size in pixels"
    assert tuple(sorted(_ax.get_xlim())) == tuple(sorted((_x0, _x1))) and tuple(sorted(_ax.get_ylim())) == tuple(sorted((_y0, _y1)))
    _sx, _sy = _b.width / _pw, _b.height / _ph                        # pixels of the figure per pixel of the render
    assert abs(_sx / _sy - 1) < 2e-3, f"{_n} is stretched: {_sx / _sy:.4f}"
    print(f"  4. {_n}: {_pw} x {_ph} pixels of the render drawn {_b.width / DPI:.2f} x {_b.height / DPI:.2f} in; "
          f"width/height {_b.width / _b.height:.4f} against {_pw / _ph:.4f} native")
_b = axS.get_window_extent(rend)
A_SCALE = (_b.width / DPI / 62.5) / (min(A_W, A_H * 62.5 / 33) / 62.5)       # the drawing against its box: the same units
assert abs(_b.width / _b.height - 62.5 / 33) < 2e-3 and abs(A_SCALE - 1) < 1e-6, (A_SCALE, _b.width / _b.height)
print(f"     schematic of A: {_b.width / DPI:.2f} x {_b.height / DPI:.2f} in, scale {A_SCALE:.3f} (not scaled, not distorted)")

# sizes
png = mpimg.imread(stem + ".png")
_pos = lambda ax: (round(float(ax.get_position().width * W), 2), round(float(ax.get_position().height * H), 2))
print(f"  sizes (in): figure {png.shape[1] / DPI:.2f} x {png.shape[0] / DPI:.2f} after the tight crop"
      + f"; box of B {_pos(axB)}; box of C {_pos(axC)}; "
      f"domain bar {D_W:.2f} x {D_BAR_H:.2f}; dimer {E_W:.2f} x {E_H:.2f}; site {F_W:.2f} x {F_H:.2f}")
assert png.shape[1] / DPI <= 9.6 + 1e-6, "the figure is wider than the page"
