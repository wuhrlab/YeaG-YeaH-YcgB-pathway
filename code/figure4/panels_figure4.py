"""Panels of Figure 4 and of Supplementary Fig. S2, and the pixel grid on which the two figures are laid out.

Imported by code/figure4/plot_figure4.py and code/supplementary_figures/plot_figure_S2.py; it writes nothing. Each panel
function draws one panel into the axes it is given (`lab` is the panel letter) and reads the tables that the panel shows.

    panel_design               Fig. 4A   design of the screen (schematic)
    panel_scatter              Fig. 4B   co-evolution against distance to the induction template of Figure 1
    panel_induction            Fig. 4C   YeaG, YeaH and YcgB across nitrogen starvation, mean +/- SEM of three replicates
    panel_beta_galactosidase   Fig. 4D   beta-galactosidase induction in the three deletions (the one experiment with all three)
    panel_half_lives           Fig. 4E   apparent half-lives in wild type against the yeaH and the ycgB deletion
    panel_complex              Fig. 4F   AlphaFold 3 model of the YcgB-YeaH heterodimer (image rendered with PyMOL)
    panel_alignment_example    Supplementary Fig. S2A   example of a species-paired alignment, YeaG and YcgB
    panel_all_proteins         Supplementary Fig. S2B   normalised co-evolution with YeaG, all scored proteins
    panel_top_ten              Supplementary Fig. S2C   the ten highest-scoring proteins
    panel_module_levels        Supplementary Fig. S2D   YeaG, YeaH and YcgB in wild type and the three deletion strains

Reads   output/intermediate/coev_yeaG_normalised.tsv (normalize_coevolution.py; read when the module is imported);
        panel_scatter: output/intermediate/template_distance_all_proteins.csv (Figure 1 chain), coev_with_class.tsv
        (classify_candidates.py); panel_induction: output/intermediate/fig1_trajectories_A1_k5.csv (Figure 1 chain) and the
        time-course peptide tables (load_prefrac); panel_beta_galactosidase: the beta-galactosidase plates (load_miller);
        panel_half_lives: output/intermediate/fig3_halflives_by_strain.tsv (Figure 3 chain); panel_complex:
        assets/figure4/ycgB_yeaH_complex_cartoon.png and ycgB_yeaH_complex_marker.png; panel_alignment_example:
        data/processed/coevolution/msa_panel.json; panel_module_levels: output/intermediate/module_levels_per_run.csv
        (knockout_module_levels.py)
"""
import json, os, sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import load_miller
import load_prefrac as LP

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT = "#0b0b0b", "#52514e", "#9b9a95"
BG, GRID = "#c9c8c3", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}
PARTNERS = ("ycgB", "yeaH")
ONSET = 6.25
DPI = 250
P = lambda g: g[0].upper() + g[1:]          # protein name from the gene name

d = pd.read_csv(paths.need(paths.intermediate("coev_yeaG_normalised.tsv")), sep="\t")   # build_coevolution_anchored -> normalize_coevolution -> here
Q99 = d.local_z.quantile(.99)


def title(ax, lab, t, pad=6):
    ax.set_title(f"{lab}   {t}", loc="left", fontsize=8.6, fontweight="bold", pad=pad)


def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(GRID)


# =====================================================================================================================
# the panels of Figure 4
# =====================================================================================================================
def panel_design(ax, lab):
    """The comparison, schematically: YeaG against every protein in the proteome (Supplementary Fig. S2A is the worked example)."""
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    title(ax, lab, "Design of the screen")

    def block(x, y, w, h, col, alpha=1.0):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=col, alpha=alpha, lw=0))
        for k in range(4):                                   # four alignment rows, suggested
            ax.add_patch(Rectangle((x + .012, y + h - (k + 1) * h / 4.6 - .004),
                                    w - .024, h / 9, facecolor="white", alpha=.55, lw=0))

    BW, BH = .27, .155
    block(.045, .70, BW, BH, PROT["yeaG"])
    ax.text(.045 + BW / 2, .70 + BH + .035, "YeaG", fontsize=7.0, color=PROT["yeaG"],
             fontweight="bold", ha="center")
    NY, TOP = 5, .560
    for k in range(NY):
        yy = TOP - k * .088
        block(.62, yy, BW, .062, BG if k else PROT["ycgB"], 1.0 if k else .85)
        ax.annotate("", xy=(.615, yy + .031), xytext=(.045 + BW, .70 + BH / 2),
                     arrowprops=dict(arrowstyle="-", color=GRID, lw=.6, shrinkA=1, shrinkB=1),
                     zorder=0)
    ax.text(.62 + BW / 2, TOP + .140, "every other protein", fontsize=6.4, color=INK,
             fontweight="bold", ha="center")
    ax.text(.62 + BW / 2, TOP + .095, f"{len(d):,} proteins", fontsize=5.9, color=MUTED,
             ha="center")
    ax.text(.755, TOP - NY * .088 + .030, "⋮", fontsize=9, color=MUTED, ha="center")
    ax.text(.62 + BW + .02, TOP + .031, "YcgB", fontsize=6.0, color=PROT["ycgB"],
             fontweight="bold", ha="left", va="center")


def panel_scatter(ax, lab):
    """Co-evolution against induction: x is the distance to the idealised induction template of Figure 1, y the normalised
    co-evolution with YeaG. Dashed lines: the 99th percentile of co-evolution and the 1st percentile of distance.
    Returns the number of proteins, the Spearman correlation and the two percentiles."""
    DIST = pd.read_csv(paths.need(paths.intermediate("template_distance_all_proteins.csv")))
    DIST.columns = ["gene", "dist"]
    cj = d.merge(DIST, left_on=d.gene.str.lower(), right_on=DIST.gene.str.lower(),
                 suffixes=("", "_d"))
    D01 = cj.dist.quantile(.01)
    rho_ind = cj.local_z.corr(cj.dist, method="spearman")

    ax.scatter(cj.dist, cj.local_z, s=1.3, c=BG, lw=0, rasterized=True)
    ax.axhline(Q99, color=GRID, lw=.8, ls=(0, (3, 2)), zorder=1)
    ax.axvline(D01, color=GRID, lw=.8, ls=(0, (3, 2)), zorder=1)
    for g in PARTNERS:
        r = cj[cj.gene == g].iloc[0]
        ax.scatter(r.dist, r.local_z, s=22, facecolor=PROT[g], edgecolor="white", lw=.7,
                    zorder=5)
        ax.annotate(P(g), (r.dist, r.local_z), textcoords="offset points",
                     xytext=(9, 3) if g == "ycgB" else (9, -6), fontsize=6.2, color=PROT[g],
                     fontweight="bold", va="center")
    ax.set_xlim(0, cj.dist.max() * 1.02)
    ax.set_ylim(cj.local_z.min() * 1.05, cj.local_z.max() * 1.12)
    ax.set_xlabel("Distance to the induction template (log$_2$ RMS)", fontsize=7.2, color=INK)
    ax.set_ylabel("Normalized co-evolution with YeaG", fontsize=7.2, color=INK)
    # Two sets of open circles with labels:
    #   left leaders   the six proteins deepest into the tail on whichever axis they are WEAKER on (column
    #                  `joint` of the class table).
    #   right leaders  the highest on y alone, which are NOT co-induced (57-75th percentile).
    CL = pd.read_csv(paths.need(paths.intermediate("coev_with_class.tsv")), sep="\t")
    PLT = CL[CL.dist.notna()]
    EXT = list(PLT[~PLT.screened].nlargest(6, "joint").gene)
    TOPY = [g for g in PLT.nlargest(7, "local_z").gene if g not in PARTNERS][:5]

    def mark(genes, x, y0, dy, ha, marker="o"):
        sub = PLT[PLT.gene.isin(genes)].sort_values("local_z", ascending=False)
        ax.scatter(sub.dist, sub.local_z, s=20 if marker == "o" else 22, facecolor="none",
                    edgecolor=MUTED, lw=.9, marker=marker, zorder=4)
        for k, (_, r) in enumerate(sub.iterrows()):
            ax.annotate(P(r.gene), (r.dist, r.local_z), xytext=(x, y0 - k * dy), textcoords="data",
                         fontsize=5.7, color=MUTED, ha=ha, va="center",
                         arrowprops=dict(arrowstyle="-", color=GRID, lw=.6, shrinkA=1, shrinkB=2))

    mark(EXT, .08, 6.15, .66, "left")
    mark(TOPY, 4.45, 6.15, .70, "left")
    tidy(ax)
    title(ax, lab, f"Co-evolution against induction, {len(cj):,} proteins")
    return dict(n=int(len(cj)), rho=round(float(rho_ind), 3), Q99=round(float(Q99), 2), D01=round(float(D01), 2))


def panel_induction(ax, lab):
    """Induction of the three proteins: fold change over the pre-onset baseline (geometric mean of the six timepoints
    3-5.75 h, the baseline of Fig. 1B; the 6.0 h sample is left out because the Ntr response has begun), on a log axis.
    Line: the replicate-averaged matrix of the Figure 1 build. Ribbon: +/- 1 SEM of the per-replicate log2 fold change,
    replicates rebuilt exactly as the Figure 1 build makes them. Returns the highest fold, its time and the fold at 24 h."""
    TRJ = pd.read_csv(paths.need(paths.intermediate("fig1_trajectories_A1_k5.csv"))).rename(
        columns={"Gene Symbol": "gene"}).set_index("gene")
    TCOL = [c for c in TRJ.columns if c != "cluster"]
    TT = np.array([float(c) for c in TCOL])
    PRE = TT < 6.0
    assert PRE.sum() == 6 and TT[PRE].max() == 5.75

    def rownorm(l):
        lin = 2 ** l
        return np.log2(lin.div(lin.mean(1), axis=0))
    reps = LP.load_all(min_sn=100)
    common = sorted(set.intersection(*[set(v.index) for v in reps.values()]))
    LREP = {}
    for k, v in reps.items():
        l = LP.relative(v.loc[common])
        for _ in range(2):
            l = rownorm(l.sub(l.median(0), axis=1))
        l.columns = TCOL
        LREP[k] = l
    XR = sum(LREP.values()) / len(LREP)
    for _ in range(2):
        XR = rownorm(XR.sub(XR.median(0), axis=1))
    # guard: the rebuilt replicate average IS the matrix Figure 1 plots
    _dev = (XR.loc[TRJ.index, TCOL] - TRJ[TCOL]).abs().to_numpy().max()
    assert len(LREP) == 3 and _dev < 1e-6, _dev

    out = {}
    for g in ("yeaG", "yeaH", "ycgB"):
        mu = TRJ.loc[g, TCOL].to_numpy(float)
        f = mu - mu[PRE].mean()
        fr = np.array([(l.loc[g].to_numpy(float) - l.loc[g].to_numpy(float)[PRE].mean()) for l in LREP.values()])
        se = fr.std(axis=0, ddof=1) / np.sqrt(len(fr))
        ax.fill_between(TT, 2 ** (f - se), 2 ** (f + se), color=PROT[g], alpha=.22, lw=0)
        ax.plot(TT, 2 ** f, color=PROT[g], lw=1.7, label=P(g), zorder=3)
        out[P(g)] = dict(max_fold=round(float(2 ** f.max()), 2), at_h=float(TT[f.argmax()]),
                         fold_24h=round(float(2 ** f[-1]), 2))
    ax.set_yscale("log"); ax.set_ylim(.6, 30)
    ax.set_yticks([1, 2, 5, 10, 20]); ax.set_yticklabels(["1", "2", "5", "10", "20"])
    ax.minorticks_off()
    ax.axvline(ONSET, color=MUTED, lw=.8, ls=(0, (3, 2)))
    ax.axhline(1, color=GRID, lw=.8, zorder=0)
    ax.set_xlabel("Time (h)", fontsize=7.2, color=INK)
    ax.set_ylabel("Fold change over pre-onset baseline", fontsize=7.2, color=INK)
    ax.legend(fontsize=6.8, frameon=False, loc="lower right", handlelength=1.3, labelspacing=.35)
    tidy(ax)
    title(ax, lab, "Induction time course")
    return out


def panel_beta_galactosidase(ax, lab):
    """Beta-galactosidase induction, from load_miller (code/common), as a percentage of the wild type of the same experiment.
    Of the three experiments in which a partner deletion was assayed, the panel shows the one that carried all three
    deletions side by side; bar = mean of the three technical replicates, error bar = their SD. Returns mean and SD."""
    bg = load_miller.load()
    ORDER = ["WT", "ΔyeaG", "ΔyeaH", "ΔycgB"]
    ECOL = {"WT": INK, "ΔyeaG": PROT["yeaG"], "ΔyeaH": PROT["yeaH"], "ΔycgB": PROT["ycgB"]}
    DAYS = sorted(set(bg[bg.strain.isin(["ΔyeaH", "ΔycgB"])].exp))
    assert len(DAYS) == 3, DAYS
    bg = bg[bg.exp.isin(DAYS)]
    bg = bg[bg.strain.isin(ORDER)]
    ONE = "2026-04-07"
    sub = bg[bg.exp == ONE].set_index("strain").loc[ORDER]
    assert len(sub) == 4 and (sub.n_wells == 3).all()
    ax.bar(range(4), sub.pct_wt, yerr=sub.sd_wells_pct, color=[ECOL[s_] for s_ in ORDER], width=.62,
            error_kw=dict(ecolor=MUTED, lw=.9, capsize=2.2, capthick=.9))
    out = {s_: [round(float(sub.pct_wt[s_]), 1), round(float(sub.sd_wells_pct[s_]), 1)] for s_ in ORDER}
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels(["Wild\ntype", r"$\Delta$$\it{yeaG}$", r"$\Delta$$\it{yeaH}$", r"$\Delta$$\it{ycgB}$"], fontsize=6.8)
    for t, s_ in zip(ax.get_xticklabels(), ORDER): t.set_color(ECOL[s_])
    ax.set_xlim(-.6, len(ORDER) - .4); ax.set_ylim(0, 110)
    ax.set_ylabel("% of wild type", fontsize=7.2, color=INK)
    ax.tick_params(axis="x", length=0); tidy(ax)
    title(ax, lab, "β-galactosidase induction")
    return out


def density50(ax, x, y, color, lw):
    """The outline of the 2024 survey: contour enclosing 50 % of the probability mass of a two-dimensional kernel density
    (scipy gaussian_kde, Scott bandwidth, grid 0-8 h in 0.025 h steps) and a dot at the density maximum."""
    from scipy.stats import gaussian_kde
    g = np.linspace(0, 8, 321); XX, YY = np.meshgrid(g, g)
    Z = gaussian_kde(np.vstack([x, y]))(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
    z = np.sort(Z.ravel())[::-1]; level = z[np.searchsorted(np.cumsum(z) / z.sum(), 0.5)]
    ax.contour(XX, YY, Z, levels=[level], colors=[color], linewidths=lw, zorder=5)
    i = np.unravel_index(Z.argmax(), Z.shape); return float(XX[i]), float(YY[i])


def panel_half_lives(ax1, ax2, lab, key_anchor):
    """Chemostat half-lives, drawn from the table, in the design of Figure 3B-E: grey points, per compartment the contour
    enclosing 50 % of the probability mass and a dot at the density maximum (the sequence-feature localisation of
    Figure 5A), diagonal and the 6 h dilution limit dashed. key_anchor: where the key hangs, in the coordinates of ax1.
    Returns the numbers of proteins and the density maxima."""
    COL = {"cytoplasm": "#e8000b", "membrane": "#00c000", "periplasm / exported": "#1010e0"}
    SHORT = {"cytoplasm": "cytoplasm", "membrane": "membrane", "periplasm / exported": "periplasm"}
    HL = pd.read_csv(paths.need(paths.intermediate("fig3_halflives_by_strain.tsv")), sep="\t")
    out = {}
    for i, (ax, ys, yl) in enumerate(((ax1, "dyeaH", r"$\Delta$$\it{yeaH}$ (h)"), (ax2, "dycgB", r"$\Delta$$\it{ycgB}$ (h)"))):
        sub = HL.dropna(subset=["WT", ys])
        DASH = (0, (6, 4))
        ax.plot([0, 8], [0, 8], ls=DASH, color="0.15", lw=.9, zorder=2)
        ax.axhline(6, ls=DASH, color="0.15", lw=.9, zorder=2); ax.axvline(6, ls=DASH, color="0.15", lw=.9, zorder=2)
        ax.scatter(sub.WT, sub[ys], s=4, facecolor="0.72", edgecolor="0.45", linewidth=.25, alpha=.75,
                   zorder=3, rasterized=True)
        _modes = {}
        for c in ("cytoplasm", "periplasm / exported", "membrane"):
            q = sub[sub.compartment == c]
            if len(q) >= 8:
                _m = density50(ax, q.WT.values, q[ys].values, COL[c], 2.0); _modes[SHORT[c]] = [round(_m[0], 2), round(_m[1], 2)]
                ax.scatter([_m[0]], [_m[1]], s=40, marker="o", facecolor=COL[c], edgecolor="white", linewidth=1.0, zorder=7)
        ax.set_xlim(0, 8); ax.set_ylim(0, 8); ax.set_aspect("equal", adjustable="box", anchor="N")
        ax.set_xticks([0, 2, 4, 6, 8]); ax.set_yticks([0, 2, 4, 6, 8])
        ax.set_xlabel("Wild type (h)", fontsize=7.2, color=INK); ax.set_ylabel(yl, fontsize=7.2, color=INK, labelpad=2)
        ax.tick_params(labelsize=6.6, colors=MUTED)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        out[ys] = dict(n=int(len(sub)), **{SHORT[c]: int((sub.compartment == c).sum()) for c in COL})
        out[ys]["density_maximum_x_y"] = _modes
        if i == 0:
            title(ax, lab, "Apparent half-lives without YeaH or YcgB")
            ax.legend(handles=[plt.Line2D([], [], color=COL[c], lw=2.0, label=SHORT[c]) for c in ("cytoplasm", "membrane", "periplasm / exported")],
                      fontsize=6.0, loc="upper center", bbox_to_anchor=key_anchor, ncol=3, frameon=False, handlelength=1.5,
                      columnspacing=1.2, borderaxespad=0)   # one line below the two panels
    return out


def panel_complex(ax, lab):
    """The YcgB-YeaH co-complex, rendered with PyMOL from the AlphaFold 3 model (an external step; the images are in
    assets/figure4/); YeaH's contact region solid, the rest pale. The marker image gives the places of the two names."""
    cj_img = mpimg.imread(paths.asset("figure4", "ycgB_yeaH_complex_cartoon.png"))
    cj_mk = mpimg.imread(paths.asset("figure4", "ycgB_yeaH_complex_marker.png"))
    _ys, _xs = np.nonzero(cj_img[..., 3] > .02)
    _p = 16
    cj_img = cj_img[max(_ys.min()-_p, 0):_ys.max()+_p, max(_xs.min()-_p, 0):_xs.max()+_p]
    cj_mk = cj_mk[max(_ys.min()-_p, 0):_ys.max()+_p, max(_xs.min()-_p, 0):_xs.max()+_p]
    _h, _w = cj_img.shape[:2]
    _pos = {}
    for _n, _c in (("ycgB", [1, 0, 0]), ("yeaH", [0, 1, 0]), ("iface", [0, 0, 1])):
        _hit = (np.abs(cj_mk[..., :3] - np.array(_c)).sum(-1) < .35) & (cj_mk[..., 3] > .5)
        _yy, _xx = np.nonzero(_hit)
        _pos[_n] = (_xx.mean()/_w, _yy.mean()/_h)
    ax.axis("off")
    ax.set_xlim(0, _w); ax.set_ylim(_h, 0); ax.set_aspect("equal", adjustable="box", anchor="NW")   # at the left of its slot, so that the title stays inside the figure
    ax.imshow(cj_img, interpolation="bilinear", zorder=1)
    title(ax, lab, "YcgB–YeaH heterodimer")
    for _k, _t, _col in (("ycgB", "YcgB", PROT["ycgB"]), ("yeaH", "YeaH", PROT["yeaH"])):
        _fx, _fy = _pos[_k]
        ax.text(_w * _fx, _h * _fy, _t, fontsize=7.0, color=_col, fontweight="bold", ha="center",
                 va="center", zorder=6, path_effects=[pe.withStroke(linewidth=2.4, foreground="white")])


# =====================================================================================================================
# the panels of Supplementary Fig. S2
# =====================================================================================================================
def panel_alignment_example(ax, lab):
    """The concrete example: the species-paired alignments of YeaG and YcgB around the column pair with the highest
    mutual information."""
    M = json.load(open(paths.data("coevolution", "msa_panel.json")))
    ROWS = M["rows"][:11]
    ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    title(ax, lab, "YeaG and YcgB alignments, positions 317 and 73")

    Y0, DY, DX = .84, .057, .0385
    BX = {"yeaG": .225, "ycgB": .635}
    TRIM = 1                                  # drop one column each side of the stored window
    HIT = {g: ROWS[0][f"{g}_hit"] - TRIM for g in ("yeaG", "ycgB")}
    WIN = {g: [r[g][TRIM:len(r[g]) - TRIM] for r in ROWS] for g in ("yeaG", "ycgB")}
    for g in ("yeaG", "ycgB"):
        n = len(WIN[g][0])
        ax.text(BX[g] + n * DX / 2, Y0 + .075, P(g), fontsize=7.0, color=PROT[g], fontweight="bold",
                 ha="center")
        ax.add_patch(Rectangle((BX[g] + HIT[g] * DX - .0135, Y0 - len(ROWS) * DY + .040),
                                DX * .95, len(ROWS) * DY - .004, facecolor=PROT[g], alpha=.13,
                                lw=0, zorder=0))
    for r, row in enumerate(ROWS):
        yy = Y0 - r * DY
        ax.text(.205, yy, row["species"], fontsize=5.0, color=MUTED, ha="right", va="center",
                 style="italic")
        for g in ("yeaG", "ycgB"):
            for c, ch in enumerate(WIN[g][r]):
                on = c == HIT[g]
                ax.text(BX[g] + c * DX, yy, ch, fontsize=5.8 if on else 5.4,
                         color=PROT[g] if on else FAINT, fontweight="bold" if on else "normal",
                         family="monospace", ha="center", va="center")
    for g, key in (("yeaG", "yeaG_col"), ("ycgB", "ycgB_col")):
        ax.text(BX[g] + len(WIN[g][0]) * DX / 2, Y0 - len(ROWS) * DY + .008,
                 f"position {M[key]}", fontsize=5.4, color=MUTED, ha="center")
    # the number of species, at the head of the block, where it labels the rows
    ax.text(.0, Y0 + .105, f"{len(ROWS)} of {M['n_species_common']:,} shared species",
             fontsize=5.4, color=INK, ha="left", va="center")


def panel_all_proteins(ax, lab):
    """Every protein: local_z, the depth- and length-normalised score. Raw excess is confounded with alignment depth
    (spearman -0.41) and length (-0.18), which filled its top ten with 66-186 aa proteins from the two shallowest depth
    deciles; local_z compares each protein only to its 300 nearest neighbours in (log depth, log length) and takes those
    to -0.055 and -0.015."""
    ax.hist(d.local_z, bins=np.linspace(d.local_z.min(), d.local_z.max() * 1.02, 90),
             color=BG, edgecolor="white", lw=.2)
    ax.set_yscale("log")
    ax.set_xlabel("Normalized co-evolution with YeaG", fontsize=7.2, color=INK)
    ax.set_ylabel("Proteins", fontsize=7.2, color=INK)
    ax.axvline(Q99, color=MUTED, lw=.8, ls=(0, (3, 2)))
    ax.text(Q99, ax.get_ylim()[1] * .62, " 99th percentile", fontsize=6.0, color=MUTED, va="top")
    for g, dy in zip(PARTNERS, (76, 30)):
        r = d[d.gene == g].iloc[0]
        ax.annotate(f"{P(g)}  rank {int(r.nrank)}", xy=(r.local_z, 1.15), xytext=(-9, dy),
                     textcoords="offset points", fontsize=6.6, color=PROT[g], fontweight="bold",
                     ha="right", va="center",
                     arrowprops=dict(arrowstyle="-|>", color=PROT[g], lw=.9,
                                     mutation_scale=7, shrinkB=1))
    tidy(ax)
    title(ax, lab, f"Co-evolution with YeaG, all {len(d):,} proteins")


def panel_top_ten(ax, lab):
    """The ten highest-scoring proteins, with the gap between the second and the third."""
    top = d.nsmallest(10, "nrank").iloc[::-1]
    y = np.arange(len(top))
    ax.barh(y, top.local_z, color=[PROT.get(g, FAINT) for g in top.gene], height=.68)
    ax.set_yticks(y); ax.set_yticklabels([P(g) for g in top.gene], fontsize=7.0)
    for t, g in zip(ax.get_yticklabels(), top.gene):
        t.set_color(PROT.get(g, INK)); t.set_fontweight("bold" if g in PROT else "normal")
    for i_, (v, g) in enumerate(zip(top.local_z, top.gene)):
        ax.text(v + .12, i_, f"{v:.1f}", fontsize=6.2, va="center", color=PROT.get(g, MUTED),
                 fontweight="bold" if g in PROT else "normal")
    gap_lo, gap_hi = top.local_z.iloc[-3], top.local_z.iloc[-2]
    ax.annotate("", xy=(gap_lo, -.75), xytext=(gap_hi, -.75),
                 arrowprops=dict(arrowstyle="<|-|>", color=MUTED, lw=.8, mutation_scale=7))
    ax.text((gap_lo + gap_hi) / 2, -1.12, f"gap {gap_hi - gap_lo:.1f}", fontsize=6.1, color=MUTED,
             ha="center", va="center")
    for xv in (gap_hi, gap_lo):                                                  # guides from the arrow to the lower edge of the
        ax.plot([xv, xv], [-.75, -.34], color=GRID, lw=.7, ls=(0, (2, 2)), zorder=0)   # lowest bar: they cross no value label
    ax.set_xlim(0, top.local_z.max() * 1.24); ax.set_ylim(-1.5, len(top) - .4)
    ax.set_xlabel("Normalized co-evolution with YeaG", fontsize=7.2, color=INK)
    ax.tick_params(axis="y", length=0); tidy(ax)
    title(ax, lab, "The 10 highest-scoring proteins")


def panel_module_levels(ax, lab):
    """YeaG, YeaH and YcgB in the deletion strains, label-free knockout set: points, the three runs of a strain; bars,
    their mean. Returns the mean fold of wild type per strain and protein (the folds of the text are asserted)."""
    ML = pd.read_csv(paths.need(paths.intermediate("module_levels_per_run.csv")))
    KO_ORDER = [("WT_N", None, "Wild\ntype"), ("dyeaG_N", "yeaG", r"$\Delta$$\it{yeaG}$"), ("dyeaH_N", "yeaH", r"$\Delta$$\it{yeaH}$"), ("dycgB_N", "ycgB", r"$\Delta$$\it{ycgB}$")]
    GENES = ["yeaG", "yeaH", "ycgB"]
    out = {}
    ax.axhline(0, color=GRID, lw=.9, zorder=1)
    for gi, (grp, gone, _lab) in enumerate(KO_ORDER):
        for k, g in enumerate(GENES):
            if g == gone: continue                                         # the deleted protein of the strain is not drawn
            v = ML[(ML.group == grp) & (ML.gene == g)].log2_vs_WT.values; assert len(v) == 3, (grp, g, len(v))
            x = gi + (k - 1) * .25
            ax.scatter(x + np.array([-.055, 0, .055]), v, s=11, facecolor=PROT[g], edgecolor="white", lw=.4, zorder=4)
            ax.plot([x - .10, x + .10], [v.mean()] * 2, color=PROT[g], lw=1.5, zorder=3)
            out[f"{grp}:{g}"] = round(float(2 ** v.mean()), 2)
    _exp = {"dyeaH_N:yeaG": 1.38, "dycgB_N:yeaG": 1.74, "dycgB_N:yeaH": .41, "dyeaH_N:ycgB": .59, "dyeaG_N:yeaH": .74, "dyeaG_N:ycgB": .66}
    for _k, _v in _exp.items(): assert abs(out[_k] - _v) < .011, (_k, out[_k], _v)     # the folds of the text
    ax.set_xticks(range(4)); ax.set_xticklabels([l for *_, l in KO_ORDER], fontsize=6.8, color=MUTED)
    ax.set_xlim(-.55, 3.55); ax.set_ylim(-2.1, 2.45); ax.set_yticks([-2, -1, 0, 1, 2]); ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.set_ylabel("Protein level (fold of wild type)", fontsize=7.2, color=INK)
    ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=3.6, markerfacecolor=PROT[g], markeredgecolor="none", label=P(g)) for g in GENES],
               fontsize=6.0, frameon=False, loc="upper center", ncol=3, columnspacing=.7, handletextpad=.05, borderaxespad=.1)
    ax.tick_params(axis="x", length=0); tidy(ax)
    title(ax, lab, "Module protein levels")
    return out


# =====================================================================================================================
# layout: slots of a reference grid, set on the pixel grid of the PNG (250 dpi)
# =====================================================================================================================
# The reference grid is a canvas 10.6 in wide with three rows of 2.30, 2.10 and 1.86 in: row 1 in three slots (6, 10 and 8
# of 24 columns), row 2 in three slots (.88 : 1.34 : 1.02), row 3 in four slots (.92 : 1 : 1 : 1.25). A panel is drawn
# either in a slot of this grid, moved by a whole number of pixels, or in a box given in inches and rounded to whole
# pixels; the height of a canvas differs from that of the reference grid by a whole number of pixels. Rectangles are
# (x0, y0, width, height) in pixels from the lower left corner.
GRID_W, GRID_LEFT, GRID_RIGHT, GRID_TOP, GRID_BOTTOM, GRID_HSPACE, GRID_WSPACE, GRID_NCOL = 10.6, .052, .985, .962, .058, .44, .20, 24
GRID_ROWS = [2.30, 2.10, 1.86]
GRID_H = sum(GRID_ROWS) * (1 + GRID_HSPACE * 2 / 3) / (GRID_TOP - GRID_BOTTOM)
GRID_WPX, GRID_HPX = GRID_W * DPI, GRID_H * DPI


def grid_slots():
    f = plt.figure(figsize=(GRID_W, GRID_H))
    gs = GridSpec(3, GRID_NCOL, figure=f, height_ratios=GRID_ROWS, hspace=GRID_HSPACE, wspace=GRID_WSPACE,
                  left=GRID_LEFT, right=GRID_RIGHT, top=GRID_TOP, bottom=GRID_BOTTOM)
    row2 = gs[1, :].subgridspec(1, 3, wspace=.30, width_ratios=[.88, 1.34, 1.02])
    row3 = gs[2, :].subgridspec(1, 4, wspace=.40, width_ratios=[.92, 1, 1, 1.25])
    spec = {"row1_left": gs[0, :6], "row1_middle": gs[0, 6:16], "row1_right": gs[0, 16:],
            "row2_middle": row2[1], "row2_right": row2[2],
            "row3_first": row3[0], "row3_second": row3[1], "row3_third": row3[2], "row3_fourth": row3[3]}
    slots = {}
    for k, s in spec.items():
        b = s.get_position(f); slots[k] = (b.x0 * GRID_WPX, b.y0 * GRID_HPX, b.width * GRID_WPX, b.height * GRID_HPX)
    plt.close(f)
    return slots


SLOT = grid_slots()
LEFT_IN = SLOT["row1_left"][0] / DPI                                             # left edge of the first panel of a row
RIGHT_IN = (SLOT["row1_right"][0] + SLOT["row1_right"][2]) / DPI                 # right edge of the last panel of a row
RMARG_IN = GRID_W - RIGHT_IN
TOP_IN = (GRID_HPX - SLOT["row1_left"][1] - SLOT["row1_left"][3]) / DPI          # top edge of row 1 below the top of the canvas
BOT_IN = SLOT["row3_first"][1] / DPI                                             # lower edge of the last row above the bottom of the canvas
GAP_IN = (SLOT["row1_left"][1] - SLOT["row2_middle"][1] - SLOT["row2_middle"][3]) / DPI   # gap between two rows
H_ROW2, H_ROW3 = SLOT["row2_middle"][3] / DPI, SLOT["row3_first"][3] / DPI       # 2.10 and 1.86 in
KEY_DROP_PX = 88.58288154508539                                                  # the key of the half-life panels hangs 0.354 in below them


class Canvas:
    """A figure of the width of the reference grid whose height differs from that of the grid by a whole number of pixels.
    x and top are given in inches from the left and the top edge of the block of panels; a block that is narrower than
    the canvas (block_w_in) stands in its middle."""
    def __init__(self, h_in, block_w_in=None):
        self.H = GRID_HPX - int(round(GRID_HPX - h_in * DPI)); self.W = GRID_WPX
        self.x_off = 0 if block_w_in is None else int(round((GRID_WPX - block_w_in * DPI) / 2))
        self.fig = plt.figure(figsize=(GRID_W, self.H / DPI))
        self.h_in, self.w_in = self.H / DPI, self.W / DPI

    def slot(self, key, top, x=None):
        """The slot `key` of the reference grid at its own size, moved by a whole number of pixels."""
        x0, y0, w, h = SLOT[key]
        kx = self.x_off + (0 if x is None else int(round(x * DPI - x0)))
        ky = int(round(self.H - top * DPI - h - y0))
        return (x0 + kx, y0 + ky, w, h)

    def box(self, x, top, w, h):
        return (round(x * DPI) + self.x_off, self.H - round((top + h) * DPI), round(w * DPI), round(h * DPI))

    def axes(self, rect):
        x0, y0, w, h = rect
        return self.fig.add_axes([x0 / self.W, y0 / self.H, w / self.W, h / self.H])


def key_anchor(rect1, rect2):
    """Anchor of the key of the half-life panels in the coordinates of the first panel: midway between the two panels,
    KEY_DROP_PX below them."""
    (xa, _, wa, ha), (xb, _, wb, _) = rect1, rect2
    side = min(wa, ha)                                            # the panel is a square at the top of its slot
    return (.5 + ((xb + wb / 2) - (xa + wa / 2)) / (2 * side), -KEY_DROP_PX / side)


def check_titles_and_edges(fig):
    """Check: no two panel titles overlap, and nothing is cut by the edge of the figure."""
    fig.canvas.draw(); _r = fig.canvas.get_renderer()
    _tt = [(a.get_title(loc="left"), a.title if a.get_title(loc="left") == "" else a._left_title) for a in fig.axes]
    _tb = [(t, o.get_window_extent(_r)) for t, o in _tt if t]
    _clash = [(a, b) for i_, (a, ba) in enumerate(_tb) for b, bb in _tb[i_ + 1:] if ba.overlaps(bb)]
    print("titles:", [t for t, _ in _tb]); print("overlapping titles:", _clash)
    assert not _clash, _clash
    for a in fig.axes:
        _b = a.get_tightbbox(_r)
        assert _b.x0 >= 0 and _b.y0 >= 0 and _b.x1 <= fig.bbox.width and _b.y1 <= fig.bbox.height, (a.get_title(loc="left"), _b)
    print("nothing is cut by the edge of the figure")
