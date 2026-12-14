"""Supplementary Fig. S3B and S3C. Each function draws one panel into the axes it is given and returns the table behind it
(column `panel`: "S3B" or "S3C"). Nothing is re-fitted.
  draw_knockout_runs (Supplementary Fig. S3B; a panel of Fig. 5 until 2026-12-10)
     degradation left in each protease knockout = active rate in the knockout run / mean active rate of the two wild-type runs, with the
     dilution rate measured in each run (output/intermediate/per_protein_kdeg_lab_and_gupta_empiricalD.csv). One marker per replicate run = median over
     the proteins of the set; bar = interquartile range over proteins in that run. The wild-type column is each wild-type run against the
     wild-type mean. Sets by the procedure of Fig. 5 (fig5_sets.tsv; strict tier), proteins measured in both experiments (fig5_survival.tsv).
  draw_survey_classes (Supplementary Fig. S3C; S3B until 2026-12-10)
     classes published in Gupta et al. 2024 (fig5_gupta_classes.tsv) against the yeaG deletion of the present chemostats: fraction of
     active degradation removed by the deletion (f_yeaG in fig5_sets.tsv), one point per protein, line = median, number = proteins. Values
     above 1.3 are drawn as open triangles at the top (5 of 250 proteins). The class "HslV only" (one protein) is not drawn.
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
INK, MUTED, FAINT, GRID = "#0b0b0b", "#52514e", "#9b9a95", "#e6e5e1"; YEAG, CANON, NEITHER = "#eda100", "#6a3d9a", "#9b9a95"
STRAINS = [("WT", "wild type"), ("clpP", "ΔclpP"), ("lon", "Δlon"), ("hslV", "ΔhslV"), ("TKO", "ΔclpP Δlon\nΔhslV")]
ORDER = [("Actively degrading in Tripple KO", "degrading in\nΔclpP Δlon ΔhslV"), ("Redundant", "redundant"), ("Additive", "additive"), ("ClpP only", "ClpP only"), ("Lon only", "Lon only")]
CAP = 1.3


def draw_knockout_runs(a, fs=1.0):
    sv = pd.read_csv(paths.need(paths.intermediate("fig5_survival.tsv")), sep="\t"); st = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").set_index("gl")
    sv["ty"] = sv.gl.map(st.tier_pooled).fillna("none"); sv["tc"] = sv.gl.map(st.tier_canon).fillna("none")
    SETS = [("YeaG, p < .05/.10", sv[sv.ty == "strict"].gl, YEAG), ("neither", sv[(sv.ty == "none") & (sv.tc == "none")].gl, NEITHER), ("canonical, p < .05/.10", sv[sv.tc == "strict"].gl, CANON)]
    e = pd.read_csv(paths.need(paths.intermediate("per_protein_kdeg_lab_and_gupta_empiricalD.csv"))).set_index("g"); e["WT"] = e[["G_WT_1", "G_WT_2"]].mean(axis=1); rows = []
    for si, (name, gl, col) in enumerate(SETS):
        d = e.reindex(gl); d = d[d.WT > 0]
        for xi, (ko, lab) in enumerate(STRAINS):
            for rep in (1, 2):
                r = (d[f"G_{ko}_{rep}"] / d.WT).dropna(); x = xi + (si - 1) * 0.25 + (rep - 1.5) * 0.09
                a.plot([x, x], [r.quantile(.25), r.quantile(.75)], color=col, lw=1.0, alpha=.55, solid_capstyle="butt", zorder=2)
                a.plot([x], [r.median()], marker="o" if rep == 1 else "s", ms=4.0 * fs, mfc=col if rep == 1 else "white", mec=col, mew=1.0, ls="", zorder=3)
                rows.append(dict(panel="S3B", set=name, n=len(r), strain=ko, replicate=rep, median=round(float(r.median()), 3), q25=round(float(r.quantile(.25)), 3), q75=round(float(r.quantile(.75)), 3)))
        a.plot([], [], marker="o", ms=4.0 * fs, color=col, ls="", label=f"{name} (n = {len(d)})")
    a.plot([], [], marker="o", ms=4.0 * fs, mfc=MUTED, mec=MUTED, ls="", label="replicate 1"); a.plot([], [], marker="s", ms=4.0 * fs, mfc="white", mec=MUTED, ls="", label="replicate 2")
    a.axhline(1, color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=1); a.axhline(0, color=GRID, lw=.8, zorder=1)
    a.set_xticks(range(len(STRAINS))); a.set_xticklabels([l for _, l in STRAINS], fontsize=6.6 * fs, style="italic"); a.get_xticklabels()[0].set_style("normal")
    a.set_ylabel("active degradation rate, knockout / wild type", fontsize=7 * fs, color=INK); a.set_ylim(-0.05, 1.9); a.set_yticks([0, .2, .4, .6, .8, 1.0, 1.2, 1.4])
    a.legend(fontsize=5.9 * fs, frameon=False, loc="upper left", ncol=2, columnspacing=1.0, handletextpad=.3)
    return pd.DataFrame(rows)


def draw_survey_classes(b, fs=1.0):
    st = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").set_index("gl"); rows = []
    gc = pd.read_csv(paths.need(paths.intermediate("fig5_gupta_classes.tsv")), sep="\t").join(st[["f_yeaG"]], on="gl"); gc = gc[gc.f_yeaG.notna()]; rng = np.random.default_rng(0)
    for xi, (cls, lab) in enumerate(ORDER):
        v = gc[gc.cls == cls].f_yeaG; xs = xi + rng.uniform(-.24, .24, len(v)); hi = (v > CAP).values
        b.plot(xs[~hi], v[~hi], marker="o", ms=2.2 * fs, mfc=CANON if xi else YEAG, mec="none", alpha=.55, ls="", zorder=2)
        b.plot(xs[hi], [CAP + .05] * int(hi.sum()), marker="^", ms=2.6 * fs, mfc="white", mec=CANON if xi else YEAG, mew=.6, ls="", zorder=2)
        b.plot([xi - .32, xi + .32], [v.median()] * 2, color=INK, lw=1.4, zorder=3); b.text(xi, 1.47, f"{len(v)}", ha="center", fontsize=6.0 * fs, color=MUTED)
        rows.append(dict(panel="S3C", set=cls, n=len(v), strain="dyeaG", replicate=np.nan, median=round(float(v.median()), 3), q25=round(float(v.quantile(.25)), 3), q75=round(float(v.quantile(.75)), 3), n_above_cap=int(hi.sum())))
    b.set_xticks(range(len(ORDER))); b.set_xticklabels([l for _, l in ORDER], fontsize=6.2 * fs); b.set_ylim(-0.08, 1.56); b.set_yticks([0, .2, .4, .6, .8, 1.0, 1.2]); b.set_xlim(-.6, len(ORDER) - .4)
    b.set_ylabel("fraction of active degradation removed by ΔyeaG", fontsize=7 * fs, color=INK)
    return pd.DataFrame(rows)
