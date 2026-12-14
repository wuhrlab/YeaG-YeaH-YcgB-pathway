"""Substrate tests for BOTH datasets by ONE procedure: the criteria of the earlier survey (Gupta et al. 2024), repeated
exactly on the earlier survey (wild type against the protease knockouts) and on this study (wild type against dyeaG,
dyeaH, dycgB and the three pooled as six replicates of one perturbation, "pathway").

THE PROCEDURE (Gupta et al. 2024, Supplementary Information, sections "actively degraded" and
"Assigning substrates to proteases"; Fig. 2B and Fig. 3A/C legends):

  1. CONFIDENTLY DEGRADING in wild type. H0: T1/2 = 6 h (dilution only at a 6 h doubling),
     H1: T1/2 < 6 h. t = (xbar - 6) / sqrt(s^2 / 2) over the two replicates, one-tailed,
     p < 0.05. df = 1; that reproduces the published "43 %" as 1002 of 2348 quantified.
  2. CONFIDENTLY STABILIZED in a knockout. H0: T1/2,WT = T1/2,KO, H1: T1/2,WT < T1/2,KO.
     t = (xbar_KO - xbar_WT) / sqrt((s_WT^2 + s_KO^2) / 2), one-tailed, p < 0.10. That is the
     pooled-variance two-sample t; with the three pathway strains pooled as replicates it is
     the same statistic with the pooled variance over six knockout values.
  3. Contributions are computed ON RATES, k = ln2 / T1/2. Gain in stability from a knockout is
     dk = max(0, k_WT - k_KO), and the fraction of the protein's ACTIVE degradation (k_WT - D)
     that the knockout removes is dk / (k_WT - D). A single-protease substrate needs >= 60 %
     of the gain explained by that knockout. The additive / redundant classes of the survey need its four
     strains and are taken from its Table S2 as published.

Half-lives at or beyond the fit ceiling are set to it (8 h for the 6 h runs, the '*' values of the published table);
a non-positive half-life is a negative-rate fit, i.e. no degradation, and goes to the ceiling
too. Nothing is corrected for the small run-to-run differences in dilution rate, because the survey
did not correct either and the point is one procedure for both datasets.

POSITIVE CONTROL. Steps 1-2 re-run on the Table S1 replicates recover 197 of 197 of the published
canonical-class proteins (ClpP/Lon/HslV only, Additive, Redundant) and 303 of the 308 Table S2
proteins as confidently degrading; the five misses sit at p = 0.052-0.064.

Reads   data/external/gupta2024/MOESM4.xlsx (Table S1), MOESM5.xlsx (Table S2)
        data/processed/chemostat_half_lives/per_run/*.csv
Writes  output/intermediate/substrate_sets_gupta_criterion.csv   one row per gene, both datasets, every test and fraction
        output/intermediate/substrate_sets_gupta_criterion.json  the counts
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

LN2 = np.log(2); TD = 6.0; D = LN2 / TD; CEIL = 8.0
P_DEG, P_STAB, F_SINGLE = 0.05, 0.10, 0.60
LAB = paths.data("chemostat_half_lives", "per_run")


def p_degrading(reps):
    """Step 1. reps: (n, 2) half-lives. One-tailed t against 6 h, df = 1."""
    m, s = reps.mean(1), reps.std(1, ddof=1)
    return stats.t.sf((TD - m) / (s / np.sqrt(2)), df=1)


def p_stabilized(wt, ko):
    """Step 2. Pooled-variance one-tailed t, H1: KO half-life longer. Needs >= 2 per side."""
    wt, ko = [v for v in wt if pd.notna(v)], [v for v in ko if pd.notna(v)]
    if len(wt) < 2 or len(ko) < 2:
        return np.nan
    return stats.ttest_ind(ko, wt, equal_var=True, alternative="greater").pvalue


def frac_explained(t_wt, t_ko):
    """Step 3, on rates. Fraction of active degradation (k_WT - D) the knockout removes."""
    k_wt, k_ko = LN2 / t_wt, LN2 / t_ko
    act = k_wt - D
    return np.where(act > 0, np.clip(k_wt - k_ko, 0, None) / np.where(act > 0, act, 1), np.nan)


def ceiling(v):
    """The published table sets fits at the ceiling to it ('*'); a non-positive fit means no degradation."""
    v = pd.to_numeric(v, errors="coerce")
    return v.where((v > 0) | v.isna(), CEIL).clip(upper=CEIL)   # missing stays missing


# ---------------- Gupta 2024: Table S1 replicate half-lives, Table S2 classes ----------------
s1 = pd.read_excel(paths.external("gupta2024", "MOESM4.xlsx"), sheet_name="TableS1", header=3).dropna(axis=1, how="all")
s1.columns = [str(c) for c in s1.columns]
col = {"WT": (20, 21), "clpP": (26, 27), "lon": (29, 30), "hslV": (32, 33), "TKO": (35, 36)}
G = pd.DataFrame({"gl": s1[s1.columns[1]].astype(str).str.lower().str.strip()})
for k, (a, b) in col.items():
    G[f"{k}_1"] = ceiling(s1[s1.columns[a]].astype(str).str.rstrip("*"))
    G[f"{k}_2"] = ceiling(s1[s1.columns[b]].astype(str).str.rstrip("*"))
G = G.drop_duplicates("gl").set_index("gl")
s2 = pd.read_excel(paths.external("gupta2024", "MOESM5.xlsx"), sheet_name="TableS2", header=3).dropna(axis=1, how="all")
s2.columns = ["pid", "gene", "cls", "f_red", "f_clpP", "f_lon", "f_hslV", "f_unexp"]
s2 = s2[s2.gene.notna() & (s2.gene.astype(str) != "Gene name")]
s2["gl"] = s2.gene.astype(str).str.lower().str.strip()
G["S2_class"] = s2.drop_duplicates("gl").set_index("gl").cls.reindex(G.index)
CANON = {"ClpP only", "Lon only", "HslV only", "Additive", "Redundant"}

# ---------------- this study: per-replicate fits, same ceiling treatment ----------------
import glob, os, re
T = {}
for f in sorted(glob.glob(f"{LAB}/*.csv")):
    m = re.match(r"(.+)_Rep(\d)\.csv", os.path.basename(f))
    name = f"{m.group(1).replace('D-', 'd')}_{m.group(2)}"
    x = pd.read_csv(f)
    x["gl"] = x["Gene Symbol"].astype(str).str.lower()
    x = x[~x.gl.str.startswith("ecdh10b")]
    T[name] = pd.Series(ceiling(x.Half_life_hrs).values, index=x.gl.values).groupby(level=0).median()
L = pd.DataFrame(T)


# ---------------- one procedure, both datasets ----------------
def analyse(H, wt, kos):
    """H: half-lives by gene. wt: the two WT columns. kos: {name: replicate columns}."""
    out = pd.DataFrame(index=H.index)
    W = H[wt]
    out["n_wt"], out["t_wt"] = W.notna().sum(1), W.mean(1)
    both = W.notna().all(1)
    out["p_deg"] = np.nan
    out.loc[both, "p_deg"] = p_degrading(W[both].to_numpy())
    out["k_act"] = LN2 / out.t_wt - D                       # active degradation in WT
    deg = out.p_deg < P_DEG
    for name, cols in kos.items():
        K = H[cols]
        out[f"n_{name}"], out[f"t_{name}"] = K.notna().sum(1), K.mean(1)
        out[f"p_{name}"] = [p_stabilized(w, k) for w, k in zip(W.to_numpy(), K.to_numpy())]
        out[f"f_{name}"] = frac_explained(out.t_wt.to_numpy(), out[f"t_{name}"].to_numpy())
        out[f"stab_{name}"] = deg & (out[f"p_{name}"] < P_STAB)
        out[f"sub_{name}"] = out[f"stab_{name}"] & (out[f"f_{name}"] >= F_SINGLE)
    out["degrading"] = deg
    return out


g = analyse(G, ["WT_1", "WT_2"], {"TKO": ["TKO_1", "TKO_2"], "clpP": ["clpP_1", "clpP_2"],
                                  "lon": ["lon_1", "lon_2"], "hslV": ["hslV_1", "hslV_2"]})
g["S2_class"] = G.S2_class
g["S2_canonical"] = g.S2_class.isin(CANON)
six = ["dyeaG_1", "dyeaG_2", "dyeaH_1", "dyeaH_2", "dycgB_1", "dycgB_2"]
l = analyse(L, ["WT_1", "WT_2"], {"dyeaG": six[:2], "dyeaH": six[2:4], "dycgB": six[4:],
                                  "pathway": six})

# ---------------- positive control against the published tables ----------------
J = {}
gd = g[g.degrading]
J["gupta"] = {"quantified_WT_any_rep": int((g.n_wt > 0).sum()), "both_WT_reps": int((g.n_wt == 2).sum()),
              "degrading": int(g.degrading.sum()),
              "degrading_pct_of_quantified": round(100 * g.degrading.sum() / (g.n_wt > 0).sum(), 1),
              "S2_total": int(g.S2_class.notna().sum()), "S2_degrading": int((g.S2_class.notna() & g.degrading).sum()),
              "S2_canonical": int(g.S2_canonical.sum()),
              "S2_canonical_recovered_stab_TKO": int((g.S2_canonical & g.stab_TKO).sum()),
              "S2_canonical_recovered_sub_TKO": int((g.S2_canonical & g.sub_TKO).sum()),
              "stab_TKO": int(g.stab_TKO.sum()), "sub_TKO": int(g.sub_TKO.sum()),
              "still_degrading_TKO": int((g.degrading & ~g.sub_TKO).sum())}
all4 = gd[[f"n_{k}" for k in ("TKO", "clpP", "lon", "hslV")]].eq(2).all(1)
inS2 = gd.S2_class.notna()
J["gupta"]["S2_inclusion_diagnostic"] = {
    "rule": "confidently degrading AND both replicates in all four knockouts",
    "TP": int((all4 & inS2).sum()), "FP": int((all4 & ~inS2).sum()), "FN": int((~all4 & inS2).sum()),
    "S2_kact_min": round(float(gd.k_act[inS2].min()), 4), "S2_t_wt_max": round(float(gd.t_wt[inS2].max()), 2)}

J["lab"] = {"quantified_WT_any_rep": int((l.n_wt > 0).sum()), "both_WT_reps": int((l.n_wt == 2).sum()),
            "degrading": int(l.degrading.sum()),
            "degrading_pct_of_quantified": round(100 * l.degrading.sum() / (l.n_wt > 0).sum(), 1),
            "WT_rep_spearman": round(float(stats.spearmanr(L.WT_1, L.WT_2, nan_policy="omit").correlation), 2)}
for k in ("dyeaG", "dyeaH", "dycgB", "pathway"):
    J["lab"][k] = {"testable": int((l.degrading & l[f"p_{k}"].notna()).sum()),
                   "stabilized": int(l[f"stab_{k}"].sum()), "substrate_ge60pct": int(l[f"sub_{k}"].sum()),
                   "still_degrading": int((l.degrading & l[f"p_{k}"].notna() & ~l[f"sub_{k}"]).sum()),
                   "median_frac_explained_among_degrading": round(float(l[f"f_{k}"][l.degrading].median()), 2)}
J["lab"]["dyeaG_vs_pathway_overlap"] = int((l.sub_dyeaG & l.sub_pathway).sum())

both = g.add_prefix("G_").join(l.add_prefix("L_"), how="outer")
both.index.name = "gl"
both.to_csv(paths.intermediate("substrate_sets_gupta_criterion.csv"))
json.dump(J, open(paths.intermediate("substrate_sets_gupta_criterion.json"), "w"), indent=1)
print(json.dumps(J, indent=1))
print(f"\nwrote substrate_sets_gupta_criterion.csv ({len(both)} genes) and .json")
