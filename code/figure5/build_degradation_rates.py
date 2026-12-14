"""Active degradation rates per protein, strain and replicate: this study and the earlier survey (Gupta et al. 2024).

Reads   data/processed/chemostat_half_lives/per_run/*.csv   fitted half-lives of this study (total t1/2 in h, one file per
                                                            strain and replicate, gene symbols)
        output/intermediate/gupta_Nlim6_halflives_by_strain_rep.csv   half-lives and concentrations of the earlier survey
                                                            (build_gupta2024_halflife_table.py)
Writes  output/intermediate/per_protein_kdeg_lab_and_gupta_TD6_tmin0.csv   columns G_<strain>_<rep> (earlier survey),
                                                            L_<strain>_<rep> (this study), conc

k_deg = max(0, ln2/t12 - ln2/T_doubling).  Join on gene symbol (lower case).
Optional arguments: doubling time in h (default 6) and a minimum |t12| in h (default 0, no filter); the paper uses the defaults.
"""
import sys, glob, os, re, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
TD = float(sys.argv[1]) if len(sys.argv) > 1 else 6.0
TMIN = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0        # optional: drop |t12| below this (h) as fit failures
D = np.log(2)/TD; LN2 = np.log(2)
LAB = paths.data("chemostat_half_lives", "per_run")
GUP = paths.need(paths.intermediate("gupta_Nlim6_halflives_by_strain_rep.csv"))
def kdeg(t): 
    t = pd.to_numeric(t, errors="coerce"); k = LN2/t - D
    k = k.mask(t.notna() & (t <= 0), 0.0)                     # negative t1/2 = positive slope = no degradation; NaN stays NaN
    return k.clip(lower=0.0)
# ---- lab strains
lab = {}
for f in sorted(glob.glob(f"{LAB}/*.csv")):
    m = re.match(r"(.+)_Rep(\d)\.csv", os.path.basename(f)); strain, rep = m.group(1).replace("D-", "d"), int(m.group(2))
    x = pd.read_csv(f); x["g"] = x["Gene Symbol"].astype(str).str.strip().str.lower()
    x = x[~x["g"].str.startswith("ecdh10b")]
    t = pd.to_numeric(x["Half_life_hrs"], errors="coerce")
    if TMIN > 0: t = t.where(t.abs() >= TMIN)
    lab[(strain, rep)] = pd.Series(t.values, index=x["g"].values).groupby(level=0).median()
strains = sorted({s for s, _ in lab}); print(f"lab strains: {strains}; dilution t1/2 = {TD} h (D = {D:.4f}/h)")
# ---- Gupta
g = pd.read_csv(GUP); g["g"] = g["gene"].astype(str).str.split(r"[;\s,/]+").str[0].str.lower(); g = g.drop_duplicates("g").set_index("g")
GS = ["WT", "clpP", "lon", "hslV", "TKO", "smpB"]
K = pd.DataFrame({f"G_{s}_{r}": kdeg(g[f"{s}_t12_rep{r}"]) for s in GS for r in (1, 2)}, index=g.index)
K["conc"] = g["conc_M"]
for (s, r), t in lab.items(): K[f"L_{s}_{r}"] = kdeg(t.reindex(K.index))
# ---- per-protein table
K.to_csv(paths.intermediate(f"per_protein_kdeg_lab_and_gupta_TD{TD:g}_tmin{TMIN:g}.csv"))
print("wrote", paths.intermediate(f"per_protein_kdeg_lab_and_gupta_TD{TD:g}_tmin{TMIN:g}.csv"), K.shape)
