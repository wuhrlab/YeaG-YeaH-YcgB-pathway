"""Active degradation rates per protein and run with the dilution rate estimated in each run (used for Supplementary Fig. S3B).

k_deg = max(0, ln2/t12 - D_run), D_run = ln2 / (log-median t12, in THAT run, of the proteins that are not degraded in the
wild type of the earlier survey: mean wild-type rate below 0.005 per h at a 6 h dilution, both replicates present).
Conservative: removes any dilution mismatch between chemostats, and also any genuine effect of the strain on
the reference set, so the stabilisation it reports is a lower bound.

Reads   data/processed/chemostat_half_lives/per_run/*.csv, output/intermediate/gupta_Nlim6_halflives_by_strain_rep.csv
Writes  output/intermediate/per_protein_kdeg_lab_and_gupta_empiricalD.csv, output/intermediate/empirical_dilution_per_run.csv
"""
import numpy as np, pandas as pd, glob, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
pd.set_option("display.width", 250); LN2 = np.log(2); D0 = LN2 / 6
LAB = paths.data("chemostat_half_lives", "per_run")
g = pd.read_csv(paths.need(paths.intermediate("gupta_Nlim6_halflives_by_strain_rep.csv")))
g["g"] = g["gene"].astype(str).str.split(r"[;\s,/]+").str[0].str.lower(); g = g.drop_duplicates("g").set_index("g")
kg0 = (LN2 / g[["WT_t12_rep1", "WT_t12_rep2"]]).sub(D0).clip(lower=0).mean(axis=1)
STABLE = set(kg0.index[(kg0 < 0.005) & g[["WT_t12_rep1", "WT_t12_rep2"]].notna().all(axis=1)])


def D_of(t):
    s = t[(t > 0) & t.index.isin(STABLE)]
    return LN2 / np.exp(np.log(s).median()), len(s)


def kdeg(t, D):
    k = LN2 / t - D
    k = k.mask(t.notna() & (t <= 0), 0.0)
    return k.clip(lower=0.0)


T = {}
for f in sorted(glob.glob(f"{LAB}/*.csv")):
    m = re.match(r"(.+)_Rep(\d)\.csv", os.path.basename(f)); name = f"L_{m.group(1).replace('D-', 'd')}_{m.group(2)}"
    x = pd.read_csv(f); x["g"] = x["Gene Symbol"].astype(str).str.lower(); x = x[~x["g"].str.startswith("ecdh10b")]
    T[name] = pd.Series(pd.to_numeric(x["Half_life_hrs"], errors="coerce").values, index=x["g"].values).groupby(level=0).median()
for s in ["WT", "clpP", "lon", "hslV", "TKO", "smpB"]:
    for r in (1, 2):
        T[f"G_{s}_{r}"] = g[f"{s}_t12_rep{r}"]
idx = g.index
K = pd.DataFrame(index=idx); Dtab = []
for name, t in T.items():
    t = t.reindex(idx); D, n = D_of(t); K[name] = kdeg(t, D); Dtab.append((name, D, LN2 / D, n))
K["conc"] = g["conc_M"]
Dtab = pd.DataFrame(Dtab, columns=["run", "D_run", "T_d_h", "n_stable"])
print(f"reference proteins (not degraded in the wild type of the earlier survey): {len(STABLE)}")
print("empirical dilution per run:\n" + Dtab.round(4).to_string(index=False)); Dtab.to_csv(paths.intermediate("empirical_dilution_per_run.csv"), index=False)
K.to_csv(paths.intermediate("per_protein_kdeg_lab_and_gupta_empiricalD.csv"))
