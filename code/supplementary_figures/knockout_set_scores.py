"""Label-free knockout set (nitrogen-starved runs): run-level scores of the substrate sets of Figure 5, the shifts of every
strain against wild type, the matched null with a fixed seed, and the levels of the three module proteins.

usage: python -I -B code/supplementary_figures/knockout_set_scores.py [n_draws, default 20000]
Definitions:
  per protein with >= 2 wild-type values: log2 abundance minus the wild-type mean; score of a set in a run = median over the set minus
  the median over all such proteins; shift of a strain = mean score of its 3 runs minus mean score of the 3 wild-type runs; Welch t-test
  on the run scores (3 against 3). Null: sets drawn from proteins in neither class at either tier, matched to the strict set in deciles
  of wild-type abundance (this data set) or of wild-type half-life in the chemostats (t_L_WT in fig5_sets.tsv); one-sided empirical p.
  Gene lists are sorted and the seed is fixed, so the draws are reproducible; the number of draws is an argument.
Sets: strict = tier_pooled 'strict' (the YeaG-pathway substrates of the paper); relaxed tier = strict + 'loose' (proteins that pass
the criteria only with both p-values doubled); relaxed only = 'loose'; canonical strict (the canonical-protease substrates).
Module proteins: Welch test on the per-run log2 values against wild type, for runs with more than 4 precursors of the protein.
Reads   data/processed/knockout_dia/design.tsv, genes_maxlfq_unique_log2.csv (DIA-NN gene-level MaxLFQ from unique peptides, log2),
        precursors_q01.parquet (precursors at 1 % q-value); output/intermediate/fig5_sets.tsv (code/figure5)
Writes  output/intermediate/set_scores_by_run.csv (one row per run and set; read by plot_figure_S5.py)
        output/statistics/set_shifts_both_tiers.csv, matched_null_seeded.csv, module_levels_welch.csv
"""
import sys, numpy as np, pandas as pd
from scipy import stats
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
ND = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
d = pd.read_csv(paths.data("knockout_dia", "design.tsv"), sep="\t"); d = d[d.condition == "N"]; m = pd.read_csv(paths.data("knockout_dia", "genes_maxlfq_unique_log2.csv"), index_col=0)
low = {g.lower(): g for g in m.index}; f5 = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t"); f5["gene"] = f5.gl.map(low); f5n = f5.dropna(subset=["gene"]).set_index("gene")
SETS = {"YeaG strict": sorted(f5n.index[f5n.tier_pooled == "strict"]), "YeaG relaxed tier (strict + relaxed only)": sorted(f5n.index[f5n.tier_pooled.isin(["strict", "loose"])]),
        "YeaG relaxed only": sorted(f5n.index[f5n.tier_pooled == "loose"]), "canonical strict": sorted(f5n.index[f5n.tier_canon == "strict"])}
NULL = sorted(f5n.index[(f5n.tier_pooled == "none") & (f5n.tier_canon == "none")])
wt = list(d[d.group == "WT_N"].run); X = m[d.run]; X = X[X[wt].notna().sum(1) >= 2]; Y = X.sub(X[wt].mean(1), axis=0); allmed = Y.median()
GROUPS = [g for g in dict.fromkeys(d.group)]; runs_of = {g: list(d[d.group == g].run) for g in GROUPS}
print(f"N-starved runs {len(d)}; proteins with >= 2 wild-type values {len(X)}; groups {[(g, len(r)) for g, r in runs_of.items()]}")
rr, sr = [], []
for k, S in SETS.items():
    S = [g for g in S if g in Y.index]; sc = Y.loc[S].median() - allmed
    rr += [dict(set=k, n_proteins=len(S), group=g, run=r, score=round(float(sc[r]), 4)) for g in GROUPS for r in runs_of[g]]
    for g in GROUPS:
        if g == "WT_N": continue
        a, b = sc[runs_of[g]], sc[wt]; p = stats.ttest_ind(a, b, equal_var=False)[1]
        sr.append(dict(set=k, n_proteins=len(S), group=g, shift=round(float(a.mean() - b.mean()), 3), welch_p=round(float(p), 4), runs=", ".join(f"{v:+.2f}" for v in a), wt_runs=", ".join(f"{v:+.2f}" for v in b), all_runs_above_wt=bool(a.min() > b.max())))
RS = pd.DataFrame(rr); SH = pd.DataFrame(sr); RS.to_csv(paths.intermediate("set_scores_by_run.csv"), index=False); SH.to_csv(paths.statistic("set_shifts_both_tiers.csv"), index=False)
pd.set_option("display.width", 250); print(SH.to_string(index=False))
rng = np.random.default_rng(1); Yv = Y.values; pos = {g: i for i, g in enumerate(Y.index)}; col = {r: i for i, r in enumerate(Y.columns)}; am = allmed.values; nr = []
for match in ["abundance", "half-life"]:
    cov = X[wt].mean(1) if match == "abundance" else f5n.t_L_WT.reindex(X.index)
    dec = pd.qcut(cov.dropna(), 10, labels=False, duplicates="drop"); S = [g for g in SETS["YeaG strict"] if g in dec.index]
    pool = {k: np.array([pos[g] for g in NULL if g in dec.index and dec[g] == k]) for k in range(10)}; comp = dec[S].value_counts().sort_index()
    idx = np.concatenate([np.stack([rng.choice(pool[k], n, replace=len(pool[k]) < n) for _ in range(ND)]) for k, n in comp.items()], axis=1)      # draws x set size
    sc = np.stack([np.nanmedian(Yv[idx[i:i + 500]], axis=1) for i in range(0, ND, 500)]).reshape(ND, -1) - am                                       # draws x runs
    so = np.nanmedian(Yv[[pos[g] for g in S]], axis=0) - am
    for g in GROUPS:
        if g == "WT_N": continue
        ci = [col[r] for r in runs_of[g]]; cw = [col[r] for r in wt]; nd = sc[:, ci].mean(1) - sc[:, cw].mean(1); obs = so[ci].mean() - so[cw].mean()
        nr.append(dict(match=match, group=g, n_set=len(S), n_draws=ND, obs=round(float(obs), 3), null_mean=round(float(nd.mean()), 3), null_sd=round(float(nd.std()), 3), n_ge=int((nd >= obs).sum()), p_emp=float((nd >= obs).mean())))
NU = pd.DataFrame(nr); NU.to_csv(paths.statistic("matched_null_seeded.csv"), index=False); print(NU.to_string(index=False))
# ---- module proteins against wild type: Welch on the per-run log2 values (runs with more than 4 precursors of the protein), N-starved
pq = pd.read_parquet(paths.data("knockout_dia", "precursors_q01.parquet"), columns=["Genes", "Run", "Precursor.Id"])
npre = pq[pq.Genes.isin(["yeaG", "yeaH", "ycgB"])].groupby(["Genes", "Run"])["Precursor.Id"].nunique().unstack().reindex(columns=d.run).fillna(0); mr = []
for g in GROUPS:
    for p_ in ["yeaG", "yeaH", "ycgB"]:
        v = m.loc[p_, runs_of[g]] - m.loc[p_, wt].mean(); w = m.loc[p_, wt] - m.loc[p_, wt].mean(); n_ = npre.loc[p_, runs_of[g]].astype(int); vv = v[n_.values > 4]
        pv = stats.ttest_ind(vv, w, equal_var=False)[1] if (len(vv) >= 2 and g != "WT_N") else np.nan
        mr.append(dict(group=g, protein=p_, precursors_per_run=",".join(map(str, n_)), log2_vs_wt=",".join(f"{x:+.2f}" for x in v), fold=round(float(2 ** vv.mean()), 2) if len(vv) else np.nan, welch_p=round(float(pv), 4) if pv == pv else np.nan))
MO = pd.DataFrame(mr); MO.to_csv(paths.statistic("module_levels_welch.csv"), index=False); print(MO.to_string(index=False))
