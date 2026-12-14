"""Label-free knockout set: the numbers quoted with Supplementary Fig. S5 that the analysis script does not print as such.

  - range of the shifts of the YeaG-pathway substrates in the five mutants, in log2 and in per cent, and of their Welch p-values
  - whether all fifteen mutant runs score above all three wild-type runs, and the exact probability of that order by chance
  - the matched nulls (abundance, half-life) and the canonical-protease substrates
  - the shifts with the module proteins left out of the sets (YeaG is in the YeaG-pathway set, YeaH and YcgB in the canonical
    set), and the largest change this makes

Definitions are those of code/supplementary_figures/knockout_set_scores.py: per protein with >= 2 wild-type values, log2
abundance minus the wild-type mean; score of a set in a run = median over the set minus the median over all such proteins;
shift of a strain = mean score of its 3 runs minus mean score of the 3 wild-type runs; Welch t-test on the run scores.

Reads   output/intermediate/set_scores_by_run.csv, output/statistics/set_shifts_both_tiers.csv, matched_null_seeded.csv
        (written by knockout_set_scores.py); data/processed/knockout_dia/design.tsv, genes_maxlfq_unique_log2.csv;
        output/intermediate/fig5_sets.tsv
Usage:  python -I -B code/statistics_in_text/knockout_set_checks.py
"""
import os, sys
from math import comb
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

MUTANTS = ["dyeaG_N", "K116A_N", "K426A_N", "dyeaH_N", "dycgB_N"]
RS = pd.read_csv(paths.need(paths.intermediate("set_scores_by_run.csv")))
SH = pd.read_csv(paths.need(paths.statistic("set_shifts_both_tiers.csv")))
NU = pd.read_csv(paths.need(paths.statistic("matched_null_seeded.csv")))

s = SH[(SH.set == "YeaG strict") & SH.group.isin(MUTANTS)].set_index("group").loc[MUTANTS]
print(f"YeaG-pathway substrates (n = {int(s.n_proteins.iloc[0])}): shift of the five mutants {s['shift'].min():.3f} to {s['shift'].max():.3f} log2 "
      f"= {100 * (2 ** s['shift'].min() - 1):.0f} to {100 * (2 ** s['shift'].max() - 1):.0f} %; Welch p {s.welch_p.min():.3f} to {s.welch_p.max():.3f}")
print(s[["shift", "welch_p", "all_runs_above_wt"]].to_string())
t = RS[RS.set == "YeaG strict"]; w = t[t.group == "WT_N"].score; mu = t[t.group.isin(MUTANTS)].score
print(f"run scores: {len(w)} wild-type runs, highest {w.max():+.4f}; {len(mu)} mutant runs, lowest {mu.min():+.4f}; "
      f"all mutant runs above all wild-type runs: {bool(mu.min() > w.max())}")
print(f"exact probability that the {len(w)} wild-type runs are the {len(w)} lowest of {len(w) + len(mu)} by chance: "
      f"1/C({len(w) + len(mu)},{len(w)}) = 1/{comb(len(w) + len(mu), len(w))} = {1 / comb(len(w) + len(mu), len(w)):.4f}")
c = SH[(SH.set == "canonical strict") & SH.group.isin(MUTANTS)].set_index("group").loc[MUTANTS]
print(f"canonical-protease substrates (n = {int(c.n_proteins.iloc[0])}): shift {c['shift'].min():.3f} to {c['shift'].max():.3f} log2")
n = NU[NU.group.isin(MUTANTS)]
for match, g in n.groupby("match", sort=False):
    print(f"matched null, {match} ({int(g.n_draws.iloc[0]):,} sets): mean shift of the null {g.null_mean.min():+.3f} to {g.null_mean.max():+.3f}; "
          f"observed {g.obs.min():.3f} to {g.obs.max():.3f}; one-sided empirical p {g.p_emp.min():.4f} to {g.p_emp.max():.4f}")

# ---- the module proteins left out of the sets
d = pd.read_csv(paths.data("knockout_dia", "design.tsv"), sep="\t"); d = d[d.condition == "N"]
m = pd.read_csv(paths.data("knockout_dia", "genes_maxlfq_unique_log2.csv"), index_col=0)
low = {g.lower(): g for g in m.index}
f5 = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t"); f5["gene"] = f5.gl.map(low); f5n = f5.dropna(subset=["gene"]).set_index("gene")
wt = list(d[d.group == "WT_N"].run); X = m[d.run]; X = X[X[wt].notna().sum(1) >= 2]; Y = X.sub(X[wt].mean(1), axis=0); allmed = Y.median()
MODULE = ["yeaG", "yeaH", "ycgB"]
SETS = {"YeaG strict": sorted(f5n.index[f5n.tier_pooled == "strict"]), "canonical strict": sorted(f5n.index[f5n.tier_canon == "strict"])}
print(f"\nproteins with >= 2 wild-type values: {len(X):,}")
worst = 0.0
for k, S in SETS.items():
    S = [g for g in S if g in Y.index]; inside = [g for g in MODULE if g in S]; S0 = [g for g in S if g not in MODULE]
    print(f"{k}: {len(S)} proteins, module proteins in the set: {inside}; without them {len(S0)}")
    for g in MUTANTS:
        runs = list(d[d.group == g].run); out = []
        for genes in (S, S0):
            sc = Y.loc[genes].median() - allmed; a, b = sc[runs], sc[wt]
            out.append((float(a.mean() - b.mean()), float(stats.ttest_ind(a, b, equal_var=False)[1])))
        worst = max(worst, abs(out[1][0] - out[0][0]))
        print(f"   {g:8s} shift {out[0][0]:+.3f} (Welch p {out[0][1]:.3f}); without the module proteins {out[1][0]:+.3f} (p {out[1][1]:.3f}); "
              f"difference {out[1][0] - out[0][0]:+.4f}")
print(f"largest change of a shift when the module proteins are left out: {worst:.4f}")
