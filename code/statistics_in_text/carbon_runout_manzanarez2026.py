"""Carbon run-out proteomes of Manzanarez et al. 2026 scored with the substrate classes of Figure 5.

For every protein of fig5_sets.tsv that is in batch B of the published data set (joined on the lower-case gene name):
    ss          log10 of the mean mass fraction of the three steady-state wild-type samples (B3, B4, B5)
    wt_6_1p5    log2 change of the wild type between 1.5 h and 6 h after glucose exhaustion     (B7 / B6)
    wt_24_1p5   the same between 1.5 h and 24 h                                                 (B9 / B6)
    ko_6_1p5    log2 change of the yeaG deletion between 1.5 h and 6 h                          (B15 / B14)
    ko_24_1p5   the same between 1.5 h and 24 h                                                 (B16 / B14)
    dep_6, dep_24   change in the yeaG deletion minus change in the wild type (positive = retained without YeaG)
A value is missing where one of its mass fractions is zero.
The statistic quoted in the Discussion compares dep_24 between the YeaG-pathway substrates (tier_pooled strict) and the
proteins assigned to neither pathway (tier_pooled none and tier_canon none) by two-sided Mann-Whitney test.

Reads   data/external/manzanarez2026/sd03.xlsx (sheet "Group B, protein mass fraction")
        output/intermediate/fig5_sets.tsv (code/figure5)
Writes  output/intermediate/carbon_runout_vs_fig5_sets.tsv (read by the supplementary-table script) and prints the statistics
Usage:  python -I -B code/statistics_in_text/carbon_runout_manzanarez2026.py
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

B = pd.read_excel(paths.external("manzanarez2026", "sd03.xlsx"), "Group B, protein mass fraction")
B["gl"] = B.gene.astype(str).str.lower(); assert B.gl.is_unique; B = B.set_index("gl")
f5 = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t")
t = f5[f5.gl.isin(B.index)][["gl", "tier_yeaG", "tier_canon", "S2_class"]].reset_index(drop=True)
assert t.gl.is_unique
t.insert(1, "cls", np.where(t.tier_yeaG == "strict", "YeaG strict", np.where(t.tier_yeaG == "loose", "YeaG loose",
                   np.where(t.tier_canon == "strict", "canonical strict", "neither"))))
V = B.reindex(t.gl)


def log_ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.log2(V[a].to_numpy(float) / V[b].to_numpy(float))
    r[~np.isfinite(r)] = np.nan
    return r


t["ss"] = np.log10(V[["B3", "B4", "B5"]].astype(float).mean(1).replace(0, np.nan)).to_numpy()
t["wt_6_1p5"], t["ko_6_1p5"] = log_ratio("B7", "B6"), log_ratio("B15", "B14")
t["wt_24_1p5"], t["ko_24_1p5"] = log_ratio("B9", "B6"), log_ratio("B16", "B14")
t["dep_6"], t["dep_24"] = t.ko_6_1p5 - t.wt_6_1p5, t.ko_24_1p5 - t.wt_24_1p5
t.to_csv(paths.intermediate("carbon_runout_vs_fig5_sets.tsv"), sep="\t", index=False)
print(f"batch B: {len(B):,} proteins; joined with fig5_sets.tsv on the gene name: {len(t):,} of {len(f5):,} rows; "
      f"with a value at 24 h in both strains: {int(t.dep_24.notna().sum()):,}")

# the classes of the paper
m = t.merge(f5[["gl", "tier_pooled"]].drop_duplicates("gl"), on="gl", how="inner")
m["c"] = np.where(m.tier_pooled == "strict", "YeaG-pathway substrates",
                  np.where(m.tier_canon == "strict", "canonical-protease substrates",
                           np.where((m.tier_pooled == "none") & (m.tier_canon == "none"), "neither pathway", "other")))
print("\nchange between 1.5 and 24 h after glucose exhaustion, yeaG deletion minus wild type (log2):")
for c in ("YeaG-pathway substrates", "canonical-protease substrates", "neither pathway"):
    g = m[m.c == c]; d = g.dep_24.dropna()
    print(f"  {c:30s} n = {len(d):5,d}   median {d.median():+.3f}   (wild type {g.wt_24_1p5.median():+.3f}, yeaG deletion {g.ko_24_1p5.median():+.3f})")
a = m[m.c == "YeaG-pathway substrates"].dep_24.dropna(); b = m[m.c == "neither pathway"].dep_24.dropna()
c_ = m[m.c == "canonical-protease substrates"].dep_24.dropna()
print(f"  Mann-Whitney, two-sided: YeaG-pathway substrates against neither pathway p = {stats.mannwhitneyu(a, b)[1]:.1e}; "
      f"against canonical-protease substrates p = {stats.mannwhitneyu(a, c_)[1]:.1e}")
