"""Confidence interval for the median change of the YeaG-pathway substrates in the sdsR deletion, and the exact rank
probability for the label-free knockout set.

Reads   output/intermediate/sdsR_limma_with_fig5_sets.tsv (code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py)
Prints  the median, its bootstrap 95 % interval (20,000 resamples of the proteins, seed 0), the Mann-Whitney test against the
        other proteins, and 1 / C(18, 3)
Usage:  python -I -B code/statistics_in_text/sdsr_median_shift_confidence_interval.py
"""
import os, numpy as np, pandas as pd
from math import comb
from scipy.stats import mannwhitneyu
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
d = pd.read_csv(paths.need(paths.intermediate("sdsR_limma_with_fig5_sets.tsv")), sep="\t")
rng = np.random.default_rng(0)
S = d[d["set"] == "YeaG strict"].logFC.dropna().values; O = d[d["set"] == "other"].logFC.dropna().values
b = np.median(rng.choice(S, (20000, len(S))), axis=1)
print(f"YeaG-pathway substrates: n {len(S)}, median log2 change {np.median(S):+.3f}, bootstrap 95 % interval [{np.percentile(b, 2.5):+.3f}, {np.percentile(b, 97.5):+.3f}] (20,000 resamples, seed 0)")
bd = [np.median(rng.choice(S, len(S))) - np.median(rng.choice(O, len(O))) for _ in range(10000)]
print(f"other proteins: n {len(O)}, median {np.median(O):+.3f}; difference of medians {np.median(S) - np.median(O):+.3f} [{np.percentile(bd, 2.5):+.3f}, {np.percentile(bd, 97.5):+.3f}]; Mann-Whitney p {mannwhitneyu(S, O).pvalue:.1e}; substrates below the median of the others: {100 * (S < np.median(O)).mean():.0f} %")
print(f"knockout set: chance that the three wild-type runs score below all fifteen mutant runs = 1/C(18,3) = 1/{comb(18, 3)} = {1 / comb(18, 3):.4f}")
