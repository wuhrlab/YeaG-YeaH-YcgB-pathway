"""Supplementary Figure S5: YeaG-pathway substrates (gold) and canonical-protease substrates (purple) in the label-free
knockout set, run scores by strain.

Nothing is recomputed here: the scores are read from output/intermediate/set_scores_by_run.csv, written by
knockout_set_scores.py (fixed seed).
Usage:  python -I -B code/supplementary_figures/plot_figure_S5.py   -> output/figures/Figure_S5.png / .pdf
"""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
RS = pd.read_csv(paths.need(paths.intermediate("set_scores_by_run.csv")))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e1"
DRAW = [("YeaG strict", "#eda100", "YeaG-pathway substrates"), ("canonical strict", "#6a3d9a", "canonical-protease substrates")]
ORDER = [("WT_N", "wild type"), ("dyeaG_N", "ΔyeaG"), ("K116A_N", r"$\it{yeaG}$(K116A)"), ("K426A_N", r"$\it{yeaG}$(K426A)"), ("dyeaH_N", "ΔyeaH"), ("dycgB_N", "ΔycgB")]
assert all(g in set(RS.group) for g, _ in ORDER)
n = {k: int(RS[RS.set == k].n_proteins.iloc[0]) for k, _, _ in DRAW}
assert n == {"YeaG strict": 182, "canonical strict": 394}, n          # the numbers of the legend and of the Results
fig, ax = plt.subplots(figsize=(5.8, 2.9))
for si, (k, c, lab) in enumerate(DRAW):
    t = RS[RS.set == k]
    for xi, (g, _) in enumerate(ORDER):
        v = t[t.group == g].score.values; assert len(v) == 3, (k, g, len(v))
        x = xi + (si - .5) * 0.30
        ax.plot(x + np.array([-.06, 0, .06]), v, marker="o", ms=3.6, mfc=c, mec="white", mew=.5, ls="", zorder=3)
        ax.plot([x - .1, x + .1], [v.mean()] * 2, color=c, lw=1.4, zorder=2)
    ax.plot([], [], marker="o", ms=3.6, mfc=c, mec="none", ls="", label=f"{lab} (n = {n[k]})")
ax.axhline(0, color=MUTED, lw=.8, ls=(0, (3, 2)), zorder=1)
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([l for _, l in ORDER], fontsize=6.6, style="italic")
for i_ in (0, 2, 3): ax.get_xticklabels()[i_].set_style("normal")      # wild type; the two alleles: only the gene name is italic (mathtext)
ax.set_ylabel("set score per run (log$_2$, relative to wild type\nand to the median of all proteins)", fontsize=6.8, color=INK)
ax.legend(fontsize=5.8, frameon=False, loc="upper left", ncol=2, columnspacing=.8, handletextpad=.1)
lo, hi = RS[RS.set.isin([k for k, _, _ in DRAW]) & RS.group.isin([g for g, _ in ORDER])].score.agg(["min", "max"]); ax.set_ylim(lo - .03, hi + .06)
ax.tick_params(labelsize=6.6, colors=MUTED)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
for s_ in ("left", "bottom"): ax.spines[s_].set_color(GRID)
fig.subplots_adjust(left=.135, right=.99, top=.97, bottom=.11)
fig.savefig(paths.figure("Figure_S5.pdf"))
# In the image, a tick label with mathtext that is anchored at its top stands 2 pixels lower than its neighbors: for the image the
# labels are anchored at the baseline instead, 4.8 pt (the ascent of a 6.6-pt line at 300 dpi) below the default pad.
plt.setp(ax.get_xticklabels(), va="baseline"); ax.tick_params(axis="x", pad=3.5 + 4.8)
fig.savefig(paths.figure("Figure_S5.png"), dpi=300)
# the statements of the Results: every mutant run above every wild-type run for the YeaG-pathway substrates
t = RS[RS.set == "YeaG strict"]; w = t[t.group == "WT_N"].score.max(); mu = t[t.group.isin([g for g, _ in ORDER[1:]])].score
print(f"wrote Figure_S5.png/.pdf; YeaG-pathway substrates: highest wild-type run {w:+.3f}, lowest of the {len(mu)} mutant runs {mu.min():+.3f}")
