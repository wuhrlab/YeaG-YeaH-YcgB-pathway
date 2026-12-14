"""Figure 5D. The two substrate sets in nitrogen-starved batch cultures of the ftsH deletion and of its parent strain.

Data: four multiplexed proteomes (TMTproC) of Gupta et al. 2024, PRIDE PXD042444: the parent strain (DY378 fabZ(L85P)) and
the ftsH deletion made in it, each followed over six samples of a batch culture switched to medium without nitrogen, in
two experiments (runs TGR_13458 and TGR_13630, parent; TGR_13460 and TGR_13634, deletion).
data/processed/batch_starvation/ftsh_batch_protein_signal.tsv holds the summed complement-ion signal of every protein in
the six samples of each run, in the order of the time course.

Per run   proteins with at least two peptide-spectrum matches and signal in all six samples;
          change = mean log2 signal of the last three samples minus that of the first three;
          the median change of the cytoplasmic proteins assigned to neither pathway is subtracted (this also removes
          every difference in loading between the samples).
Pooled    proteins quantified in all four runs; per strain the mean of the two experiments.
Sets      as in the other panels: YeaG substrates (tier_pooled strict), canonical substrates (tier_canon strict),
          neither (both 'none'; here its cytoplasmic members, the group the changes are centred on).
Tests     each set against 'neither' in each strain (two-sided Mann-Whitney U); deletion minus parent per protein, each
          set against 'neither' (two-sided Mann-Whitney U).

Reads   data/processed/batch_starvation/ftsh_batch_protein_signal.tsv
        output/intermediate/fig5_sets.tsv, ecoli_k12_localization_from_features.tsv
Writes  output/intermediate/fig5_ftsh_batch.tsv (one row per protein: sets, compartment, change in parent and deletion)
        output/statistics/figure5_ftsh_batch.txt
Usage:  python -I -B code/figure5/build_ftsh_batch.py
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

COMP = {"cytoplasm-facing": "cytoplasm", "IM cytoplasm-facing": "cytoplasm", "IM periplasm-facing": "membrane",
        "IM topology unknown": "membrane", "exported": "periplasm / exported"}        # as in code/figure3/build_halflife_table.py
SAMPLES = [f"sample_{i}" for i in range(1, 7)]

sig = pd.read_csv(paths.data("batch_starvation", "ftsh_batch_protein_signal.tsv"), sep="\t")
sets = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").drop_duplicates("gl").set_index("gl")
loc = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t")
loc["gl"] = loc.g.astype(str).str.lower().str.strip()
comp = loc.drop_duplicates("gl").set_index("gl")["class"].map(COMP)
assert sorted(sig.groupby(["strain", "experiment"]).run.first()) == ["TGR_13458", "TGR_13460", "TGR_13630", "TGR_13634"]

out = []
def say(s=""):
    print(s); out.append(s)

rel = {}
for (strain, e), g in sig.groupby(["strain", "experiment"], sort=True):
    g = g[(g.n_psm >= 2) & (g[SAMPLES] > 0).all(1)].set_index("gl")
    lg = np.log2(g[SAMPLES].to_numpy())
    chg = pd.Series(lg[:, 3:].mean(1) - lg[:, :3].mean(1), index=g.index)
    neither = (sets.tier_pooled.reindex(g.index) == "none") & (sets.tier_canon.reindex(g.index) == "none") \
              & (comp.reindex(g.index).fillna("cytoplasm") == "cytoplasm")
    rel[(strain, e)] = chg - chg[neither].median()
    say(f"{strain}, experiment {e} ({g.run.iloc[0]}): {len(g):,} proteins, {int(neither.sum())} cytoplasmic proteins in neither set")
W = pd.DataFrame(rel); n_any = len(W); W = W.dropna()
say(f"quantified in all four runs: {len(W):,} of {n_any:,} proteins")
t = pd.DataFrame({"parent": W["parent"].mean(1), "ftsH": W["ftsH"].mean(1)})
t["set_yeaG"] = (sets.tier_pooled.reindex(t.index) == "strict").to_numpy()
t["set_canonical"] = (sets.tier_canon.reindex(t.index) == "strict").to_numpy()
t["compartment"] = comp.reindex(t.index).fillna("cytoplasm").to_numpy()
t["neither"] = ((sets.tier_pooled.reindex(t.index) == "none") & (sets.tier_canon.reindex(t.index) == "none")).to_numpy() \
               & (t.compartment == "cytoplasm").to_numpy()
t.index.name = "gl"
t.round(5).to_csv(paths.intermediate("fig5_ftsh_batch.tsv"), sep="\t")

GROUPS = (("neither", "neither"), ("YeaG substrates", "set_yeaG"), ("canonical substrates", "set_canonical"))
say("change over starvation relative to 'neither' (log2), median [quartiles], Mann-Whitney U against 'neither':")
for strain in ("parent", "ftsH"):
    base = t.loc[t.neither, strain]
    for name, col in GROUPS:
        v = t.loc[t[col], strain]
        p = "" if col == "neither" else f", p = {stats.mannwhitneyu(v, base, alternative='two-sided').pvalue:.1e}"
        say(f"  {strain:6s} {name:20s} n = {len(v):3d}: {v.median():+.3f} [{v.quantile(.25):+.3f}, {v.quantile(.75):+.3f}]{p}")
d = t.ftsH - t.parent
say("deletion minus parent per protein (log2), median, Mann-Whitney U against 'neither':")
for name, col in GROUPS:
    v = d[t[col]]
    p = "" if col == "neither" else f", p = {stats.mannwhitneyu(v, d[t.neither], alternative='two-sided').pvalue:.2g}"
    say(f"  {name:20s} n = {len(v):3d}: {v.median():+.3f}{p}")
say(f"proteins in both sets: {int((t.set_yeaG & t.set_canonical).sum())}; compartments of the YeaG substrates "
    f"{t.compartment[t.set_yeaG].value_counts().to_dict()}, of the canonical substrates {t.compartment[t.set_canonical].value_counts().to_dict()}")
open(paths.statistic("figure5_ftsh_batch.txt"), "w").write("\n".join(out) + "\n")
print("wrote", paths.intermediate("fig5_ftsh_batch.tsv"), "and", paths.statistic("figure5_ftsh_batch.txt"))
