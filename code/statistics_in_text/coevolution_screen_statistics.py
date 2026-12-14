"""Numbers quoted in the text for the co-evolution screen and the YcgB-YeaH heterodimer.

Results section "Co-evolution with YeaG nominates YcgB and YeaH", legends of Figure 4 and Supplementary Fig. S2, and Supplementary Methods
("Co-evolution screen"; "Structure prediction and analysis", YcgB-YeaH interface). Nothing is fitted here: the script
reads the tables of the Figure 4 chain and prints the quoted values.

Reads   output/intermediate/coev_yeaG_normalised.tsv, fig4_meta.json, fig4_normalised_meta.json, coev_with_class.tsv
        (code/figure4: build_coevolution_anchored.py, normalize_coevolution.py, classify_candidates.py)
        data/processed/coevolution/msa_panel.json                         example alignment of Supplementary Fig. S2A
        data/processed/structure/ycgB_yeaH_af3_model_confidences.tsv      the 15 AlphaFold 3 models of the heterodimer
Prints the values; writes nothing.

Usage:  python -I -B code/statistics_in_text/coevolution_screen_statistics.py
"""
import json, re
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

d = pd.read_csv(paths.need(paths.intermediate("coev_yeaG_normalised.tsv")), sep="\t")
meta = json.load(open(paths.need(paths.intermediate("fig4_meta.json"))))
nmeta = json.load(open(paths.need(paths.intermediate("fig4_normalised_meta.json"))))
cl = pd.read_csv(paths.need(paths.intermediate("coev_with_class.tsv")), sep="\t")
M = json.load(open(paths.data("coevolution", "msa_panel.json")))
P = lambda g: g[0].upper() + g[1:]

# ---- the screen
top = d.nsmallest(10, "nrank")
print(f"proteins scored against YeaG: {len(d):,}; reference anchors: {meta['n_reference_anchors']}; "
      f"neighbours used for the normalisation: {nmeta['k']}")
print("ten highest normalised scores: " + ", ".join(f"{P(g)} {z:.2f}" for g, z in zip(top.gene, top.local_z)))
print(f"gap between the second and the third: {top.local_z.iloc[1] - top.local_z.iloc[2]:.2f}")
for anchor, r in meta["reciprocity"].items():
    print(f"anchored on {P(anchor)}: ranks " + ", ".join(f"{P(k)} {v}" for k, v in r.items() if k != "top5")
          + "; first five: " + ", ".join(P(g) for g in r["top5"]))

# ---- the example alignment (Supplementary Fig. S2A)
print(f"\nYeaG-YcgB alignment: {M['n_species_common']:,} shared species ({M['n_species_paired']:,} scored); "
      f"strongest column pair YeaG {M['yeaG_col']} x YcgB {M['ycgB_col']}")
for c in M["combos"]:
    print(f"  YeaG {c['a']} with YcgB {c['b']}: {100 * c['frac']:.1f} % of the scored species; "
          f"expected if the columns were independent {100 * c['expected']:.2f} %")

# ---- canonical proteases and their unfoldases
print("\nrank of the canonical proteases and unfoldases among the "
      f"{len(d):,}: " + ", ".join(f"{P(g)} {int(d.nrank[d.gene == g].iloc[0]):,}"
                                 for g in ("hslU", "hslV", "lon", "ftsH", "clpA", "clpX", "clpP")))

# ---- co-evolution against induction (Figure 4B)
q99 = d.local_z.quantile(.99)
rho = cl.local_z.corr(cl.dist, method="spearman")
print(f"\nproteins with a co-evolution score and a distance to the induction template: {len(cl):,}; "
      f"Spearman rho between the two = {rho:.3f}")
print(f"99th percentile of normalised co-evolution: {q99:.2f}; 1st percentile of distance: {cl.dist.quantile(.01):.2f}")
missing = [P(g) for g in top.gene if g not in set(cl.gene)]
print("of the ten highest-scoring proteins, not quantified in the time course: " + ", ".join(missing))

# ---- proteins with a characterized MEROPS entry
# An identifier counts as a characterized entry if it is outside family X and the part after the point begins with
# neither a letter nor a 9; DacA and AbgA, which do not act on proteins, are already excluded by `degradative`.
def characterized(ids):
    for i in str(ids).split(";"):
        m = re.match(r"^([A-Z])\d+\.(.+)$", i)
        if m and m.group(1) != "X" and not m.group(2)[0].isalpha() and m.group(2)[0] != "9":
            return True
    return False
pep = cl[cl.degradative & cl.merops.map(characterized)]
rest = cl[~cl.index.isin(pep.index)]
best = pep.loc[pep.local_z.idxmax()]
print(f"\nproteins with a characterized MEROPS entry and both scores: {len(pep)}; at or above the 99th percentile of "
      f"co-evolution ({q99:.2f}): {int((pep.local_z >= q99).sum())}; highest: {P(best.gene)} {best.local_z:.2f}")
print(f"  distance to the induction template: median {pep.dist.median():.2f} against {rest.dist.median():.2f} for the other "
      f"{len(rest):,} proteins; Mann-Whitney two-sided p = {mannwhitneyu(pep.dist, rest.dist, alternative='two-sided').pvalue:.2f}")

# ---- the YcgB-YeaH heterodimer (Figure 4F)
af = pd.read_csv(paths.data("structure", "ycgB_yeaH_af3_model_confidences.tsv"), sep="\t")
print(f"\nYcgB-YeaH heterodimer, AlphaFold 3, {len(af)} models: median ipTM {af.iptm.median():.2f} "
      f"(mean {af.iptm.mean():.3f}); median of the smallest predicted aligned error between the chains "
      f"{af.chain_pair_pae_min_YcgB_to_YeaH.median():.2f} A (YcgB to YeaH), "
      f"{af.chain_pair_pae_min_YeaH_to_YcgB.median():.2f} A (YeaH to YcgB)")
