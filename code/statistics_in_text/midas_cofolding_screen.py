"""Co-folding screen of YeaH with 446 E. coli proteins: is an aspartate or glutamate of the partner placed on the ion of the
MIDAS of YeaH more often for YeaG-pathway substrates than for the other proteins? (text: "19 of 148 YeaG-pathway substrates (13%)
and ... 24 of 298 other proteins (8%) ... (Fisher's exact test, p = 0.13), although three of the ten fastest-degrading substrates
are among them"; Supplementary Methods: 446 proteins, 161 + 285)

Engagement is the column `canonical_midas` of the score table: in the top-ranked AlphaFold 3 model, a carboxylate oxygen of an
aspartate or glutamate of the partner within 2.6 A of an ion that lies within 2.8 A of D256, S258, S260 or T315 of YeaH.

Reads   data/processed/structure/sub_yeaH_full_scores.tsv   scores per co-folded partner (measured on the predicted models)
        output/intermediate/fig5_sets.tsv                   substrate classes (code/figure5; YeaG-pathway substrates = tier_pooled strict)
Prints  the counts and the test; nothing is written.

Usage:  python -I -B code/statistics_in_text/midas_cofolding_screen.py
"""
import os, sys
import pandas as pd
from scipy.stats import fisher_exact
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

ms = pd.read_csv(paths.data("structure", "sub_yeaH_full_scores.tsv"), sep="\t")
ms = ms[ms["set"] != "shuffled"].copy()                                 # shuffled control sequences in the table are not part of the screen reported
ms["gl"] = ms.gene.astype(str).str.lower(); assert not ms.gl.duplicated().any()
f5 = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").drop_duplicates("gl").set_index("gl")
ms["substrate"] = ms.gl.map(f5.tier_pooled).fillna("none") == "strict"
ms["engaged"] = ms.canonical_midas.astype(str).eq("True")                # empty for the ten partners whose model could not be scored: counted as not engaged
print(f"proteins screened: {len(ms)}; at most {int(ms.len.max())} residues; wild-type degradation rate above 0.05 per h: {int((ms.wt > 0.05).sum())}, "
      f"further proteins: {int((ms.wt <= 0.05).sum())}")
a, n1 = int((ms.engaged & ms.substrate).sum()), int(ms.substrate.sum())
b, n2 = int((ms.engaged & ~ms.substrate).sum()), int((~ms.substrate).sum())
odds, p = fisher_exact([[a, n1 - a], [b, n2 - b]])
print(f"partner carboxylate on the MIDAS ion: YeaG-pathway substrates {a} of {n1} ({100 * a / n1:.1f} %); other proteins {b} of {n2} ({100 * b / n2:.1f} %); "
      f"odds ratio {odds:.2f}; Fisher's exact test, two-sided, p = {p:.3f}")
# the ten YeaG-pathway substrates of the screen with the highest wild-type active degradation rate (column `wt`, per h)
top = ms[ms.substrate].sort_values("wt", ascending=False).head(10)
print(f"of the ten fastest-degrading YeaG-pathway substrates of the screen (wild-type rate {top.wt.min():.3f} to {top.wt.max():.3f} per h): "
      f"{int(top.engaged.sum())} engaged ({', '.join(top.gene[top.engaged])})")
