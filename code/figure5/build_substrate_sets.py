"""Figure 5 substrate sets, one procedure on both datasets (the criteria of Gupta et al. 2024, see build_substrate_tests.py).

  strict  = as published: degrading p < .05, stabilized p < .10, >= 60 % of active degradation removed
            (the substrate definition of the paper)
  loose   = both p thresholds doubled (p < .10, p < .20), same 60 % rule; strict is a subset
            (used only to define the proteins assigned to neither pathway: they pass neither definition)

Canonical side: wild type vs dclpP dlon dhslV (earlier survey). YeaG side: wild type vs dyeaG (this study),
the pathway's strongest single knockout; the pooled three-strain call (tier_pooled) is the set the figures draw.

Reads   output/intermediate/substrate_sets_gupta_criterion.csv
Writes  output/intermediate/fig5_sets.tsv: one row per gene with tier_canon, tier_yeaG and tier_pooled in {strict, loose, none}.
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

P = {"strict": (.05, .10), "loose": (.10, .20)}
F_MIN = .60
b = pd.read_csv(paths.need(paths.intermediate("substrate_sets_gupta_criterion.csv")), index_col=0)


def tier(pref, ko):
    out = pd.Series("none", index=b.index)
    for name in ("loose", "strict"):                       # strict last so it overwrites
        pd_, ps = P[name]
        hit = (b[f"{pref}p_deg"] < pd_) & (b[f"{pref}p_{ko}"] < ps) & (b[f"{pref}f_{ko}"] >= F_MIN)
        out[hit] = name
    return out


t = pd.DataFrame({"tier_canon": tier("G_", "TKO"), "tier_yeaG": tier("L_", "dyeaG"),
                  "tier_pooled": tier("L_", "pathway"),
                  "deg_canon_loose": b.G_p_deg < .10, "deg_yeaG_loose": b.L_p_deg < .10,
                  "deg_yeaG_strict": b.L_p_deg < .05,   # the "degrading, not YeaG" reference of panel G
                  "t_G_WT": b.G_t_wt, "t_G_TKO": b.G_t_TKO, "t_L_WT": b.L_t_wt, "t_L_dyeaG": b.L_t_dyeaG,
                  "f_canon": b.G_f_TKO, "f_yeaG": b.L_f_dyeaG, "S2_class": b.G_S2_class,
                  "t_L_pathway": b.L_t_pathway, "f_pathway": b.L_f_pathway})
t.index.name = "gl"
t.to_csv(paths.intermediate("fig5_sets.tsv"), sep="\t")
for c in ("tier_canon", "tier_yeaG", "tier_pooled"):
    print(c, t[c].value_counts().to_dict())
print(pd.crosstab(t.tier_canon, t.tier_yeaG))
