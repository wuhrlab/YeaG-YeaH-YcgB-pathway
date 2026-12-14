"""False-discovery rate of the substrate sets, estimated against a localisation null.

The two tiers are nominal p-value thresholds on the two tests of the earlier survey:
    strict  degrading p < 0.05, stabilised p < 0.10   (exactly as published; the substrate definition of the paper)
    loose   degrading p < 0.10, stabilised p < 0.20   (both doubled)
plus, in both, >= 60 % of the protein's active degradation removed.

LOCALISATION NULL: periplasmic, exported and IM periplasm-facing proteins are not substrates of a cytoplasmic
degradation pathway, so the rate at which they pass a tier IS that tier's false-positive rate. FDR is then

    FDR = (false-positive rate among control proteins) x (n cytoplasmic tested) / (n called)

Reported for the pathway side and, for symmetry, for the canonical side - where the same logic
holds, since ClpP, Lon and HslV are cytoplasmic too.

Caveat: the control is small, so each control protein moves the estimate by a few
points. The numbers are quoted to the nearest per cent for that reason.

Reads   output/intermediate/substrate_sets_gupta_criterion.csv, output/intermediate/ecoli_k12_localization_from_features.tsv
Writes  output/intermediate/fig5_tier_fdr.json
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

CTRL = {"exported", "IM periplasm-facing"}
CYTO = {"cytoplasm-facing", "IM cytoplasm-facing"}

b = pd.read_csv(paths.need(paths.intermediate("substrate_sets_gupta_criterion.csv")), index_col=0)
loc = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t")
loc["gl"] = loc.g.astype(str).str.lower().str.strip()
cls = loc.drop_duplicates("gl").set_index("gl")["class"]
b["class"] = cls.reindex(b.index)

TIERS = {"strict": (.05, .10), "loose": (.10, .20)}
F_MIN = .60


def called(frame, pref, ko, p_deg, p_stab):
    return ((frame[f"{pref}p_deg"] < p_deg) & (frame[f"{pref}p_{ko}"] < p_stab)
            & (frame[f"{pref}f_{ko}"] >= F_MIN))


out = {}
for side, (pref, ko) in (("YeaG pathway", ("L_", "pathway")), ("canonical", ("G_", "TKO"))):
    ctrl = b[b["class"].isin(CTRL)]
    cyto = b[b["class"].isin(CYTO)]
    testable_c = int(ctrl[f"{pref}p_{ko}"].notna().sum())
    out[side] = {"n_control": testable_c, "n_cytoplasmic": int(cyto[f"{pref}p_{ko}"].notna().sum())}
    for name, (pd_, ps) in TIERS.items():
        n_ctrl_pass = int(called(ctrl, pref, ko, pd_, ps).sum())
        n_cyto_pass = int(called(cyto, pref, ko, pd_, ps).sum())
        fpr = n_ctrl_pass / max(testable_c, 1)
        exp_false = fpr * out[side]["n_cytoplasmic"]
        out[side][name] = {
            "p_degrading": pd_, "p_stabilised": ps,
            "control_pass": n_ctrl_pass, "false_positive_rate": round(100 * fpr, 1),
            "cytoplasmic_called": n_cyto_pass,
            "FDR_pct": round(100 * min(exp_false / max(n_cyto_pass, 1), 1.0)),
            "est_real": int(round(n_cyto_pass - exp_false))}

json.dump(out, open(paths.intermediate("fig5_tier_fdr.json"), "w"), indent=1)
for side, v in out.items():
    print(f"\n=== {side}: control n = {v['n_control']}, cytoplasmic n = {v['n_cytoplasmic']} ===")
    for name in TIERS:
        t = v[name]
        print(f"   {name:7s} p_deg<{t['p_degrading']} p_stab<{t['p_stabilised']}: "
              f"called {t['cytoplasmic_called']:4d}, control pass {t['control_pass']:2d} "
              f"({t['false_positive_rate']:.1f} %), FDR ~{t['FDR_pct']} %, est. real {t['est_real']}")
print("\nwrote fig5_tier_fdr.json")
