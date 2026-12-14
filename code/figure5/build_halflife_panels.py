"""Half-life tables for the scatter panels of Figure 5 and compartment-resolved turnover.

THE CRITERION OF THE EARLIER SURVEY (Gupta et al. 2024). Wild-type half-life is plotted against knockout
half-life for strains matched at the same 6 h doubling, and a protein is a substrate of a protease when it shifts UP
off the diagonal, toward the dilution ceiling. At a 6 h doubling a protein that is never degraded still halves every
6 h, so a substrate whose degradation is abolished lands there.

CONVERSION. The rate table stores k_deg. Apparent half-life including dilution at a 6 h doubling is
    t = ln2 / (k_deg + ln2/6)
so k_deg = 0 gives exactly 6 h, the ceiling.

Reads   output/intermediate/strain_means_TD6.csv (build_survival.py), output/intermediate/ecoli_k12_localization_from_features.tsv
        (code/annotation), data/external/gupta2024/MOESM4.xlsx (Table S1), MOESM5.xlsx (Table S2),
        output/intermediate/fig5_meta.json (build_survival.py; this script adds two entries, so it runs after it)
Writes  output/intermediate/fig5_halflives.tsv, output/intermediate/fig5_gupta_halflives.tsv, output/intermediate/fig5_meta.json
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

D6 = np.log(2) / 6.0

# ---- this study -----------------------------------------------------------
m = pd.read_csv(paths.need(paths.intermediate("strain_means_TD6.csv")))
for c in ("L_WT", "L_dyeaG", "L_dyeaH", "L_dycgB", "G_WT", "G_TKO"):
    m[f"t_{c}"] = np.log(2) / (m[c].clip(lower=0) + D6)
loc = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t")
loc["gl"] = loc.g.astype(str).str.lower().str.strip()
m["gl"] = m.g.str.lower()
m = m.merge(loc[["gl", "class"]], on="gl", how="left")
COMP = {"cytoplasm-facing": "cytoplasm", "IM cytoplasm-facing": "cytoplasm",
        "IM periplasm-facing": "membrane", "IM topology unknown": "membrane",
        "exported": "periplasm / exported"}
m["compartment"] = m["class"].map(COMP)

# ---- the earlier survey, in its own units ---------------------------------
d = pd.read_excel(paths.external("gupta2024", "MOESM4.xlsx"), sheet_name="TableS1", header=3).dropna(axis=1, how="all")
d.columns = [str(c) for c in d.columns]
d["gl"] = d["-"].astype(str).str.lower().str.strip()
gw = pd.to_numeric(d["Average of half-lives (hrs) in N-lim chemostat, doubling time 6 hrs"],
                   errors="coerce")
gt = pd.to_numeric(d[[c for c in d.columns if "∆clpP∆lon∆hslV" in c and c.startswith("Average")][0]],
                   errors="coerce")
g2 = pd.read_excel(paths.external("gupta2024", "MOESM5.xlsx"), sheet_name="TableS2", header=3).dropna(axis=1, how="all")
g2.columns = ["pid", "gene", "cls", "f_red", "f_clpP", "f_lon", "f_hslV", "f_unexp"]
g2 = g2[g2.gene.notna() & (g2.gene.astype(str) != "Gene name")]
g2["gl"] = g2.gene.astype(str).str.lower().str.strip()
gup = pd.DataFrame({"gl": d.gl, "wt": gw, "tko": gt}).dropna().merge(
    g2[["gl", "cls"]], on="gl", how="left")
gup["shift_h"] = gup.tko - gup.wt
gup.to_csv(paths.intermediate("fig5_gupta_halflives.tsv"), sep="\t", index=False)
m.to_csv(paths.intermediate("fig5_halflives.tsv"), sep="\t", index=False)

meta = json.load(open(paths.need(paths.intermediate("fig5_meta.json"))))
meta["gupta_criterion"] = {
    "design": "WT vs knockout apparent half-life, both at 6 h doubling; substrate = shift up "
              "toward the 6 h dilution ceiling",
    "median_shift_h_by_class": {str(k): round(float(v), 2) for k, v in
                                gup.dropna(subset=["cls"]).groupby("cls").shift_h.median().items()},
    "unclassified_median_shift_h": round(float(gup[gup.cls.isna()].shift_h.median()), 2),
    "n": int(len(gup))}
comp = {}
for c, sub in m.dropna(subset=["compartment"]).groupby("compartment"):
    ok = sub[["t_L_WT", "t_L_dyeaG"]].dropna()
    comp[c] = {"n": len(ok),
               "median_t_WT": round(float(ok.t_L_WT.median()), 2),
               "median_t_dyeaG": round(float(ok.t_L_dyeaG.median()), 2),
               "shift_h": round(float((ok.t_L_dyeaG - ok.t_L_WT).median()), 2),
               "pct_at_ceiling_WT": round(100 * float((ok.t_L_WT > 5.5).mean())),
               "pct_at_ceiling_dyeaG": round(100 * float((ok.t_L_dyeaG > 5.5).mean()))}
meta["compartment_turnover"] = comp
json.dump(meta, open(paths.intermediate("fig5_meta.json"), "w"), indent=1)
print("Gupta median shift by class (h):")
for k, v in meta["gupta_criterion"]["median_shift_h_by_class"].items():
    print(f"   {k[:36]:36s} {v:+.2f}")
print(f"   {'unclassified':36s} {meta['gupta_criterion']['unclassified_median_shift_h']:+.2f}")
print("\nour compartments, apparent half-life (h), WT -> dyeaG:")
for c, v in comp.items():
    print(f"   {c:22s} n={v['n']:4d}  {v['median_t_WT']:.2f} -> {v['median_t_dyeaG']:.2f} "
          f"({v['shift_h']:+.2f})   at ceiling {v['pct_at_ceiling_WT']}% -> {v['pct_at_ceiling_dyeaG']}%")
