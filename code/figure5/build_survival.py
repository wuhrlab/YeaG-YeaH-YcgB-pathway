"""Figure 5 data build: YeaG-dependent degradation against the canonical proteases.

The per-protein rate table carries BOTH datasets (this study and the earlier survey, Gupta et al. 2024) on the same
protein rows through the same pipeline, so the contrast is computed per protein from rates. YeaG, YeaH and YcgB are
treated as one pathway; dyeaG is used as its proxy because it is the strongest single knockout.

Survival = the fraction of a protein's own wild-type degradation that a knockout leaves behind: every knockout is
expressed as the fraction of that dataset's own wild-type degradation, which makes two experiments comparable
without sharing a scale.

Reads   output/intermediate/per_protein_kdeg_lab_and_gupta_TD6_tmin0.csv   (build_degradation_rates.py)
        data/external/gupta2024/MOESM9.xlsx   Table S6, cellular concentrations (joined on the gene name)
        data/processed/annotation/uniprot_keywords_by_gene.csv   UniProt keywords per gene symbol
Writes  output/intermediate/strain_means_TD6.csv        replicate means of the nine strains, proteins with all nine (996)
        output/intermediate/fig5_survival.tsv           proteins with a wild-type rate above 0.005 per h in both datasets (697)
        output/intermediate/fig5_meta.json              summary numbers (extended by build_halflife_panels.py)
        output/intermediate/fig5_escape_keywords.tsv
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu, rankdata
import numpy.linalg as la
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

SRC = paths.need(paths.intermediate("per_protein_kdeg_lab_and_gupta_TD6_tmin0.csv"))
MINK = 0.005                     # need measurable WT degradation in both datasets

d = pd.read_csv(SRC)
pairs = {"G_WT": ["G_WT_1", "G_WT_2"], "G_clpP": ["G_clpP_1", "G_clpP_2"],
         "G_lon": ["G_lon_1", "G_lon_2"], "G_hslV": ["G_hslV_1", "G_hslV_2"],
         "G_TKO": ["G_TKO_1", "G_TKO_2"], "L_WT": ["L_WT_1", "L_WT_2"],
         "L_dyeaG": ["L_dyeaG_1", "L_dyeaG_2"], "L_dyeaH": ["L_dyeaH_1", "L_dyeaH_2"],
         "L_dycgB": ["L_dycgB_1", "L_dycgB_2"]}
m = pd.DataFrame({k: d[v].mean(1) for k, v in pairs.items()})
m["g"] = d.g
m = m[m[list(pairs)].notna().all(1)]
# the replicate means of the proteins quantified in all nine strains, read by build_halflife_panels.py
m.to_csv(paths.intermediate("strain_means_TD6.csv"), index=False)

# survival = the fraction of a protein's own WT degradation that a knockout leaves behind.
# The two survival fractions share no measurement - one is entirely Gupta's experiment, the
# other entirely ours - so any relationship between them cannot be a shared-denominator artefact.
for lab, ko, wt in (("canon", "G_TKO", "G_WT"), ("yeaG", "L_dyeaG", "L_WT"),
                    ("yeaH", "L_dyeaH", "L_WT"), ("ycgB", "L_dycgB", "L_WT"),
                    ("clpP", "G_clpP", "G_WT"), ("lon", "G_lon", "G_WT"),
                    ("hslV", "G_hslV", "G_WT")):
    m[f"surv_{lab}"] = (m[ko] / m[wt]).clip(0, 1.5)
ok = m[(m.G_WT > MINK) & (m.L_WT > MINK)].copy()

bulk = {k: round(float(m[k].median() / m["G_WT" if k.startswith("G_") else "L_WT"].median()), 3)
        for k in pairs}
r_raw, p_raw = spearmanr(ok.surv_canon, ok.surv_yeaG)
Z = np.column_stack([rankdata(ok.surv_canon), rankdata(ok.surv_yeaG),
                     rankdata(ok.G_WT), rankdata(ok.L_WT)])
P = la.inv(np.corrcoef(Z.T))
partial = float(-P[0, 1] / np.sqrt(P[0, 0] * P[1, 1]))
ok["wtq"] = pd.qcut(ok.G_WT, 4, labels=False)
byq = {int(b) + 1: round(float(spearmanr(s.surv_canon, s.surv_yeaG)[0]), 3)
       for b, s in ok.groupby("wtq")}
hi = ok[ok.surv_canon > ok.surv_canon.quantile(.75)]
lo = ok[ok.surv_canon < ok.surv_canon.quantile(.25)]

meta = {
 "source": os.path.basename(SRC), "n_all_nine_strains": len(m), "n_analysis": len(ok), "min_wt_k": MINK,
 "bulk_survival_vs_own_WT": bulk,
 "headline": ("deleting yeaG alone leaves %.0f%% of bulk degradation; deleting all three "
              "canonical proteases leaves %.0f%%") % (100*bulk["L_dyeaG"], 100*bulk["G_TKO"]),
 "per_protein": {
   "spearman_surv_canon_vs_surv_yeaG": round(float(r_raw), 3), "p": float(p_raw),
   "partial_controlling_both_WT_rates": round(partial, 3),
   "by_WT_quartile": byq,
   "least_explained_by_canonical": {"n": len(hi),
        "median_survival_in_dyeaG": round(float(hi.surv_yeaG.median()), 2)},
   "best_explained_by_canonical": {"n": len(lo),
        "median_survival_in_dyeaG": round(float(lo.surv_yeaG.median()), 2)},
   "mannwhitney_p": float(mannwhitneyu(hi.surv_yeaG, lo.surv_yeaG).pvalue)},
 "single_ko_bulk": {k: bulk[k] for k in ("L_dyeaG", "L_dyeaH", "L_dycgB",
                                         "G_clpP", "G_lon", "G_hslV", "G_TKO")},
}
# gene symbol in lower case and the cellular concentration of the earlier survey (its Table S6, joined on the gene name),
# read by the partition of Fig. 5G
ok["gl"] = ok.g.str.lower()
_s6 = pd.read_excel(paths.external("gupta2024", "MOESM9.xlsx"), sheet_name="TableS6", header=4)
_s6 = _s6.assign(gl=_s6["Gene name"].astype(str).str.lower().str.strip()).drop_duplicates("gl").set_index("gl")
ok["conc"] = pd.to_numeric(_s6["Concentration (M)"], errors="coerce").reindex(ok.gl).to_numpy()
ok.to_csv(paths.intermediate("fig5_survival.tsv"), sep="\t", index=False)
json.dump(meta, open(paths.intermediate("fig5_meta.json"), "w"), indent=1)
print(json.dumps(meta, indent=1))

# ---------------------------------------------------------------------------
# Which proteins escape. Ribosomal proteins ARE RNA-binding,
# so the RNA-binding signal has to be tested with them removed. Keyword enrichment is therefore
# computed on the NON-RIBOSOMAL set, with ribosomal proteins reported separately as their own
# category - otherwise the panel would credit "RNA-binding" with an effect that is the ribosome.
from scipy.stats import fisher_exact

tp2 = pd.read_csv(paths.data("annotation", "uniprot_keywords_by_gene.csv")); tp2["gl"] = tp2.g.str.lower()
e = ok.assign(gl=ok.g.str.lower()).merge(tp2[["gl", "kw"]], on="gl", how="left")
e["escape"] = e.surv_yeaG > 0.5
e["kws"] = e.kw.astype(str).apply(lambda s: {x.strip() for x in s.split(";")})
e["rib"] = e.kws.apply(lambda s: "Ribosomal protein" in s)
nr = e[~e.rib]

def enrich(frame, key):
    f = frame.kws.apply(lambda s: key in s)
    a = int((f & frame.escape).sum()); b = int((f & ~frame.escape).sum())
    c = int((~f & frame.escape).sum()); d = int((~f & ~frame.escape).sum())
    if a + b < 12:
        return None
    orr, p = fisher_exact([[a, b], [c, d]])
    return {"keyword": key, "n": a + b, "escapers": a, "pct_escape": 100 * a / (a + b),
            "OR": float(orr), "p": float(p)}

keys = sorted({k for s in nr.kws for k in s})
rows = [r for r in (enrich(nr, k) for k in keys) if r]
kw = pd.DataFrame(rows).sort_values("p")
kw.to_csv(paths.intermediate("fig5_escape_keywords.tsv"), sep="\t", index=False)

rib_stat = {"n": int(e.rib.sum()), "pct_escape": round(100 * e.escape[e.rib].mean(), 1),
            "median_survival": round(float(e.surv_yeaG[e.rib].median()), 2)}
mart = {}
for k in ("DNA-binding", "RNA-binding", "rRNA-binding", "Transcription regulation"):
    allp, nonrib = enrich(e, k), enrich(nr, k)
    mart[k] = {"all": {kk: round(v, 3) if isinstance(v, float) else v for kk, v in allp.items()},
               "excluding_ribosomal": ({kk: round(v, 3) if isinstance(v, float) else v
                                        for kk, v in nonrib.items()} if nonrib else None)}
meta["escape"] = {"threshold_survival": 0.5, "n_escapers": int(e.escape.sum()),
                  "baseline_pct": round(100 * e.escape.mean()),
                  "ribosomal": rib_stat, "dna_rna_test": mart,
                  "note": "keyword enrichment in fig5_escape_keywords.tsv excludes ribosomal proteins"}
json.dump(meta, open(paths.intermediate("fig5_meta.json"), "w"), indent=1)
print("\nribosomal:", rib_stat)
for k, v in mart.items():
    a, n = v["all"], v["excluding_ribosomal"]
    print(f"  {k:26s} all: {a['pct_escape']:.0f}% OR {a['OR']:.2f} p={a['p']:.2g}"
          + (f"   |  non-ribosomal: {n['pct_escape']:.0f}% OR {n['OR']:.2f} p={n['p']:.2g}"
             if n else "   |  too few without ribosomes"))
