"""Supplementary Fig. S3A: which UniProt keywords mark proteins the YeaG pathway degrades or spares, tested without a cut.

For each keyword, are its proteins' survivals in dyeaG lower or higher than everyone else's?
Mann-Whitney U, two-sided, reported as the rank-biserial effect

    r = P(other > keyword) - P(keyword > other)      in [-1, 1]

POSITIVE r = the keyword's proteins keep LESS of their degradation in dyeaG, i.e. are degraded by
the pathway (the panel's gold side); negative = they escape (grey).

Ribosomal proteins are RNA-binding, so keyword statistics are computed on the NON-ribosomal proteins and the
ribosome is tested as its own row (ribosomal against all others). Otherwise "RNA-binding" is credited with an
effect that belongs to the ribosome.

Reads   output/intermediate/fig5_survival.tsv, data/processed/annotation/uniprot_keywords_by_gene.csv
Writes  output/intermediate/fig5_keywords_rank.tsv and fig5_keywords_rank.json.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

MIN_N = 12
sv = pd.read_csv(paths.need(paths.intermediate("fig5_survival.tsv")), sep="\t")
kw = pd.read_csv(paths.data("annotation", "uniprot_keywords_by_gene.csv"))[["g", "kw"]]
kw["gl"] = kw.g.str.lower()
e = sv.assign(gl=sv.g.str.lower()).merge(kw[["gl", "kw"]], on="gl", how="left")
e = e.dropna(subset=["surv_yeaG"])
e["kws"] = e.kw.astype(str).apply(lambda s: {x.strip() for x in s.split(";")})
e["rib"] = e.kws.apply(lambda s: "Ribosomal protein" in s)


def test(inside, outside):
    u = mannwhitneyu(inside, outside, alternative="two-sided")
    n1, n2 = len(inside), len(outside)
    p_in_greater = u.statistic / (n1 * n2)          # P(inside > outside) + ties/2
    return {"n": int(n1), "median_surv": round(float(np.median(inside)), 3),
            "r": round(float(1 - 2 * p_in_greater), 3), "p": float(u.pvalue)}


rows = []
nr = e[~e.rib]
for k in sorted({x for s in nr.kws for x in s if x and x != "nan"}):
    m = nr.kws.apply(lambda s: k in s)
    if m.sum() < MIN_N or (~m).sum() < MIN_N:
        continue
    rows.append({"keyword": k, **test(nr.surv_yeaG[m], nr.surv_yeaG[~m])})
tab = pd.DataFrame(rows).sort_values("p")
tab.to_csv(paths.intermediate("fig5_keywords_rank.tsv"), sep="\t", index=False)
rib = test(e.surv_yeaG[e.rib], e.surv_yeaG[~e.rib])
checks = {k: (tab[tab.keyword == k].iloc[0].to_dict() if (tab.keyword == k).any() else None)
          for k in ("DNA-binding", "RNA-binding", "Transcription regulation")}
checks["RNA-binding, ribosome INCLUDED"] = test(
    e.surv_yeaG[e.kws.apply(lambda s: "RNA-binding" in s)],
    e.surv_yeaG[~e.kws.apply(lambda s: "RNA-binding" in s)])
out = {"method": "Mann-Whitney U two-sided on surv_yeaG, keyword vs rest of non-ribosomal proteins; "
                 "r = rank-biserial, positive = degraded by the pathway",
       "n_proteins": int(len(e)), "n_nonribosomal": int(len(nr)), "min_n": MIN_N,
       "ribosomal": rib, "checks": checks}
json.dump(out, open(paths.intermediate("fig5_keywords_rank.json"), "w"), indent=1)
print(f"{len(tab)} keywords testable; ribosomal: {rib}")
print(tab[tab.p < .01].head(20).to_string(index=False))
print(json.dumps(checks, indent=1))
