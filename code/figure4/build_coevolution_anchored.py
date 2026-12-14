"""Co-evolution with YeaG, proteome-wide: the anchor-corrected score (first step of the Figure 4 chain).

Anchored on YeaG ALONE, so that YeaH and YcgB compete with every other protein on equal terms.

STATISTIC. A protein's raw co-evolution score (mean of its 50 strongest inter-protein column pairs)
is mostly a property of that protein - alignment depth and variability - not of the pair. The
score against YeaG is therefore corrected by the protein's mean score against 24 unrelated
reference anchors:  excess = score_vs_yeaG - mean(score vs 24 anchors).  The z = excess / sd is
written as well but not used for the ranking, because sd carries its own depth dependence.
Reciprocity (anchoring on YeaH and on YcgB) and the background of arbitrary anchors are stored
in the meta file.

Reads   data/processed/coevolution/proteome_screen.tsv   raw scores of every protein against 27 anchors
Writes  output/intermediate/coev_yeaG_anchored.tsv, output/intermediate/fig4_meta.json
"""
import numpy as np, pandas as pd, json
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

SRC = paths.data("coevolution", "proteome_screen.tsv")
PATH = {"P0ACY3": "yeaG", "P76235": "yeaH", "P29013": "ycgB"}
ANCHOR = "P0ACY3"                                              # YeaG, and only YeaG

d = pd.read_csv(SRC, sep="\t")
anch = [c[3:] for c in d.columns if c.startswith("vs_")]
REF = [a for a in anch if a not in PATH]                       # 24 unrelated reference anchors
acc, gene = d.acc.to_numpy(), d.gene.to_numpy()

def panel(refs):
    """each protein's scores against `refs`, with its own column blanked so a reference
    anchor never sits in its own panel."""
    S = d[[f"vs_{r}" for r in refs]].to_numpy(float)
    return np.where(np.array([[a == r for r in refs] for a in acc]), np.nan, S)

def screen(anchor, refs):
    S = panel(refs)
    mu, sd = np.nanmean(S, 1), np.nanstd(S, 1, ddof=1)
    out = pd.DataFrame({"acc": acc, "gene": gene, "len": d["len"], "ndepth": d.ndepth,
                        "n_ref": (~np.isnan(S)).sum(1), "score": d[f"vs_{anchor}"],
                        "ref_mean": mu, "ref_sd": sd})
    out["excess"] = out.score - out.ref_mean
    out["z"] = out.excess / out.ref_sd
    out = out[out.acc != anchor].sort_values("excess", ascending=False).reset_index(drop=True)
    out.insert(0, "rank", np.arange(1, len(out) + 1))
    return out

main = screen(ANCHOR, REF)
main.to_csv(paths.intermediate("coev_yeaG_anchored.tsv"), sep="\t", index=False, float_format="%.6g")

meta = {"source": os.path.relpath(SRC, paths.ROOT), "anchor": "yeaG (P0ACY3) alone", "n_proteins": int(len(main)),
        "n_reference_anchors": len(REF),
        "reference_anchors": [f"{a}:{d.gene[d.acc == a].iloc[0]}" for a in REF],
        "statistic": "excess = score_vs_yeaG - mean(score vs 24 unrelated anchors)"}

for g in ("ycgB", "yeaH"):
    r = main[main.gene == g].iloc[0]
    meta[g] = {"rank": int(r["rank"]), "excess": float(r.excess), "z": float(r.z),
               "score_vs_yeaG": float(r.score), "ref_mean": float(r.ref_mean)}
meta["excess_quantiles"] = {q: float(main.excess.quantile(q)) for q in (.5, .95, .99, .999)}

# depth-matched: the depth confound runs against deep proteins, so check they still lead
main["dbin"] = pd.qcut(main.ndepth, 10, labels=False)
meta["depth_matched"] = {}
for g in ("ycgB", "yeaH"):
    r = main[main.gene == g].iloc[0]; b = main[main.dbin == r.dbin]
    meta["depth_matched"][g] = {"decile": int(r.dbin) + 1, "n_in_decile": int(len(b)),
                                "rank_in_decile": int((b.excess > r.excess).sum()) + 1,
                                "decile_95th": float(b.excess.quantile(.95))}

# reciprocity: anchor on each pathway member alone against the same reference panel
meta["reciprocity"] = {}
for a, g in PATH.items():
    r = screen(a, REF)
    meta["reciprocity"][g] = {o: int(r["rank"][r.gene == o].iloc[0])
                              for o in PATH.values() if o != g}
    meta["reciprocity"][g]["top5"] = list(r.gene.head(5))

# background: anchoring on an arbitrary reference protein. Its top hit is that protein's own
# paralog or pathway partner (lolC->lolE, guaC->guaB, dapA->yjhH), which is the screen's
# positive control - and the reason the homology test below is required.
bg = []
for a in REF:
    r = screen(a, [x for x in REF if x != a])
    bg.append({"anchor": d.gene[d.acc == a].iloc[0], "top": r.gene.iloc[0],
               "excess": float(r.excess.iloc[0])})
meta["background_arbitrary_anchor"] = {
    "note": "top hit when anchoring on each unrelated reference in turn",
    "median_top_excess": float(np.median([b["excess"] for b in bg])), "per_anchor": bg}

meta["confounds"] = {f"spearman_excess_{c}": float(main.excess.corr(main[c], method="spearman"))
                     for c in ("ndepth", "len", "ref_mean", "ref_sd")}
json.dump(meta, open(paths.intermediate("fig4_meta.json"), "w"), indent=1)

print(f"anchored on YeaG alone, {len(main)} proteins, {len(REF)} reference anchors")
print(main.head(12)[["rank", "gene", "score", "ref_mean", "excess", "z"]]
      .to_string(index=False, float_format=lambda v: f"{v:.4f}"))
print("\nreciprocity:", {k: {kk: vv for kk, vv in v.items() if kk != 'top5'}
                         for k, v in meta["reciprocity"].items()})
print("depth-matched:", meta["depth_matched"])
print("wrote coev_yeaG_anchored.tsv + fig4_meta.json")
