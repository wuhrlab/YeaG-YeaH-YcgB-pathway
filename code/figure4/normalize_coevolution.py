"""Depth- and length-normalised co-evolution ranking (second step of the Figure 4 chain).

THE ISSUE. The anchor-corrected excess is anti-correlated with alignment depth (spearman -0.41)
and length (-0.18): short, shallow proteins have noisier mutual-information estimates and so
reach extreme excess more often by chance.

THE NORMALISATION. The scale comes from OTHER PROTEINS OF SIMILAR DEPTH AND LENGTH: for each
protein, take its k = 300 nearest neighbours in standardised (log10 depth, log10 length) space and form

    local_z = (excess - median(excess | neighbours)) / (1.4826 * MAD(excess | neighbours))

i.e. "how extreme is this protein among proteins whose alignments are equally hard to score".
Median/MAD so a handful of true partners in a neighbourhood cannot inflate their own baseline.
Proteins are ranked on local_z (column nrank).

Reported alongside a pure rank normalisation (within-decile percentile), which assumes no scale at all.

Reads   output/intermediate/coev_yeaG_anchored.tsv, data/processed/coevolution/proteome_screen.tsv
Writes  output/intermediate/coev_yeaG_normalised.tsv, output/intermediate/fig4_normalised_meta.json
"""
import json, numpy as np, pandas as pd
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

K = 300
d = pd.read_csv(paths.need(paths.intermediate("coev_yeaG_anchored.tsv")), sep="\t")
src = pd.read_csv(paths.data("coevolution", "proteome_screen.tsv"), sep="\t")
PATH = {"P0ACY3": "yeaG", "P76235": "yeaH", "P29013": "ycgB"}
REF = [c[3:] for c in src.columns if c.startswith("vs_") and c[3:] not in PATH]

X = np.column_stack([np.log10(d.ndepth.to_numpy(float)), np.log10(d["len"].to_numpy(float))])
X = (X - X.mean(0)) / X.std(0)
ex = d.excess.to_numpy(float)

med = np.empty(len(d)); mad = np.empty(len(d))
for i in range(len(d)):
    nb = np.argpartition(((X - X[i]) ** 2).sum(1), K)[:K + 1]
    nb = nb[nb != i]
    v = ex[nb]
    med[i] = np.median(v)
    mad[i] = 1.4826 * np.median(np.abs(v - med[i]))
d["local_med"], d["local_mad"] = med, mad
d["local_z"] = (ex - med) / mad

# pure rank normalisation, no scale assumption at all
d["dbin"] = pd.qcut(d.ndepth, 10, labels=False)
d["pct_in_decile"] = d.groupby("dbin").excess.rank(pct=True)

nz = d.sort_values("local_z", ascending=False).reset_index(drop=True)
nz.insert(0, "nrank", np.arange(1, len(nz) + 1))
# The rows are written in order of alignment depth: the order of the table from which Figure 4 was drawn
# (the grey points of panel B overlap, so the order in which they are drawn decides a few hundred pixels).
nz.sort_values("ndepth").to_csv(paths.intermediate("coev_yeaG_normalised.tsv"), sep="\t", index=False, float_format="%.6g")

print(f"k = {K} neighbours in (log depth, log length)\n")
print("confound check                     raw excess   local_z")
for c in ("ndepth", "len"):
    print(f"  spearman vs {c:8s}          {d.excess.corr(d[c],method='spearman'):+7.3f}   "
          f"{d.local_z.corr(d[c],method='spearman'):+7.3f}")
print(f"\n{'rank':>4s} {'gene':7s} {'len':>4s} {'depth':>6s} {'excess':>7s} {'local_z':>8s} "
      f"{'raw rk':>7s} {'decile pct':>11s}")
for i in range(12):
    r = nz.iloc[i]
    print(f"{int(r.nrank):4d} {r.gene:7s} {int(r['len']):4d} {int(r.ndepth):6d} {r.excess:7.3f} "
          f"{r.local_z:8.2f} {int(r['rank']):7d} {100*r.pct_in_decile:10.2f}%")

pr = d.sort_values("pct_in_decile", ascending=False).reset_index(drop=True)
print("\ncross-check, pure within-decile rank normalisation, top 6:")
print("   " + ", ".join(f"{g}" for g in pr.gene.head(6)))
json.dump({"k": K,
           "spearman_localz_ndepth": float(d.local_z.corr(d.ndepth, method="spearman")),
           "spearman_localz_len": float(d.local_z.corr(d["len"], method="spearman")),
           "top12_local_z": [{"rank": int(r.nrank), "gene": r.gene, "local_z": float(r.local_z),
                              "excess": float(r.excess), "raw_rank": int(r["rank"]),
                              "len": int(r["len"]), "ndepth": int(r.ndepth)}
                             for _, r in nz.head(12).iterrows()],
           "top6_rank_normalised": list(pr.gene.head(6))},
          open(paths.intermediate("fig4_normalised_meta.json"), "w"), indent=1)
print("\nwrote coev_yeaG_normalised.tsv + fig4_normalised_meta.json")
