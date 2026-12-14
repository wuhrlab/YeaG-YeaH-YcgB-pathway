"""Partition of wild-type degradation between the canonical proteases, the YeaG pathway and neither (Fig. 5G).

THE WEIGHT. The "percentage of active proteome turnover per unit hour" of the earlier survey (Gupta et al. 2024,
Supplementary Note) is a MASS flux,

       sum_i MW_i * (ln2 / T_half,cap,i) * Pa_i  -  sum_i MW_i * D * Pa_i
       -------------------------------------------------------------------
                            sum_i MW_i * Pa_i

so the partition is computed both unweighted (one protein, one vote) and weighted by mass flux
(molecular weight x cellular concentration x wild-type rate).

Per protein, of its wild-type active degradation, with a = survival in the triple knockout and b = survival in dyeaG,
each limited to 0..1:
    sequential (canonical first)   canonical 1 - a,            YeaG a(1 - b),            unexplained ab
    symmetric (the figure)         canonical (1 - a)(1 + b)/2, YeaG (1 - b)(1 + a)/2,    unexplained ab
The symmetric split averages each deletion's marginal contribution over both orders of counting.

Reads   output/intermediate/fig5_survival.tsv, output/intermediate/fig5_sets.tsv,
        data/processed/annotation/UP000000625_83333.fasta (molecular weights)
Writes  output/intermediate/fig5_decomposition.json
"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

MW_AA = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                 [71.08, 103.14, 115.09, 129.12, 147.18, 57.05, 137.14, 113.16, 128.17, 113.16,
                  131.19, 114.10, 97.12, 128.13, 156.19, 87.08, 101.10, 99.13, 186.21, 163.18]))
FASTA = paths.data("annotation", "UP000000625_83333.fasta")


def masses():
    """gene symbol (lowercase) -> molecular weight in Da, from the reference proteome."""
    import re
    seqs, key, cur = {}, None, []
    for ln in open(FASTA):
        if ln.startswith(">"):
            if key:
                seqs[key] = "".join(cur)
            m = re.search(r"GN=(\S+)", ln)
            key = m.group(1).lower() if m else None
            cur = []
        elif key:
            cur.append(ln.strip())
    if key:
        seqs[key] = "".join(cur)
    return {g: sum(MW_AA.get(c, 110) for c in q) + 18.0 for g, q in seqs.items()}


def decompose(s, w, label):
    """Three parts of wild-type active degradation, weighted by w, split by tier."""
    # both survivals clipped to [0, 1] (a knockout cannot remove a negative share)
    a, b = s.surv_canon.clip(0, 1), s.surv_yeaG.clip(0, 1)
    part = {"canonical": 1 - a, "yeaG": a * (1 - b), "unexplained": a * b}
    tot = float((w * sum(part.values())).sum())
    out = {"weight": label, "n": int(len(s)), "total_pct": {}, "by_tier_pct": {}}
    for k, v in part.items():
        out["total_pct"][k] = round(100 * float((w * v).sum()) / tot, 1)
        tier_col = {"canonical": "tier_canon", "yeaG": "tier_path"}.get(k)
        if tier_col:
            d = {}
            for t in ("strict", "loose", "none"):
                m = s[tier_col] == t
                d[t] = round(100 * float((w[m] * v[m]).sum()) / tot, 1)
            out["by_tier_pct"][k] = d
    return out


s = pd.read_csv(paths.need(paths.intermediate("fig5_survival.tsv")), sep="\t")
t = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").set_index("gl")
s["tier_canon"] = s.gl.map(t.tier_canon).fillna("none")
s["tier_path"] = s.gl.map(t.tier_pooled).fillna("none")

MW = masses()
s["mw"] = s.gl.map(MW)

J = {}
ok = s.dropna(subset=["surv_canon", "surv_yeaG"])
J["per_protein"] = decompose(ok, pd.Series(1.0, index=ok.index), "unweighted (one protein, one vote)")
J["rate_sum"] = decompose(ok, ok.G_WT, "sum of k_WT, no abundance")
mf = ok.dropna(subset=["conc", "mw"])
# FLUX = MW x abundance x RATE. k_WT is the mean of the two
# datasets' wild-type rates; either alone moves the split by < 1 pp.
mf = mf.assign(k_wt=(mf.L_WT + mf.G_WT) / 2)
J["mass_flux"] = decompose(mf, mf.conc * mf.mw * mf.k_wt, "MW x abundance x k_WT - Gupta's convention")
J["mass_only"] = decompose(mf, mf.conc * mf.mw, "MW x abundance, NO rate")
# the gene-number equivalent of the same split, on the SAME proteins, so the two bars in panel F
# differ only in the weight and not in which proteins they cover
J["per_protein_same_subset"] = decompose(mf, pd.Series(1.0, index=mf.index), "one protein, one vote (flux subset)")


def shapley(frame, w, label):
    """Order-free two-player attribution (panel F).
    With a = surv_canon, b = surv_yeaG (clipped to [0,1]) the removed part 1 - ab is split by
    averaging each deletion's marginal contribution over both orders:
        canonical = ((1 - a) + b(1 - a)) / 2,  yeaG = ((1 - b) + a(1 - b)) / 2,  unexplained = ab.
    Canonical-first and yeaG-first move the split ~two-fold; this removes that choice."""
    a, b = frame.surv_canon.clip(0, 1), frame.surv_yeaG.clip(0, 1)
    part = {"canonical": ((1 - a) + b * (1 - a)) / 2, "yeaG": ((1 - b) + a * (1 - b)) / 2,
            "unexplained": a * b}
    tot = float((w * sum(part.values())).sum())
    return {"weight": label, "n": int(len(frame)), "order": "Shapley (symmetric)",
            "total_pct": {k: round(100 * float((w * v).sum()) / tot, 1) for k, v in part.items()}}


J["shapley_flux"] = shapley(mf, mf.conc * mf.mw * mf.k_wt, "MW x abundance x k_WT")
J["shapley_per_protein"] = shapley(mf, pd.Series(1.0, index=mf.index), "one protein, one vote")
# the two sequential orders on the same weights, so the legend can quote the range
for nm, w in (("flux", mf.conc * mf.mw * mf.k_wt), ("per_protein", pd.Series(1.0, index=mf.index))):
    a, b = mf.surv_canon.clip(0, 1), mf.surv_yeaG.clip(0, 1); tot = float(w.sum())
    J[f"yeaG_first_{nm}"] = {"n": int(len(mf)), "total_pct": {
        "canonical": round(100 * float((w * b * (1 - a)).sum()) / tot, 1),
        "yeaG": round(100 * float((w * (1 - b)).sum()) / tot, 1),
        "unexplained": round(100 * float((w * a * b).sum()) / tot, 1)}}

for k, v in J.items():
    print(f"\n=== {k}: {v.get('weight', v.get('order', ''))} (n={v['n']}) ===")
    print("   " + "  ".join(f"{a} {b}%" for a, b in v["total_pct"].items()))
    for seg, d in v.get("by_tier_pct", {}).items():
        print(f"   {seg:11s} by tier: " + "  ".join(f"{a} {b}%" for a, b in d.items()))
json.dump(J, open(paths.intermediate("fig5_decomposition.json"), "w"), indent=1)
print("\nwrote fig5_decomposition.json")
