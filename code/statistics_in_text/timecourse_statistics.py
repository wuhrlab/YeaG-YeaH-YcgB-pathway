"""Numbers quoted in the text for the nitrogen-starvation time course (Results, legends of Figure 1 and
Supplementary Figure S1, Supplementary Methods "Analysis of the time course").

Reads   output/intermediate/fig1_trajectories_A1_k5.csv, fig1_annotation_k5.csv    (code/figure1/build_timecourse_matrix.py)
        output/intermediate/candidates_ranked.csv, template_distance_all_proteins.csv,
        candidate_set_MEROPS_AAA_cytoplasm_facing.tsv                               (code/figure1/build_candidate_ranking.py,
                                                                                     code/annotation/candidate_set.py)
Prints the numbers; nothing is written. The number of curated candidates (70) is printed by build_candidate_ranking.py.

Usage:  python -I -B timecourse_statistics.py
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import hypergeom
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
paths.use("figure1")
import panel_a

X = pd.read_csv(paths.need(paths.intermediate("fig1_trajectories_A1_k5.csv")), index_col=0)
lab = X.pop("cluster"); X.columns = [float(c) for c in X.columns]
ann = pd.read_csv(paths.need(paths.intermediate("fig1_annotation_k5.csv")), index_col=0)
q = pd.read_csv(paths.need(paths.intermediate("candidates_ranked.csv")))
D = pd.read_csv(paths.need(paths.intermediate("template_distance_all_proteins.csv")), index_col=0)["dist_ramp"]
pool = pd.read_csv(paths.need(paths.intermediate("candidate_set_MEROPS_AAA_cytoplasm_facing.tsv")), sep="\t")
T = np.array(X.columns, float); N = len(X)
PRE = [t for t in T if t < 6.0]                                   # pre-onset baseline: the six samples from 3 to 5.75 h
assert PRE == [3.0, 4.0, 5.0, 5.25, 5.5, 5.75]
F = X.sub(X[PRE].mean(axis=1), axis=0)                            # log2 fold change over the pre-onset baseline
fold = lambda g: 2 ** F.loc[g]
P = lambda g: g[0].upper() + g[1:]

print("TIME COURSE")
print(f"  proteins quantified in all three replicates: {N:,}; samples: {len(T)} ({T.min():g} to {T.max():g} h)")
a = panel_a.arrest()
print("  growth arrest of cultures 1, 2, 3 at " + ", ".join("%g" % x["t"] for x in a) + " h")
ntr = ["glnA", "glnK", "amtB", "glnG", "astA", "astC"]
print("  Ntr markers, log2 change over the pre-onset baseline at 6.25 h: "
      + ", ".join(f"{P(g)} {F.loc[g, 6.25]:+.2f}" for g in ntr) + f"; all above 0.5: {bool((F.loc[ntr, 6.25] > .5).all())}")

print("\nCANDIDATES AND THE INDUCTION TEMPLATE")
print(f"  cytoplasm-facing proteins with a MEROPS cross-reference or an AAA+ Pfam domain: {pool.Entry.nunique()}")
kl = q.klass.replace({"uncharacterised": "peptidase"}).value_counts().to_dict()
print(f"  curated candidates quantified in the time course: {len(q)}; by class {kl}")
y = fold("yeaG"); imax = int(np.argmax(y.values))
print(f"  YeaG: highest fold change over baseline {y.max():.1f} (at {T[imax]:g} h); lowest from then on {y.iloc[imax:].min():.1f}; "
      f"lowest from 6.75 h on {y[[t for t in T if t >= 6.75]].min():.1f}")
closer = list(D.index[D < D["yeaG"]])
print(f"  distance of YeaG to the template {D['yeaG']:.2f} (log2 RMS); median over all {N:,} proteins {D.median():.2f}, "
      f"mode of the histogram (46 bin edges from 0 to the maximum) at "
      f"{(lambda h: (h[1][h[0].argmax()] + h[1][h[0].argmax() + 1]) / 2)(np.histogram(D, bins=np.linspace(0, D.max(), 46))):.2f}")
print(f"  proteins closer to the template than YeaG: {', '.join(P(g) for g in closer)} ({len(closer)})")
top = q.sort_values("dist").head(10)
print(f"  the ten closest candidates: {', '.join(P(g) for g in top.gene)}; distance of the tenth {top.dist.iloc[-1]:.2f}")
c = fold("clpA")
print(f"  ClpA: {c[6.75]:.1f}-fold at 6.75 h (its highest value: {bool(c.idxmax() == 6.75)}), {c[24.0]:.2f} of baseline at 24 h")
post = [t for t in T if t >= 6.25]
rest = ["clpP", "clpX", "lon", "hslV", "hslU", "ftsH"]
print("  from the arrest of growth (6.25 h) on, lowest to highest fold of baseline: "
      + "; ".join(f"{P(g)} {fold(g)[post].min():.2f} to {fold(g)[post].max():.2f}" for g in rest)
      + f"; all six between {min(fold(g)[post].min() for g in rest):.2f} and {max(fold(g)[post].max() for g in rest):.2f}")

# rank of YeaG among the candidates under the three templates (the templates of build_candidate_ranking.py)
UP = np.log2(10); i0, i1 = list(T).index(6.0), list(T).index(7.0)
def template(kind):
    v = np.zeros(len(T))
    if kind == "ramp": v[i0:i1] = UP * np.linspace(.25, 1, i1 - i0); v[i1:] = UP
    elif kind == "step at 6.0 h": v[i0:] = UP
    else: v[i1:] = UP
    return v
for kind in ("ramp", "step at 6.0 h", "step at 7.0 h"):
    d = pd.Series(np.sqrt(((F.to_numpy() - template(kind)) ** 2).mean(1)), index=X.index)
    if kind == "ramp": assert np.allclose(d[D.index], D, rtol=0, atol=1e-12)
    r = d[q.gene].sort_values()
    print(f"  template {kind}: YeaG is candidate number {list(r.index).index('yeaG') + 1} of {len(r)}; first three {', '.join(P(g) for g in r.index[:3])}")

print("\nCLUSTERS AND REGULONS (Supplementary Figure S1)")
sizes = lab.value_counts().sort_index()
print("  cluster sizes 1 to 5: " + " / ".join(f"{n:,}" for n in sizes) + f" = {sizes.sum():,}")
print("  cluster of YeaG, YeaH, YcgB: " + ", ".join(str(int(lab[g]) + 1) for g in ("yeaG", "yeaH", "ycgB")))
REGS = ["ntrc", "rpoN", "rpoS", "rpoH", "rpoE", "flia", "fecI", "rpoD", "ribosomal"]      # the nine columns of panel B
OBS = np.zeros((len(sizes), len(REGS)), int); PV = np.ones(OBS.shape)
for i, cl in enumerate(sorted(lab.unique())):
    idx = lab[lab == cl].index
    for j, key in enumerate(REGS):
        OBS[i, j] = int(ann.loc[idx, key].sum()); PV[i, j] = hypergeom.sf(OBS[i, j] - 1, N, int(ann[key].sum()), len(idx))
o = PV.flatten().argsort(); bh = np.empty(PV.size)                 # Benjamini-Hochberg over the 45 tests, as in the figure
bh[o] = np.minimum.accumulate((PV.flatten()[o] * PV.size / (np.arange(PV.size) + 1))[::-1])[::-1].clip(0, 1); bh = bh.reshape(PV.shape)
print("  quantified set sizes: " + ", ".join(f"{k} {int(ann[k].sum())}" for k in REGS))
for i in range(OBS.shape[0]):
    for j, key in enumerate(REGS):
        if bh[i, j] < .05:
            print(f"  cluster {i + 1}: {OBS[i, j]} of {int(ann[key].sum())} {key} proteins, q = {bh[i, j]:.0e}")
print(f"  NtrC targets also in the sigma-54 set: {int((ann.ntrc & ann.rpoN).sum())} of {int(ann.ntrc.sum())}; "
      f"sigma-70 set: {int(ann.rpoD.sum()):,} of {N:,}")
for name, key in (("NtrC regulon", "ntrc"), ("FliA regulon", "flia"), ("ribosomal proteins", "ribosomal")):
    m = ann[key].values.astype(bool)
    print(f"  {name}: n = {int(m.sum())}, set mean at 24 h over the pre-onset mean {2 ** (X[m].mean(0).iloc[-1] - X[m].mean(0)[PRE].mean()):.2f}")
