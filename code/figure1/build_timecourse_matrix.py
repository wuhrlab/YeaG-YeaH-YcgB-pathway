"""Protein matrix of the nitrogen-starvation time course (prefractionated TMTpro 18-plexes, three replicates),
its k-means clusters and its regulon annotation.

Normalisation: each channel scaled so the median protein = 1 and each protein divided by its own mean over the
18 channels (iterated, see below). The values are COMPOSITIONAL (fraction of total protein), not per mL of culture.

Reads   data/processed/timecourse_tmt/ (through code/common/load_prefrac.py)
        data/external/regulondb/NetworkSigmaGene.tsv, NetworkRegulatorGene.tsv  (RegulonDB release 13.5)
Writes  output/intermediate/fig1_trajectories_A1_k5.csv   log2 relative abundance, mean of the replicates, with the cluster
        output/intermediate/fig1_sem_k5.csv               SEM of the three replicates
        output/intermediate/fig1_annotation_k5.csv        regulon membership, ribosomal proteins, cluster
        output/intermediate/fig1_z.npy, fig1_meta_k5.txt  the clustered matrix and the settings of the run

Usage: python -I -B build_timecourse_matrix.py [k]      (k = 5, the default, is the number of clusters of the paper)
"""
import sys, os, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
from load_prefrac import load_all, relative, TIMES, ONSET, ONSET_IDX
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

SEED, NINIT = 20260921, 50
K = int(sys.argv[1]) if len(sys.argv) > 1 else 5   # k = 5 is the number of clusters used in the paper

print("== load ==")
reps = load_all(min_sn=100)
common = sorted(set.intersection(*[set(v.index) for v in reps.values()]))
print(f"  per-rep {[len(v) for v in reps.values()]}, quantified in all 3: {len(common)}")

# RELATIVE ABUNDANCE: each row is normalised by its mean (so the row sums to the number of columns), and the
# channel / row-mean pair is applied before and after the normalisation.
#
# The two constraints fight each other: renormalising every row to its own mean shifts the
# channel medians, and recentring the channels shifts the row means back off 1. So the pair is
# ITERATED (Sinkhorn / iterative proportional fitting) rather than applied once:
#
#     row-mean normalise                     (makes proteins comparable)
#     repeat N_ITER times:
#         centre each channel on the median protein   (corrects channel loading)
#         renormalise each row to its own mean        (restores sum = n_channels)
#
# Ending on the row step means every row sums to n_channels EXACTLY; the channel medians are
# then satisfied only approximately, and the residual is printed below so it is visible.
N_ITER = 2

def rownorm(l):
    lin = 2 ** l
    return np.log2(lin.div(lin.mean(1), axis=0))

L = {}
for k, v in reps.items():
    l = relative(v.loc[common])                 # row-mean normalise, before
    for it in range(N_ITER):
        ch = l.median(0)
        l = rownorm(l.sub(ch, axis=1))          # channel, then row-mean again
        if k == list(reps)[0]:
            print(f"    {k} iter {it+1}: channel correction applied |max| "
                  f"{ch.abs().max():.5f} log2, residual channel median after row step "
                  f"{l.median(0).abs().max():.5f}")
    L[k] = l
X = sum(L.values()) / len(L)                    # geometric mean across replicates
# averaging breaks both constraints again, so run the same cycle on the averaged matrix
for _ in range(N_ITER):
    X = rownorm(X.sub(X.median(0), axis=1))
X.columns = TIMES
sem = (pd.concat(L).groupby(level=1).std() / np.sqrt(len(L))); sem.columns = TIMES
_rs = (2 ** X).sum(1)
print(f"  relative abundance: every row sums to n_channels = {len(TIMES)} "
      f"(observed {_rs.min():.6f} .. {_rs.max():.6f})")
print(f"  residual channel median across proteins: |max| {X.median(0).abs().max():.5f} log2 "
      f"({100*(2**X.median(0).abs().max()-1):.2f} %)")

# --- sanity: channel order / onset, from the data ---
ntr = [g for g in ['glnA','glnK','amtB','glnG','astA','astC'] if g in X.index]
base = X[TIMES[:3]].mean(1)
ind = X.loc[ntr].sub(base.loc[ntr], axis=0).mean(0)
first = [t for t, v in ind.items() if v > 0.5][0]
print(f"  Ntr markers ({','.join(ntr)}) first exceed +0.5 log2 at t = {first} h; growth-cessation onset = {ONSET} h")
print(f"  yeaG dynamic range {X.loc['yeaG'].max()-X.loc['yeaG'].min():.2f} log2")

# --- unbiased clustering, NOT z-scored ---
# Dividing by each protein's own SD across time would rescale a flat protein's noise to full amplitude, so
# flat proteins would be assigned to a shape cluster on the basis of noise. Clustering on log2
# relative abundance instead lets genuinely flat proteins form a genuinely flat cluster.
Z = X.copy()
km = KMeans(K, random_state=SEED, n_init=NINIT).fit(Z.values)
lab = pd.Series(km.labels_, index=X.index)
# order clusters by time of their peak
order = {c: i for i, c in enumerate(lab.groupby(lab).apply(lambda s: X.loc[s.index].mean(0).values.argmax()).sort_values().index)}
lab = lab.map(order)
print(f"  k-means k={K} seed={SEED}: sizes {lab.value_counts().sort_index().tolist()}")
aris = [adjusted_rand_score(lab, pd.Series(KMeans(K, random_state=s, n_init=NINIT).fit(Z.values).labels_, index=X.index).map(
        {c: i for i, c in enumerate(pd.Series(KMeans(K, random_state=s, n_init=NINIT).fit(Z.values).labels_, index=X.index).groupby(
         pd.Series(KMeans(K, random_state=s, n_init=NINIT).fit(Z.values).labels_, index=X.index)).apply(
         lambda t: X.loc[t.index].mean(0).values.argmax()).sort_values().index)}))
        for s in [1, 7, 42, 2026]]
print(f"  ARI vs 4 other seeds: {np.round(aris,3).tolist()}")

# --- annotation: regulons + ribosome ---
# Curated sets from RegulonDB (regulator -> gene and sigma factor -> gene networks).
sg = pd.read_csv(paths.external("regulondb", "NetworkSigmaGene.tsv"), sep="\t", comment="#", header=None,
                 names=["sigma","gene","fn","ev","conf"], usecols=[0,1,2,3,4])
rg = pd.read_csv(paths.external("regulondb", "NetworkRegulatorGene.tsv"), sep="\t", comment="#", header=None,
                 names=["id","tf","tfgene","gid","gene","fn","conf"], usecols=range(7))
low = {g.lower(): g for g in X.index}
def members(s):
    return X.index.isin([low[g] for g in s if g in low])
ann = pd.DataFrame(index=X.index)
ann["ribosomal"]   = X.index.str.match(r"^(rpl|rps|rpm)[a-z]$", case=False)
ann["ntrc"]        = members(set(rg.loc[rg.tf.astype(str).str.lower()=="ntrc","gene"].str.strip().str.lower()))
ann["flia"]        = members(set(sg.loc[sg.sigma=="sigma28","gene"].str.strip().str.lower()))
for key, sig in [("rpoN","sigma54"), ("rpoS","sigma38"), ("rpoH","sigma32"),
                 ("rpoE","sigma24"), ("rpoD","sigma70"), ("fecI","sigma19")]:
    ann[key] = members(set(sg.loc[sg.sigma==sig,"gene"].str.strip().str.lower()))
ann["cluster"]     = lab
print("  set sizes: " + ", ".join(f"{k} {int(ann[k].sum())}" for k in
      ["ntrc","rpoN","rpoS","rpoH","rpoE","flia","fecI","rpoD","ribosomal"]))

out = X.copy(); out.insert(0, "cluster", lab)
out.to_csv(paths.intermediate(f"fig1_trajectories_A1_k{K}.csv"))
ann.to_csv(paths.intermediate(f"fig1_annotation_k{K}.csv"))
sem.to_csv(paths.intermediate(f"fig1_sem_k{K}.csv"))
np.save(paths.intermediate("fig1_z.npy"), Z.values)
with open(paths.intermediate(f"fig1_meta_k{K}.txt"), "w") as f:
    f.write(f"n_proteins={len(common)}\nseed={SEED}\nk={K}\nn_init={NINIT}\n"
            f"normalisation=iterated_channel_then_row_mean\nn_iter={N_ITER}\n"
            f"row_sum={len(TIMES)}_exact  residual_channel_median_log2={X.median(0).abs().max():.5f}\n"
            f"reference_y1=each protein's mean over the 18 sampled timepoints (7 precede onset)\n"
            f"cluster_sizes={lab.value_counts().sort_index().tolist()}\nARI_other_seeds={np.round(aris,3).tolist()}\n"
            f"ntr_onset_h={first}\ngrowth_onset_h={ONSET}\n")
print("\n== per-cluster composition ==")
tab = ann.groupby("cluster")[["ribosomal", "ntrc", "flia"]].sum()
tab["n"] = lab.value_counts().sort_index()
tab["24h_vs_onset"] = [2**(X.loc[lab[lab == c].index, 24.0].mean() - X.loc[lab[lab == c].index, ONSET].mean()) for c in tab.index]
print(tab.to_string())
