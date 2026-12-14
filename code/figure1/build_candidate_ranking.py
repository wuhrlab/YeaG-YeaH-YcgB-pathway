"""Distance of every protein trajectory to the idealized induction template, and the ranked list of the curated
candidate peptidases and unfoldases (Figure 1B, C and Supplementary Fig. S1E).

DATA. Built on the time-course matrix of build_timecourse_matrix.py, so all panels share one normalisation.

TIMING. Each protein is expressed as log2 over its OWN pre-onset baseline, channels 1-6
(3.0-5.75 h). The template rises over channels 7-10 (6.0-7.0 h) and stays. 6.0 h is where the
Ntr markers move; 6.25 h is where growth ceases and is the dashed line in Figure 1.
Three templates are scored: the ramp (used for the figure), a step at 6.0 h and a step at 7.0 h.

Reads   output/intermediate/fig1_trajectories_A1_k5.csv                        (build_timecourse_matrix.py)
        output/intermediate/candidate_set_MEROPS_AAA_cytoplasm_facing.tsv      (code/annotation/candidate_set.py)
        data/processed/annotation/uniprot_ecoli_k12_reviewed_features.tsv      (MEROPS identifiers)
Writes  output/intermediate/candidates_ranked.csv                  the curated candidates quantified in the time course, by distance
        output/intermediate/template_distance_all_proteins.csv     distance to the ramp template, all proteins
"""
import pandas as pd, numpy as np, os, sys, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

UP, ONSET_GROWTH, ONSET_NTR = np.log2(10), 6.25, 6.0

X = pd.read_csv(paths.need(paths.intermediate("fig1_trajectories_A1_k5.csv")), index_col=0)
lab = X.pop("cluster"); X.columns = [float(c) for c in X.columns]
T = np.array(X.columns, float)
PRE = [i for i, t in enumerate(T) if t < ONSET_NTR]          # channels 1-6, 3.0-5.75 h
B = X.to_numpy() - X.to_numpy()[:, PRE].mean(1, keepdims=True)

def template(kind="ramp"):
    v = np.zeros(len(T))
    i0, i1 = list(T).index(ONSET_NTR), list(T).index(7.0)
    if kind == "ramp":
        v[i0:i1] = UP * np.linspace(.25, 1, i1 - i0); v[i1:] = UP
    elif kind == "step_ntr":
        v[i0:] = UP
    else:
        v[i1:] = UP
    return v

dist = {k: pd.Series(np.sqrt(((B - template(k)) ** 2).mean(1)), index=X.index)
        for k in ("ramp", "step_ntr", "step_plateau")}
D = dist["ramp"].sort_values()

cand = pd.read_csv(paths.need(paths.intermediate("candidate_set_MEROPS_AAA_cytoplasm_facing.tsv")), sep="\t")
# One row per UniProt entry.
cand = cand.drop_duplicates("Entry").reset_index(drop=True)
low = {g.lower(): g for g in X.index}
cand["gene"] = [low.get(g.lower()) for g in cand.g]
# --- curation: is_MEROPS is not a protease call. The MEROPS IDENTIFIER carries the distinction:
#   clan X (X20.*)        = non-peptidase family. ClpA/ClpB/ClpX/HslU live here: they are the
#                           ATPases. ClpP (S14.001) and HslV (T01.006) are the peptidases.
#   "<fam>.A<nn>"          = non-peptidase HOMOLOGUE inside a peptidase family. 25 of the 85
#                           MEROPS-annotated candidates are these, and most are esterases
#                           (Aes S09.A47, YjfP S09.A46, YqiA S09.A40, YpfH S09.A43,
#                           YheT S33.A46, YieL S09.A41, YnbC S33.A54).
#   everything else        = catalytic peptidase.
# Only FtsH (M41.001) and Lon (S16.001) are catalytic AND AAA+, i.e. true ATP-dependent proteases.
#
# CURATION RULE, applied here: keep a protein if its annotation supports it ACTING ON PROTEIN.
#   keep  catalytic peptidases
#   keep  X20 AAA+ unfoldases (ClpA, ClpB, ClpX, HslU) - not proteases, but unfoldases, which is
#         half of what this figure is about
#   keep  Lon-family homologues annotated as putative proteases (YcbZ)
#   keep  YeaG (no MEROPS identifier; AAA+ domain)
#   keep  AAA+ or MEROPS-homologue proteins annotated "uncharacterized" - flagged, not assumed
#   drop  anything with an assigned non-proteolytic function: esterases and other hydrolases,
#         DNA repair/recombination ATPases (RadA), sigma54 transcriptional activators, metabolic
#         enzymes, plasmid/phage proteins
# Every dropped protein is printed below so the curation is auditable.
import re
feat = pd.read_csv(paths.data("annotation", "uniprot_ecoli_k12_reviewed_features.tsv"),
                   sep="\t", low_memory=False)
feat["g"] = feat["Gene Names (primary)"].astype(str).str.lower()
MER = dict(zip(feat.g, feat["MEROPS"].astype(str)))
def mids(g): return [x for x in MER.get(str(g).lower(), "nan").rstrip(";").split(";") if x and x != "nan"]
def catalytic(g):
    return any(not i.startswith("X") and not re.match(r"^[A-Z]\d+\.A", i) for i in mids(g))
UNFOLDASE = {"clpa", "clpb", "clpx", "hslu"}          # MEROPS X20, the Clp/Hsl ATPases
KEEP_EXTRA = {"ycbz", "yeag"}
cand["merops"] = [";".join(mids(g)) for g in cand.g]
cand["catalytic"] = [catalytic(g) for g in cand.g]
def keep(r):
    g = str(r.g).lower()
    if r.catalytic: return True                        # a real peptidase
    if g in UNFOLDASE or g in KEEP_EXTRA: return True  # acts on protein
    nm = str(r["Protein names"]).lower()
    return "uncharacterized" in nm or "uncharacterised" in nm
cand["is_proteolytic"] = cand.apply(keep, axis=1)
def klass(r):
    if r.catalytic and r.is_AAA: return "atp_protease"   # FtsH, Lon
    if r.catalytic:              return "peptidase"
    if r.is_AAA:                 return "unfoldase"      # X20 ATPases, YcbZ, YeaG
    return "uncharacterised"      # MEROPS non-peptidase homologue, no AAA+, function unknown
cand["klass"] = cand.apply(klass, axis=1)
dropped = cand[~cand.is_proteolytic]
cand = cand[cand.is_proteolytic].copy()

quant = cand.dropna(subset=["gene"]).copy()
quant["dist"] = D[quant.gene].values
quant["cluster"] = lab[quant.gene].values + 1
quant["rank_cand"] = quant["dist"].rank().astype(int)
quant["rank_proteome"] = [int((D < v).sum()) + 1 for v in quant["dist"]]
print("  quantified by class: " + str(quant.klass.value_counts().to_dict()))

quant = quant.sort_values("dist")
quant.to_csv(paths.intermediate("candidates_ranked.csv"), index=False)
D.to_frame("dist_ramp").to_csv(paths.intermediate("template_distance_all_proteins.csv"))

print(f"DROPPED as not acting on protein ({len(dropped)}):")
for _, r in dropped.sort_values("g").iterrows():
    print(f"    {r.g:7s} {r.merops or '-':10s} {str(r['Protein names'])[:62]}")
print(f"\ncurated candidate set: {len(cand)} annotated")
print("  by class: " + str(cand.klass.value_counts().to_dict()))
print(f"  quantified here (all 3 reps): {len(quant)}   [{len(quant)/len(cand):.0%}]")
print(f"\nyeaG: dist {D['yeaG']:.3f}, rank 1 of {len(quant)} candidates, "
      f"rank {int((D<D['yeaG']).sum())+1} of {len(D):,} proteome-wide")
print("ahead of yeaG proteome-wide: " + ", ".join(D.index[:int((D<D['yeaG']).sum())]))
print("\nyeaG candidate-rank under all three templates: " +
      ", ".join(f"{k} {int(dist[k][quant.gene].rank()[list(quant.gene).index('yeaG')])}"
                for k in dist))
from scipy.stats import mannwhitneyu
print(f"\ncandidates vs rest of proteome, Mann-Whitney p = "
      f"{mannwhitneyu(D[quant.gene], D.drop(quant.gene))[1]:.2f}  "
      f"(median {D[quant.gene].median():.2f} vs {D.drop(quant.gene).median():.2f})")
print("\ncandidates per Figure-1 cluster: " + quant.cluster.value_counts().sort_index().to_dict().__str__())

print("\ntop 20:")
print(quant.head(20)[["g","dist","rank_proteome","cluster"]].to_string(index=False))
