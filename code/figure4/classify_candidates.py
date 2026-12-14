"""Class table for Figure 4B (third step of the Figure 4 chain).

Joins three tables: the YeaG-anchored, normalised co-evolution ranking, the distance of each
protein to the idealised induction template of Figure 1, and the cytoplasm-facing MEROPS/AAA+
candidate set of Figure 1. For the proteins with both measurements it adds how far each lies
into the tail of either axis (coev_ext, ind_ext, in per cent) and the smaller of the two (joint),
which Figure 4B uses to pick the proteins it labels.

TWO CURATION POINTS for the flags `catalytic` and `degradative`.
  * A MEROPS identifier is not the same as "degrades protein". Clan X families and the .A
    suffix are non-peptidase homologues and are dropped. Even among catalytic families,
    GlmS (C44) is a glutamine amidotransferase domain and DacA/DacD (S11) are cell-wall
    carboxypeptidases; they are kept in the table and flagged, not promoted.
  * `candidate` is restricted to the cytoplasm-facing candidate set, so periplasmic peptidases
    such as PtrA (pitrilysin) are not candidates.

Reads   output/intermediate/coev_yeaG_normalised.tsv, template_distance_all_proteins.csv,
        candidate_set_MEROPS_AAA_cytoplasm_facing.tsv; data/processed/annotation/uniprot_ecoli_k12_reviewed_features.tsv
Writes  output/intermediate/coev_with_class.tsv
"""
import re
import numpy as np, pandas as pd
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

SCREENED = {"yeag", "yeah", "ycgb", "pepe", "ygey", "pept"}          # module proteins and candidates of the beta-galactosidase assay; not labelled by rank in Figure 4B
NOT_DEGRADATIVE = {"glms": "glutamine amidotransferase domain (C44)",
                   "daca": "cell-wall DD-carboxypeptidase (S11)",
                   "dacd": "cell-wall DD-carboxypeptidase (S11)",
                   "arge": "acetylornithine deacetylase (M20)",
                   "abga": "p-aminobenzoyl-glutamate hydrolase (M20)"}

feat = pd.read_csv(paths.data("annotation", "uniprot_ecoli_k12_reviewed_features.tsv"),
                   sep="\t")
feat["g"] = feat["Gene Names (primary)"].astype(str).str.lower().str.strip()
MER = dict(zip(feat.g, feat["MEROPS"].astype(str)))
NAME = dict(zip(feat.g, feat["Protein names"].astype(str)))

def mids(g):
    return [x for x in MER.get(str(g).lower(), "nan").rstrip(";").split(";") if x and x != "nan"]
def catalytic(g):
    return any(not i.startswith("X") and not re.match(r"^[A-Z]\d+\.A", i) for i in mids(g))

d = pd.read_csv(paths.need(paths.intermediate("coev_yeaG_normalised.tsv")), sep="\t")
di = pd.read_csv(paths.need(paths.intermediate("template_distance_all_proteins.csv"))); di.columns = ["gene", "dist"]
m = d.merge(di, left_on=d.gene.str.lower(), right_on=di.gene.str.lower(), how="left",
            suffixes=("", "_d"))
m["gl"] = m.gene.str.lower()
cand = pd.read_csv(paths.need(paths.intermediate("candidate_set_MEROPS_AAA_cytoplasm_facing.tsv")), sep="\t")
cand["gl"] = cand.g.astype(str).str.lower().str.strip()
m["candidate"] = m.gl.isin(set(cand.gl))
m["catalytic"] = [catalytic(x) for x in m.gl]
m["screened"] = m.gl.isin(SCREENED)
m["degradative"] = m.catalytic & ~m.gl.isin(NOT_DEGRADATIVE)
m["merops"] = [";".join(mids(x)) for x in m.gl]
m["ind_pct"] = 100 * m.dist.rank(pct=True)
# Tail position on each axis among the proteins with both measurements, and the smaller of the two.
m = m[m.dist.notna()].copy()
m["coev_ext"] = 100 * m.local_z.rank(pct=True)
m["ind_ext"] = 100 - m.ind_pct
m["joint"] = np.minimum(m.coev_ext, m.ind_ext)
m = m.sort_values("joint", ascending=False, kind="stable")
m.to_csv(paths.intermediate("coev_with_class.tsv"), sep="\t", index=False)
