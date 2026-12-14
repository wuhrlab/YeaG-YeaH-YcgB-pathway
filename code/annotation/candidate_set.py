"""Starting candidate set: proteins with a MEROPS cross-reference or an AAA-domain Pfam family, restricted to the
cytoplasm-facing classes of assign_localization.py.

Reads   output/intermediate/ecoli_k12_localization_from_features.tsv  (assign_localization.py)
        data/processed/annotation/Pfam-A.clans.tsv                    (Pfam families and clans)
Writes  output/intermediate/candidate_set_MEROPS_AAA_cytoplasm_facing.tsv
"""
import os, sys, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
L = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t").fillna("")
pf = pd.read_csv(paths.data("annotation", "Pfam-A.clans.tsv"), sep="\t", header=None, names=["pf", "clan", "clan_name", "name", "desc"])
AAA = set(pf.loc[pf["name"].str.startswith("AAA"), "pf"])
L["pfam_list"] = L["Pfam"].str.split(";").apply(lambda x: [p for p in x if p])
L["aaa_pfams"] = L["pfam_list"].apply(lambda x: [p for p in x if p in AAA])
L["is_AAA"] = L["aaa_pfams"].apply(len) > 0
L["is_MEROPS"] = L["MEROPS"].str.strip() != ""
L["is_AAA_or_MEROPS"] = L["is_AAA"] | L["is_MEROPS"]
pool = L[L["is_AAA_or_MEROPS"]].copy()
print(f"proteome: MEROPS {L.is_MEROPS.sum()}, AAA-Pfam {L.is_AAA.sum()}, union {len(pool)}")
print("AAA proteins:", " ".join(sorted(L.loc[L.is_AAA, 'g'])))
print("\npool by localisation class:\n" + pool["class"].value_counts().to_string())
cand = pool[pool["keep_cytoplasm_facing"]].copy()
print(f"\ncytoplasm-facing candidates: {len(cand)}")
cols = ["g", "Entry", "class", "evidence", "is_MEROPS", "is_AAA", "aaa_pfams", "Protein names"]
cand[cols].to_csv(paths.intermediate("candidate_set_MEROPS_AAA_cytoplasm_facing.tsv"), sep="\t", index=False)
