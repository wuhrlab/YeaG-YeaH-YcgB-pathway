"""Phylogenetic co-occurrence of the three module families across UniProtKB (statistics quoted in the text).

Families: YcgB = SpoVR PF04293; YeaG = PrkA AAA PF06798; YeaH = UPF0229 PF04285; comparator = CoxG PF06240 (unrelated).
Input: data/processed/coevolution/uniprot_pfam/PFxxxxx.tsv, every UniProtKB entry carrying the family, retrieved on
13 October 2026 from the UniProt stream endpoint with
  query=(xref:pfam-PFxxxxx), format=tsv, fields=accession,organism_id,organism_name,lineage_ids
Co-occurrence is the fraction of organisms (or genera) carrying one family that also carry another.
Output (output/statistics/): module_cooccurrence_summary.txt and module_presence_by_organism.csv; the summary is also printed.
"""
import pandas as pd, re, sys
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
D=paths.data("coevolution","uniprot_pfam"); fam={"ycgB_SpoVR":"PF04293","yeaG_AAA":"PF06798","yeaH_UPF0229":"PF04285","comparator_CoxG":"PF06240"}
def load(pf):
    d=pd.read_csv(f"{D}/{pf}.tsv",sep="\t"); d.columns=["acc","org","name","lineage"]
    d["genus"]=d.lineage.str.extract(r"(\d+) \(genus\)")[0]; d["phylum"]=d.lineage.str.extract(r"(\d+) \(phylum\)")[0]
    d["domain"]=d.lineage.map(lambda l:"Archaea" if "2157 (" in str(l) else "Bacteria" if " 2 (" in str(l) else "Eukaryota" if "2759 (" in str(l) else "?")
    return d
T={k:load(v) for k,v in fam.items()}; S={k:set(d.org) for k,d in T.items()}; G={k:set(d.genus.dropna()) for k,d in T.items()}
out=[]
out.append("distinct organisms: "+str({k:len(v) for k,v in S.items()})); out.append("distinct genera: "+str({k:len(v) for k,v in G.items()}))
for lab,X in [("ORGANISM",S),("GENUS",G)]:
    out.append(f"\n== {lab} level ==")
    for a,b in [("yeaG_AAA","ycgB_SpoVR"),("yeaG_AAA","yeaH_UPF0229"),("yeaH_UPF0229","ycgB_SpoVR"),("yeaG_AAA","comparator_CoxG"),("ycgB_SpoVR","comparator_CoxG")]:
        i=len(X[a]&X[b]); out.append(f"  P({b}|{a}) = {i}/{len(X[a])} = {i/len(X[a]):.3f}    P({a}|{b}) = {i}/{len(X[b])} = {i/len(X[b]):.3f}")
    out.append(f"  all three: {len(X['yeaG_AAA']&X['yeaH_UPF0229']&X['ycgB_SpoVR'])} of {len(X['yeaG_AAA'])}")
g=T["yeaG_AAA"].drop_duplicates("org").set_index("org"); b=T["ycgB_SpoVR"].drop_duplicates("org").set_index("org")
for k,d in [("yeaG_AAA",g),("ycgB_SpoVR",b)]: out.append(f"{k} organisms by domain: {d.domain.value_counts().to_dict()}")
ga=set(g[g.domain=="Archaea"].index); ba=set(b[b.domain=="Archaea"].index)
acls=g.loc[list(ga)].lineage.str.extract(r"(\d+ \(class\))")[0].value_counts().head(3).to_dict()
out.append(f"ARCHAEA: P(SpoVR|YeaG)={len(ga&ba)}/{len(ga)}, P(YeaG|SpoVR)={len(ga&ba)}/{len(ba)}; archaeal classes: {acls}  (183963 = Halobacteria)")
og=g.loc[list(S["yeaG_AAA"]-S["ycgB_SpoVR"])]; ob=b.loc[list(S["ycgB_SpoVR"]-S["yeaG_AAA"])]
out.append(f"yeaG without SpoVR: {len(og)} organisms, phyla {og.phylum.value_counts().head(4).to_dict()} (1239 Bacillota, 1224 Pseudomonadota)")
out.append(f"SpoVR without yeaG: {len(ob)} organisms, phyla {ob.phylum.value_counts().head(4).to_dict()}")
open(paths.statistic("module_cooccurrence_summary.txt"),"w").write("\n".join(out)+"\n"); print("\n".join(out))
allorg=sorted(S["yeaG_AAA"]|S["ycgB_SpoVR"]|S["yeaH_UPF0229"]); names={**dict(zip(T["ycgB_SpoVR"].org,T["ycgB_SpoVR"].name)),**dict(zip(T["yeaG_AAA"].org,T["yeaG_AAA"].name)),**dict(zip(T["yeaH_UPF0229"].org,T["yeaH_UPF0229"].name))}
pd.DataFrame({"organism_id":allorg,"organism":[names[o] for o in allorg],"yeaG":[o in S["yeaG_AAA"] for o in allorg],"yeaH":[o in S["yeaH_UPF0229"] for o in allorg],"ycgB":[o in S["ycgB_SpoVR"] for o in allorg]}).to_csv(paths.statistic("module_presence_by_organism.csv"),index=False)
