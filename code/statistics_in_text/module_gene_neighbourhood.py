"""How often is ycgB in the yeaGH gene cluster? (statistics quoted in the text)

Ordered-locus-name distance between the SpoVR (PF04293), PrkA-AAA (PF06798) and UPF0229 (PF04285) genes in every organism
that carries exactly one of each with a shared locus-tag prefix.
Input: data/processed/coevolution/uniprot_pfam/PFxxxxx_loci.tsv, retrieved on 13 October 2026 from the UniProt stream endpoint
with fields accession,organism_id,organism_name,gene_oln,gene_orf,gene_primary.
NOTE locus-tag schemes often increment by 5 or 10, so 'within 10' is roughly 'adjacent or next-but-one' in many genomes;
two random genes in a ~4,000-gene genome fall within 10 numbers of each other ~0.5 % of the time.
Output (output/statistics/): module_locus_distances.csv and module_gene_neighbourhood_summary.txt; the summary is also printed.
"""
import pandas as pd, re
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
D=paths.data("coevolution","uniprot_pfam")
def load(pf):
    d=pd.read_csv(f"{D}/{pf}_loci.tsv",sep="\t"); d.columns=["acc","org","name","oln","orf","gene"]
    d["tag"]=d.oln.fillna(d.orf).astype(str).str.split(";").str[0].str.split(" ").str[0]; return d[(d.tag!="nan")]
def split(tag):
    m=re.match(r"^(.*?)[_]?(\d{3,6})$",tag.strip()); return (m.group(1),int(m.group(2))) if m else (None,None)
B,G,H=load("PF04293"),load("PF06798"),load("PF04285"); rows=[]
for org in set(B.org)&set(G.org)&set(H.org):
    b,g,h=B[B.org==org],G[G.org==org],H[H.org==org]
    if len(b)!=1 or len(g)!=1 or len(h)!=1: continue
    (pb,nb),(pg,ng),(ph,nh)=split(b.tag.iloc[0]),split(g.tag.iloc[0]),split(h.tag.iloc[0])
    if None in (nb,ng,nh) or not (pb==pg==ph): continue
    rows.append(dict(organism_id=org,organism=b.name.iloc[0],d_ycgB_yeaG=abs(nb-ng),d_yeaH_yeaG=abs(nh-ng)))
r=pd.DataFrame(rows).sort_values("d_ycgB_yeaG"); r.to_csv(paths.statistic("module_locus_distances.csv"),index=False)
lines=[f"organisms with a single-copy module and comparable locus tags: {len(r)}"]
for c in ["d_yeaH_yeaG","d_ycgB_yeaG"]:
    x=r[c]; lines.append(f"{c}: <=1 {(x<=1).mean():.3f}  <=3 {(x<=3).mean():.3f}  <=10 {(x<=10).mean():.3f}  <=50 {(x<=50).mean():.3f}  median {x.median():.0f}")
lines.append("ycgB-yeaG distance bins:\n"+pd.cut(r.d_ycgB_yeaG,[-1,1,3,10,50,200,1000,10**7]).value_counts().sort_index().to_string())
lines.append("reference genomes:\n"+r[r.organism.str.contains(r"K12|subtilis \(strain 168|thermophilus \(strain ATCC 27634",regex=True)].to_string(index=False))
open(paths.statistic("module_gene_neighbourhood_summary.txt"),"w").write("\n".join(lines)+"\n"); print("\n".join(lines))
