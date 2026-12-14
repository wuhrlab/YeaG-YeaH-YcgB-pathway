"""In which phyla do the three families of the module occur together? (statistics quoted in the text)

Input: data/processed/coevolution/uniprot_pfam/PFxxxxx.tsv (every UniProtKB entry carrying the Pfam family, with organism and
lineage ids, retrieved on 13 October 2026; see module_cooccurrence.py): PF06798 = YeaG family (PrkA-AAA), PF04285 = YeaH family
(UPF0229), PF04293 = YcgB family (SpoVR).
Per organism: which families are present; phylum, class and genus taxon ids from the lineage. Taxon names are read from
taxon_names.tsv in the same folder (the names of the UniProt taxonomy service for these ids).
Output: printed; the table per phylum is written to output/statistics/module_phylum_breakdown.tsv.
"""
import pandas as pd
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

FAM = {"yeaG": "PF06798", "yeaH": "PF04285", "ycgB": "PF04293"}
org = {}
for k, pf in FAM.items():
    d = pd.read_csv(paths.data("coevolution", "uniprot_pfam", f"{pf}.tsv"), sep="\t"); d.columns = ["acc", "org", "name", "lineage"]
    for o, n, l in zip(d.org, d.name, d.lineage.astype(str)):
        r = org.setdefault(int(o), dict(name=n, lineage=l, yeaG=False, yeaH=False, ycgB=False)); r[k] = True
T = pd.DataFrame.from_dict(org, orient="index")
for rank in ("domain", "phylum", "class", "genus"):
    T[rank] = T.lineage.str.extract(rf"(\d+) \({rank}\)")[0]
T["all3"] = T.yeaG & T.yeaH & T.ycgB
print(f"organisms with any of the three families: {len(T)}; with all three: {int(T.all3.sum())}; genera with all three: {T[T.all3].genus.nunique()}")
A = T[T.all3]
ids = sorted(set(A.phylum.dropna()) | set(A["domain"].dropna()) | set(A[A["domain"] == "2157"]["class"].dropna()))
names = dict(pd.read_csv(paths.data("coevolution", "uniprot_pfam", "taxon_names.tsv"), sep="\t", dtype=str).values)
assert all(i in names for i in ids), [i for i in ids if i not in names]
print("domains:", {names.get(k, k): int(v) for k, v in A["domain"].value_counts().items()})
g = A.groupby(A.phylum.fillna("no phylum rank")).agg(organisms=("name", "size"), genera=("genus", "nunique")).sort_values("organisms", ascending=False)
g.index = [f"{names.get(i, i)} ({i})" for i in g.index]
print(f"phyla with all three families: {len(g)}"); print(g.to_string())
arch = A[A["domain"] == "2157"]
print("archaea, by class:", {names.get(k, k): int(v) for k, v in arch["class"].value_counts().items()})
g.to_csv(paths.statistic("module_phylum_breakdown.tsv"), sep="\t")
# named bacterial phyla with all three families (candidate and unnamed divisions not counted)
bact = sorted({names[p] for p in A[A["domain"] == "2"].phylum.dropna() if not names[p].startswith(("Candidatus", "Bacteria division"))})
print(f"named bacterial phyla with all three families: {len(bact)}: " + ", ".join(bact))
