"""Subcellular class of every reviewed E. coli K-12 protein, assigned from UniProt sequence features (not from location keywords).

exported            = SIGNAL peptide, or LIPID (lipoprotein), or location comment naming periplasm / outer membrane /
                      extracellular / secreted / cell envelope / fimbrium / flagellum  -> positive evidence of export
IM cytoplasm-facing = TRANSMEM, no signal, majority of non-TM residues annotated Cytoplasmic (TOPO_DOM)
IM periplasm-facing = TRANSMEM, no signal, majority Periplasmic
IM topology unknown = TRANSMEM, no signal, no TOPO_DOM annotation
cytoplasm-facing    = none of the above (includes every protein without any location annotation)

Reads   data/processed/annotation/uniprot_ecoli_k12_reviewed_features.tsv  (UniProt export of the reviewed E. coli K-12 proteome)
Writes  output/intermediate/ecoli_k12_localization_from_features.tsv
"""
import os, re, sys, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
u = pd.read_csv(paths.data("annotation", "uniprot_ecoli_k12_reviewed_features.tsv"), sep="\t").fillna("")
u["g"] = u["Gene Names (primary)"].str.lower()
EXPORT = ["periplasm", "outer membrane", "extracellular", "secreted", "cell envelope", "fimbrium", "flagellum", "cell surface"]


def topo_sides(s):
    out = {"Cytoplasmic": 0, "Periplasmic": 0}
    for m in re.finditer(r'TOPO_DOM (\d+)\.\.(\d+); /note="([^"]+)"', s):
        side = m.group(3)
        if side in out:
            out[side] += int(m.group(2)) - int(m.group(1)) + 1
    return out


def classify(r):
    loc = r["Subcellular location [CC]"].lower()
    sig = "SIGNAL" in r["Signal peptide"]
    lip = "LIPID" in r["Lipidation"]
    tm = "TRANSMEM" in r["Transmembrane"]
    exp_loc = any(w in loc for w in EXPORT)
    if sig or lip or exp_loc:
        ev = "+".join([x for x, f in [("signal", sig), ("lipid", lip), ("location", exp_loc)] if f])
        return "exported", ev
    if tm:
        t = topo_sides(r["Topological domain"])
        if t["Cytoplasmic"] + t["Periplasmic"] == 0:
            return "IM topology unknown", "transmem, no TOPO_DOM"
        if t["Cytoplasmic"] >= t["Periplasmic"]:
            return "IM cytoplasm-facing", f"transmem, cyto {t['Cytoplasmic']} vs peri {t['Periplasmic']} residues"
        return "IM periplasm-facing", f"transmem, cyto {t['Cytoplasmic']} vs peri {t['Periplasmic']} residues"
    annotated = bool(loc.strip())
    return "cytoplasm-facing", "no signal/TM; " + ("location annotated" if annotated else "no location annotation")


cls = u.apply(classify, axis=1, result_type="expand"); u["class"], u["evidence"] = cls[0], cls[1]
u["keep_cytoplasm_facing"] = u["class"].isin(["cytoplasm-facing", "IM cytoplasm-facing"])
cols = ["Entry", "g", "Gene Names", "Protein names", "Length", "class", "evidence", "keep_cytoplasm_facing", "Subcellular location [CC]", "Pfam", "InterPro", "MEROPS"]
u[cols].to_csv(paths.intermediate("ecoli_k12_localization_from_features.tsv"), sep="\t", index=False)
print("whole reviewed proteome:"); print(u["class"].value_counts().to_string())
print("\ncytoplasm-facing without any location annotation:", int(((u["class"] == "cytoplasm-facing") & (u["evidence"].str.contains("no location"))).sum()))
# worked cases
for g in ["yeag", "htpx", "degp", "degq", "sohb", "bepa", "ptra", "ompt", "iaaa", "pept", "pepe", "ygey", "yjgr", "clpp", "clpb", "ftsh", "lon", "hslv", "ycgb", "yeah"]:
    r = u[u["g"] == g]
    if len(r): print(f"  {g:6s} {r['class'].iloc[0]:22s} {r['evidence'].iloc[0]}")
