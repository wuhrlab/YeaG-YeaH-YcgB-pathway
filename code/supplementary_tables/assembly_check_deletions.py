"""Check the two genome assemblies (wild-type parent and triple knockout) for clpP, lon and hslV.

Usage: python -I -B code/supplementary_tables/assembly_check_deletions.py [folder with the two assemblies]
       (default: data/processed/genome_assemblies)
Reads the annotation table (.tsv) and the assembly (.fna) of the wild-type and of the triple-knockout sample.
1. Lists every annotated feature between the flanking genes of each locus in both assemblies.
2. Takes the three CDS sequences (and controls) from the WILD-TYPE assembly and counts how many of
   their 31-mers occur anywhere in the knockout assembly, on either strand. A gene that was put back
   somewhere else in the genome would be found by this; an annotation lookup would miss it.
Assembly-level check only: a minority sub-population in the culture would not appear in a consensus.
"""
import sys, os, csv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
root = sys.argv[1] if len(sys.argv) > 1 else paths.data("genome_assemblies")
S = {"WT": "PDDR88_1_NCM3722_gDNA", "TKO": "PDDR88_2_NCM3722___ClpP__Lon__HslV__gDNA"}
comp = str.maketrans("ACGTacgt", "TGCAtgca")
def rc(s): return s.translate(comp)[::-1]
def fasta(p):
    d, k = {}, None
    for ln in open(p):
        if ln.startswith(">"): k = ln[1:].split()[0]; d[k] = []
        else: d[k].append(ln.strip().upper())
    return {k: "".join(v) for k, v in d.items()}
def table(p):
    rows = []
    for ln in open(p):
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 8: continue
        rows.append(dict(contig=f[0], type=f[1], start=int(f[2]), stop=int(f[3]), strand=f[4], tag=f[5], gene=f[6], product=f[7]))
    return rows
G = {k: fasta(os.path.join(root, v, "annotation", v + ".fna")) for k, v in S.items()}
T = {k: table(os.path.join(root, v, "annotation", v + ".tsv")) for k, v in S.items()}
for k in S:
    print(k, "contigs:", {c: len(s) for c, s in G[k].items()}, "| features:", len(T[k]))
def find(rows, gene):
    r = [x for x in rows if x["gene"] == gene]
    return r[0] if r else None
print("\n== 1. features between the flanking genes ==")
for name, a, b in (("clpP-clpX-lon locus", "tig", "ppiD"), ("hslVU locus", "menA", "cytR")):
    for k in ("WT", "TKO"):
        ra, rb = find(T[k], a), find(T[k], b)
        lo, hi = min(ra["start"], rb["start"]), max(ra["stop"], rb["stop"])
        print(f"-- {name} in {k}: {a}..{b} = {hi - lo + 1} bp on {ra['contig']}")
        for x in sorted((x for x in T[k] if x["contig"] == ra["contig"] and x["start"] >= lo and x["stop"] <= hi), key=lambda x: x["start"]):
            print(f"   {x['start']:>8} {x['stop']:>8} {x['strand']} {x['type']:<6} {x['stop']-x['start']+1:>5} bp  {x['gene'] or '-':<8} {x['product'][:70]}")
print("\n== 2. 31-mers of the wild-type genes found anywhere in each assembly (both strands) ==")
K = 31
def kmers(s): return {s[i:i+K] for i in range(len(s) - K + 1)}
idx = {}
for k in S:
    allk = set()
    for c, s in G[k].items():
        allk |= kmers(s); allk |= kmers(rc(s))
    idx[k] = allk
# the lon CDS may carry no gene symbol in this annotation: take it by product as well
def wt_cds(gene, product_word=None):
    r = find(T["WT"], gene)
    if r is None and product_word:
        c = [x for x in T["WT"] if product_word.lower() in x["product"].lower()]
        r = c[0] if c else None
    if r is None: return None, None
    s = G["WT"][r["contig"]][r["start"]-1:r["stop"]]
    return r, s
for gene, pw in (("clpP", None), ("lon", "Lon protease"), ("hslV", None), ("clpX", None), ("hslU", None), ("tig", None), ("hupB", None), ("clpA", None), ("ftsH", None)):
    r, s = wt_cds(gene, pw)
    if s is None: print(f"{gene:<5} not found in the WT annotation"); continue
    ks = kmers(s)
    out = [f"{gene:<5} WT {r['start']}-{r['stop']} ({len(s)} bp, '{r['product'][:40]}')"]
    for k in ("WT", "TKO"):
        n = sum(1 for q in ks if q in idx[k])
        out.append(f"{k}: {n}/{len(ks)} = {100.0*n/len(ks):.1f} %")
    print("   ".join(out))
print("\n== 3. resistance markers and scars annotated in the knockout but not in the wild type ==")
def prods(rows): return {}
for k in ("WT", "TKO"):
    hits = [x for x in T[k] if any(w in x["product"].lower() for w in ("aminoglycoside", "kanamycin", "neomycin", "chloramphenicol", "acetyltransferase cat", "phosphotransferase aph"))]
    print(k, [(x["contig"], x["start"], x["stop"], x["gene"], x["product"][:50]) for x in hits])
