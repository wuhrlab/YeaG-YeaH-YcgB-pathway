"""Where else do the two assemblies differ in length?

Usage: python -I -B code/supplementary_tables/assembly_other_differences.py [folder with the two assemblies]
       (default: data/processed/genome_assemblies)
The two engineered loci remove 1,975 bp but contig_1 of the knockout is only 1,198 bp shorter, so 777 bp are
gained somewhere. Genes with a name that is unique in both annotations are used as landmarks: the offset between
their start coordinates (modulo the contig length, because the two assemblies start at different positions) is
constant between structural differences and steps at each one. Also compares the gene inventories.
Coordinates only; single-base differences are not looked for.
"""
import sys, os, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
root = sys.argv[1] if len(sys.argv) > 1 else paths.data("genome_assemblies")
S = {"WT": "PDDR88_1_NCM3722_gDNA", "TKO": "PDDR88_2_NCM3722___ClpP__Lon__HslV__gDNA"}
def table(p):
    rows = []
    for ln in open(p):
        if ln.startswith("#"): continue
        f = ln.rstrip("\n").split("\t")
        if len(f) >= 8: rows.append((f[0], f[1], int(f[2]), int(f[3]), f[4], f[6], f[7]))
    return rows
T = {k: table(os.path.join(root, v, "annotation", v + ".tsv")) for k, v in S.items()}
L = {}
for k, v in S.items():
    n, name = 0, None
    for ln in open(os.path.join(root, v, "annotation", v + ".fna")):
        if ln.startswith(">"): name = ln[1:].split()[0]; L[(k, name)] = 0
        else: L[(k, name)] += len(ln.strip())
print({k: v for k, v in L.items()})
def uniq(rows, contig):
    c = collections.Counter(r[5] for r in rows if r[0] == contig and r[5])
    return {r[5]: r for r in rows if r[0] == contig and r[5] and c[r[5]] == 1}
for contig in ("contig_1", "contig_2"):
    a, b = uniq(T["WT"], contig), uniq(T["TKO"], contig)
    shared = sorted(set(a) & set(b), key=lambda g: a[g][2])
    Lw, Lt = L[("WT", contig)], L[("TKO", contig)]
    print(f"\n{contig}: WT {Lw} bp, knockout {Lt} bp, difference {Lt - Lw:+d}; {len(shared)} landmark genes")
    prev = None; steps = []
    for g in shared:
        if a[g][4] != b[g][4]: continue
        off = (b[g][2] - a[g][2]) % Lt
        if prev is not None:
            d = off - prev[1]
            # unwrap the rotation: a step of about +-Lt or of (Lt - Lw) at the origin is the circular start, not a difference
            for w in (0, Lt, -Lt):
                if abs(d + w) < abs(d): d = d + w
            if d != 0: steps.append((prev[0], g, a[prev[0]][3], a[g][2], d))
        prev = (g, off)
    print("  steps in the offset (between landmark genes, WT coordinates, size in bp; negative = shorter in the knockout):")
    for s in steps: print(f"   {s[0]:>8} .. {s[1]:<8} WT {s[2]:>8}-{s[3]:<8} {s[4]:+d}")
    print("  sum of steps:", sum(s[4] for s in steps))
print("\ngene-name inventory (all contigs): count in WT -> count in knockout, where different")
cw = collections.Counter(r[5] or r[6] for r in T["WT"]); ct = collections.Counter(r[5] or r[6] for r in T["TKO"])
for g in sorted(set(cw) | set(ct)):
    if cw[g] != ct[g]: print(f"   {g[:70]:<70} {cw[g]} -> {ct[g]}")
