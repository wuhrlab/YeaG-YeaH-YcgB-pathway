"""Every place where the knockout assembly differs from the wild-type assembly, at base level, without an aligner.

Usage: python -I -B code/supplementary_tables/assembly_base_level_differences.py [folder with the two assemblies]
       (default: data/processed/genome_assemblies)
All 31-mers of each genome are taken on both strands (canonical form). A stretch of the knockout whose 31-mers do
not occur anywhere in the wild type is a difference: a single-base change gives a run of 31 such positions, a
deletion gives the 30 positions spanning the new junction, foreign DNA gives a run as long as the insert. The
reverse direction (wild-type 31-mers missing from the knockout) gives what was lost. Runs are merged when less
than 31 bp apart and labelled with the annotated features they overlap or lie between.
Nanopore consensus errors (mostly in homopolymers) appear as differences too; each run is printed with its
sequence context so they can be told apart. A sub-population of cells is not visible in a consensus assembly.
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
root = sys.argv[1] if len(sys.argv) > 1 else paths.data("genome_assemblies"); K = 31
S = {"WT": "PDDR88_1_NCM3722_gDNA", "TKO": "PDDR88_2_NCM3722___ClpP__Lon__HslV__gDNA"}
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
        if len(f) >= 8: rows.append((f[0], int(f[2]), int(f[3]), f[4], f[6] or f[7][:40], f[1]))
    return rows
lut = np.full(256, 255, dtype=np.uint8)
for i, c in enumerate("ACGT"): lut[ord(c)] = i
def canon(seq):
    b = lut[np.frombuffer(seq.encode(), dtype=np.uint8)]
    assert (b < 4).all(), "non-ACGT base in assembly"
    b = b.astype(np.uint64); n = len(b) - K + 1
    f = np.zeros(n, dtype=np.uint64); r = np.zeros(n, dtype=np.uint64)
    for j in range(K):
        f |= b[j:j + n] << np.uint64(2 * (K - 1 - j))
        r |= (np.uint64(3) - b[j:j + n]) << np.uint64(2 * j)
    return np.minimum(f, r)
G = {k: fasta(os.path.join(root, v, "annotation", v + ".fna")) for k, v in S.items()}
T = {k: table(os.path.join(root, v, "annotation", v + ".tsv")) for k, v in S.items()}
C = {k: {c: canon(s) for c, s in G[k].items()} for k in S}
ALL = {k: np.unique(np.concatenate(list(C[k].values()))) for k in S}
def label(k, contig, lo, hi):
    hits = [r for r in T[k] if r[0] == contig and r[1] <= hi and r[2] >= lo]
    if hits: return "in " + ", ".join(f"{r[4]}({r[5]})" for r in hits[:4])
    left = [r for r in T[k] if r[0] == contig and r[2] < lo]; right = [r for r in T[k] if r[0] == contig and r[1] > hi]
    l = max(left, key=lambda r: r[2])[4] if left else "contig start"; r_ = min(right, key=lambda r: r[1])[4] if right else "contig end"
    return f"between {l} and {r_}"
for a, b, title in (("TKO", "WT", "present in the knockout, absent from the wild type"), ("WT", "TKO", "present in the wild type, absent from the knockout")):
    print(f"\n== sequence {title} ==")
    total = 0
    for contig, codes in C[a].items():
        novel = np.flatnonzero(~np.isin(codes, ALL[b]))
        if len(novel) == 0: print(f"  {contig}: none"); continue
        cuts = np.flatnonzero(np.diff(novel) > K) + 1
        runs = [(int(g[0]), int(g[-1])) for g in np.split(novel, cuts)]
        print(f"  {contig}: {len(runs)} run(s)")
        for lo, hi in runs:
            total += 1
            span = hi - lo + 1                         # number of novel 31-mers
            seq_lo, seq_hi = lo + 1, hi + K            # 1-based span of sequence they cover
            kind = "single-base or very short change" if span <= K + 2 else ("junction / short indel" if span < 2 * K else f"novel or lost stretch of about {span - K + 1 if span > K else span} bp")
            ctx = G[a][contig][max(0, lo + K - 1 - 12): lo + K - 1 + 13] if span <= K + 2 else ""
            print(f"    {contig}:{seq_lo}-{seq_hi}  novel 31-mers {span:>5}  {kind:<34} {label(a, contig, seq_lo + K - 1, max(seq_lo + K - 1, seq_hi - K + 1))}  {ctx}")
    print(f"  total runs: {total}")
