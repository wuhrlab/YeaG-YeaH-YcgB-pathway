"""Proteome-wide co-evolution screen: every E. coli protein against YeaG, YeaH, YcgB and a panel of reference anchors.

This script documents how the score table shipped as data/processed/coevolution/proteome_screen.tsv was computed.
It needs the alignment store (one alignment file per protein, about 37 GB), which is not shipped: place it under
data/large/alignments/ (folders msa__<accession>/msa__<accession>_data.json; see data/LARGE_FILES.tsv) or set
YEAG_LARGE_DATA. It is not part of run_all.sh; the figure scripts read the shipped table.

THE DESIGN. The raw score is mostly a property of the PROTEIN, not the pair: a protein's score against one anchor
predicts its score against another. Every candidate is therefore scored against the three module proteins AND
against a panel of unrelated reference anchors, drawn at random (fixed seed) from the deepest quarter of the
alignments, so that each protein's own score level can be subtracted afterwards (code/figure4/).

Score of a pair (function pair): the two alignments are paired by organism, at most 2,000 shared taxa (drawn at
random, fixed seed), pairs with fewer than 250 shared taxa are not scored; sequences are weighted by the inverse of
the number of sequences within 80 % identity; score = mean of the 50 largest values of the average-product-corrected
mutual information between columns of the two proteins.

Output columns: acc, gene, len, ndepth (sequences in the alignment), vs_<anchor accession> (one per anchor),
n_ref_used, and the summary columns pathway, ref_mean, ref_sd, z, excess.

The shipped table is the concatenation of the 24 shard outputs of
    python -I -B code/coevolution_scoring/screen_proteome.py --n-ref 24 --nproc 32 --shard <i>/24      (i = 1 ... 24)
(3,680 proteins scored; anchors: P0ACY3 YeaG, P76235 YeaH, P29013 YcgB and 24 reference proteins). It carries eight
further columns (pathway_ns, z_ns, excess_ns, ratio_ns, ld, base, scale, excess_dc) that no script of this
repository reads.

Usage: python -I -B code/coevolution_scoring/screen_proteome.py [--n-ref 24] [--nproc 40] [--limit N] [--shard i/N] [--out FILE]
       (default output: output/intermediate/proteome_screen.tsv, or ...shard<i>.tsv with --shard)
"""
import os
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v] = '4'
import argparse, glob, json, random, re, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
import dca

STORE = None                                              # the alignment store, resolved in index()
FASTA = paths.data('annotation', 'uniprot_ecoli_k12_reviewed.fasta')
PATHWAY = {'yeaG': 'P0ACY3', 'yeaH': 'P76235', 'ycgB': 'P29013'}
MAXN = 2000
LEN, PATH, GENE = {}, {}, {}
_ANCH = None


def index():
    global STORE
    STORE = paths.large('alignments')
    n = None; buf = []; gene = None
    for line in open(FASTA):
        if line.startswith('>'):
            if n: LEN[n] = len(''.join(buf)); GENE[n] = gene
            n = re.match(r'>(?:\w+\|)?([^|\s]+)', line).group(1)
            m = re.search(r'GN=(\S+)', line); gene = m.group(1) if m else n
            buf = []
        else: buf.append(line.strip())
    if n: LEN[n] = len(''.join(buf)); GENE[n] = gene
    for p in glob.glob(f'{STORE}/*/*_data.json'):
        PATH[os.path.basename(p).replace('msa__','').replace('_data.json','')] = p


def msa(acc):
    return dca.load_msa(PATH[acc], LEN[acc])


def init(anchor_accs):
    """Kept for the non-forking case; normally the parent loads anchors and fork shares them."""
    global _ANCH
    index()
    _ANCH = {a: msa(a) for a in anchor_accs}


def pair(A, B):
    x, y, sp = dca.pair_by_species(A, B, max_n=MAXN)
    if len(sp) < 250: return None
    Ma, Mb = dca.encode(x), dca.encode(y)
    w = dca.seq_weights(np.concatenate([Ma, Mb], axis=1), theta=0.8, cap=MAXN)
    MI = dca.mi_matrix_w(Ma[:len(w)], Mb[:len(w)], w)
    return float(np.sort(MI.ravel())[::-1][:50].mean())


MIN_REF = 12          # a candidate needs this many usable reference anchors to get a z-score


def one(acc):
    """Score one candidate against every anchor.

    TOLERANT BY DESIGN. A missing anchor (fewer than 250 shared species) is missing data, not a
    failed candidate, so scores are collected per anchor and the candidate is kept if all three
    pathway anchors and at least MIN_REF references succeeded.
    """
    try:
        B = msa(acc)
        if len(B) < 250: return None
        row = {'acc': acc, 'gene': GENE.get(acc, acc), 'len': LEN[acc], 'ndepth': len(B)}
        nref = 0
        for a, A in _ANCH.items():
            s = pair(A, B)
            if s is None:
                if a in PATHWAY.values(): return None      # pathway anchors are required
                continue
            row['vs_' + a] = s
            if a not in PATHWAY.values(): nref += 1
        row['n_ref_used'] = nref
        return row if nref >= MIN_REF else None
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n-ref', type=int, default=24)
    ap.add_argument('--nproc', type=int, default=40)
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--anchors', default='',
                    help='comma-separated accessions to use INSTEAD of the pathway trio, so the '
                         'same machinery can ask what co-evolves with an arbitrary protein. The '
                         'reference panel is unchanged (same seed), so scores stay comparable.')
    ap.add_argument('--shard', default='',
                    help='i/N - process only shard i of N, for a slurm array')
    ap.add_argument('--out', default=paths.intermediate('proteome_screen.tsv'))
    a = ap.parse_args()
    global PATHWAY
    if a.anchors:
        PATHWAY = {x: x for x in a.anchors.split(',')}
    index()
    cands = sorted(PATH)
    # reference panel: random, excluding the pathway, fixed seed so the run is reproducible
    # Reference panel drawn from the DEEPEST alignments only. Random draws from the whole proteome
    # include the shallow tail (the store runs down to 19 species), and a shallow anchor pairs with
    # almost nothing. File size is a good cheap proxy for alignment depth.
    random.seed(11)
    pool = sorted(((os.path.getsize(PATH[c]), c) for c in cands
                   if c not in PATHWAY.values() and c not in ('P0ACY3','P76235','P29013')),
                  reverse=True)
    deep = [c for _, c in pool[:len(pool)//4]]
    refs = random.sample(deep, a.n_ref)
    anchors = list(PATHWAY.values()) + refs
    if a.limit: cands = random.sample(cands, a.limit)
    if a.shard:
        i, n = (int(x) for x in a.shard.split('/'))
        cands = [c for k, c in enumerate(cands) if k % n == i - 1]
        print(f"shard {i} of {n}")
    print(f"candidates {len(cands)} | anchors {len(anchors)} = 3 pathway + {len(refs)} reference")
    print(f"pair scores to compute: {len(cands)*len(anchors):,}")
    # Load the anchors ONCE in the parent. Pool workers are forked, so they inherit them
    # copy-on-write instead of each re-parsing 27 files of ~20 MB.
    global _ANCH
    t0 = time.time()
    _ANCH = {x: msa(x) for x in anchors}
    print(f"anchors loaded in {time.time()-t0:.0f} s; forking {a.nproc} workers", flush=True)
    t0 = time.time()
    with Pool(a.nproc) as p:
        rows = [r for r in p.imap_unordered(one, cands, chunksize=2) if r]
    d = pd.DataFrame(rows)
    pw = [f'vs_{v}' for v in PATHWAY.values()]
    rf = [f'vs_{r}' for r in refs if f'vs_{r}' in d.columns]
    d['pathway'] = d[pw].mean(axis=1)
    d['ref_mean'] = d[rf].mean(axis=1)
    d['ref_sd'] = d[rf].std(axis=1)
    d['z'] = (d['pathway'] - d['ref_mean']) / d['ref_sd']
    d['excess'] = d['pathway'] - d['ref_mean']
    d = d.sort_values('z', ascending=False)
    out = a.out if not a.shard else a.out.replace('.tsv', f".shard{a.shard.split('/')[0]}.tsv")
    d.to_csv(out, sep='\t', index=False)
    a.out = out
    el = time.time() - t0
    print(f"scored {len(d)} candidates in {el/60:.1f} min -> {a.out}")
    print(f"  ({el/max(len(d),1)*1000:.0f} ms per candidate x {len(anchors)} anchors)")
    print("\ntop 15 by z:")
    print(d[['gene','acc','len','ndepth','pathway','ref_mean','ref_sd','z']].head(15).to_string(index=False))
    print("\nthe pathway itself (positive control - these must rank high):")
    for g, acc in PATHWAY.items():
        r = d[d.acc == acc]
        if len(r): print(f"  {g:5s} z {r.iloc[0].z:+.2f}  rank {d.index.get_loc(r.index[0])+1} of {len(d)}")


if __name__ == '__main__':
    main()
