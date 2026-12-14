"""Inter-protein co-evolution from multiple-sequence alignments, without structure prediction.

Functions used by screen_proteome.py and extract_msa_panel.py (this folder documents how the score table and the
example alignment shipped in data/processed/coevolution/ were computed; the alignments themselves are not shipped,
see data/LARGE_FILES.tsv).

Input: the alignment files of the proteome alignment store, one JSON file per protein (AlphaFold 3 input format,
field `pairedMsa`: an A3M alignment whose headers carry the taxon identifier, OX=<taxid>). Two alignments are paired
by organism (one sequence per taxon), and the average-product-corrected mutual information is computed between
every inter-protein pair of columns. Physically interacting proteins show excess coupling at their interface.

seq_weights() and mi_matrix_w() give the statistic of the screen: each sequence is weighted by the inverse of the
number of sequences within a fraction `theta` of identity, so that an over-sampled clade does not count as many
independent observations.
"""
import json, re, sys
import numpy as np

AA = '-ACDEFGHIKLMNPQRSTVWY'
IDX = {c: i for i, c in enumerate(AA)}


def load_msa(data_json, length, which='pairedMsa'):
    """Return [(taxid, sequence)] for the chain of the given length."""
    d = json.load(open(data_json))
    for s in d.get('sequences', []):
        k = list(s)[0]
        if k != 'protein':
            continue
        v = s[k]
        if len(v.get('sequence', '')) != length:
            continue
        msa = v.get(which) or ''
        if not msa:
            continue
        out, tax, buf = [], None, []
        for line in msa.split('\n'):
            if line.startswith('>'):
                if tax is not None and buf:
                    out.append((tax, ''.join(buf)))
                m = re.search(r'OX=(\d+)', line)
                tax = m.group(1) if m else None
                buf = []
            elif tax is not None:
                buf.append(line.strip())
        if tax is not None and buf:
            out.append((tax, ''.join(buf)))
        return [(t, s_) for t, s_ in out if t]
    return []


def pair_by_species(A, B, max_n=4000):
    """One sequence per species, matched across the two alignments."""
    da, db = {}, {}
    for t, s in A:
        da.setdefault(t, s)
    for t, s in B:
        db.setdefault(t, s)
    common = sorted(set(da) & set(db))
    if len(common) > max_n:
        rng = np.random.default_rng(0)
        common = list(rng.choice(common, max_n, replace=False))
    return ([da[t] for t in common], [db[t] for t in common], common)


def encode(seqs):
    L = len(seqs[0])
    M = np.zeros((len(seqs), L), dtype=np.int8)
    for i, s in enumerate(seqs):
        M[i] = [IDX.get(c.upper(), 0) for c in s[:L]]
    return M


def mi_matrix(Ma, Mb, chunk=64):
    """APC-corrected mutual information for every inter-protein column pair."""
    N, La = Ma.shape; Lb = Mb.shape[1]
    q = len(AA)
    Bh = np.zeros((N, Lb * q), dtype=np.float32)
    Bh[np.arange(N)[:, None], np.arange(Lb)[None, :] * q + Mb] = 1.0
    pb = Bh.reshape(N, Lb, q).mean(0)                       # Lb x q
    MI = np.zeros((La, Lb), dtype=np.float32)
    for s in range(0, La, chunk):
        e = min(s + chunk, La)
        blk = Ma[:, s:e]
        Ah = np.zeros((N, (e - s) * q), dtype=np.float32)
        Ah[np.arange(N)[:, None], np.arange(e - s)[None, :] * q + blk] = 1.0
        joint = (Ah.T @ Bh) / N                             # (e-s)*q x Lb*q
        joint = joint.reshape(e - s, q, Lb, q)
        pa = Ah.reshape(N, e - s, q).mean(0)                # (e-s) x q
        outer = pa[:, :, None, None] * pb[None, None, :, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            term = joint * np.log((joint + 1e-12) / (outer + 1e-12))
        MI[s:e] = np.nansum(term, axis=(1, 3))
    # average product correction: removes the phylogenetic/entropic background
    ma, mb, mm = MI.mean(1, keepdims=True), MI.mean(0, keepdims=True), MI.mean()
    return MI - (ma * mb) / max(mm, 1e-9)


def score_pair(Ma, Mb, top=50):
    M = mi_matrix(Ma, Mb)
    v = np.sort(M.ravel())[::-1]
    return float(v[:top].mean()), M


# ---------------------------------------------------------------------------
# Phylogenetic reweighting.
#
#   seq_weights()  Raw MI counts 3,000 sequences as 3,000 independent observations.
#                  They are not: one over-sampled clade contributes hundreds of
#                  near-identical rows, so shared ancestry is counted hundreds of
#                  times. Each sequence is therefore weighted by 1/(number of
#                  sequences within `theta` identity).
# ---------------------------------------------------------------------------

def seq_weights(M, theta=0.8, cap=4000):
    """w_i = 1 / |{j : identity(i,j) >= theta}|.

    Identity is computed by BLAS rather than broadcasting. The naive form
    ``(blk[:,None,:] == M[None,:,:]).mean(2)`` materialises an N x N x L boolean array in
    blocks -- memory-bound and effectively single-threaded. Instead, for each amino-acid
    state s, one-hot X_s = (M == s) and sum_s X_s @ X_s.T counts matching positions
    directly: 21 matmuls that OpenBLAS threads across all cores. Same answer, ~50x faster,
    and it is the step that dominated the screen.
    """
    N = M.shape[0]
    if N > cap:
        M = M[:cap]; N = cap
    L = M.shape[1]
    same = np.zeros((N, N), dtype=np.float32)
    for s in range(len(AA)):
        X = (M == s).astype(np.float32)
        if X.any():
            same += X @ X.T
    counts = (same >= theta * L).sum(1).astype(np.float32)
    return 1.0 / np.maximum(counts, 1.0)


def mi_matrix_w(Ma, Mb, w, chunk=48, pseudo=0.5):
    """APC-corrected MI with per-sequence weights."""
    N, La = Ma.shape; Lb = Mb.shape[1]; q = len(AA)
    W = w / w.sum()
    Bh = np.zeros((N, Lb * q), dtype=np.float32)
    Bh[np.arange(N)[:, None], np.arange(Lb)[None, :] * q + Mb] = 1.0
    Bw = Bh * W[:, None]
    pb = Bw.reshape(N, Lb, q).sum(0)
    MI = np.zeros((La, Lb), dtype=np.float32)
    for s in range(0, La, chunk):
        e = min(s + chunk, La)
        Ah = np.zeros((N, (e - s) * q), dtype=np.float32)
        Ah[np.arange(N)[:, None], np.arange(e - s)[None, :] * q + Ma[:, s:e]] = 1.0
        joint = (Ah.T @ Bw).reshape(e - s, q, Lb, q)
        pa = (Ah * W[:, None]).reshape(N, e - s, q).sum(0)
        outer = pa[:, :, None, None] * pb[None, None, :, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            MI[s:e] = np.nansum(joint * np.log((joint + 1e-12) / (outer + 1e-12)), axis=(1, 3))
    ma, mb, mm = MI.mean(1, keepdims=True), MI.mean(0, keepdims=True), MI.mean()
    return MI - (ma * mb) / max(mm, 1e-9)
