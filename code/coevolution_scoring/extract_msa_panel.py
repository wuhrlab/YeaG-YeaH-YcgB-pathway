"""Species-paired alignment excerpt of YeaG and YcgB for Supplementary Fig. S2A.

This script documents how data/processed/coevolution/msa_panel.json was computed. It reads the alignments of YeaG
(P0ACY3), YcgB (P29013) and of one reference anchor (ValS, P07118) from the alignment store, which is not shipped
(data/large/alignments/, see data/LARGE_FILES.tsv; or set YEAG_LARGE_DATA). run_all.sh runs it only when the store
is present; the figure script reads the shipped file.

It pairs the two alignments by organism, computes the statistic of the screen (screen_proteome.py), finds the
inter-protein column pair with the highest mutual information among the well-covered columns, and exports a small
window of residues around each column for a few named species, with the frequencies of the residue combinations.

Writes  output/intermediate/msa_panel.json and msa_panel_control.json (the same numbers for the reference anchor)
Usage:  python -I -B code/coevolution_scoring/extract_msa_panel.py
"""
import glob, json, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
from dca import load_msa, pair_by_species, encode, mi_matrix, seq_weights, mi_matrix_w

STORE = paths.large("alignments")
GENES = {"yeaG": ("P0ACY3", 644), "ycgB": ("P29013", 510)}
CTRL = ("valS", "P07118", 951)      # an unrelated reference anchor, as a control
MAXN = 2000                          # == screen_proteome.MAXN, so this matches the screen
NSPP, HALF = 11, 4                       # species rows to show, columns either side

PATH = {os.path.basename(p).replace("msa__", "").replace("_data.json", ""): p
        for p in glob.glob(f"{STORE}/*/*_data.json")}

raw, names = {}, {}
for g, (acc, L) in GENES.items():
    d = json.load(open(PATH[acc]))
    raw[g] = load_msa(PATH[acc], L)
    for s in d.get("sequences", []):
        v = s.get("protein")
        if v and len(v.get("sequence", "")) == L:
            for line in (v.get("pairedMsa") or "").split("\n"):
                if line.startswith(">"):
                    ox = re.search(r"OX=(\d+)", line); os_ = re.search(r"OS=(.+?) (OX|GN|PE)=", line)
                    if ox and os_ and ox.group(1) not in names:
                        names[ox.group(1)] = os_.group(1)
            break
    print(f"  {g}: {len(raw[g])} sequences")

ncommon = len(set(t for t, _ in raw["yeaG"]) & set(t for t, _ in raw["ycgB"]))
A, B, tax = pair_by_species(raw["yeaG"], raw["ycgB"], max_n=MAXN)
Ma, Mb = encode(A), encode(B)
print(f"  {ncommon} species in common; scored on {len(tax)} (the screen's max_n)")
# the screen's own statistic: phylogenetically reweighted, APC-corrected MI, and the pair
# score is the MEAN OF THE 50 STRONGEST residue pairs - screen_proteome.pair().
w = seq_weights(np.concatenate([Ma, Mb], axis=1), theta=0.8, cap=MAXN)
MI = mi_matrix_w(Ma[:len(w)], Mb[:len(w)], w)
print(f"  pair score (mean of top 50) = {np.sort(MI.ravel())[::-1][:50].mean():.3f}")
# only well-covered columns: the unmasked maximum sat at YeaG column 638 of 644, a gappy
# C-terminal position that would show the reader a column of dashes.
gapA = (Ma == 0).mean(0); gapB = (Mb == 0).mean(0)
ok = np.outer(gapA < .20, gapB < .20)
print(f"  columns under 20% gaps: YeaG {int((gapA<.20).sum())}/{len(gapA)}, "
      f"YcgB {int((gapB<.20).sum())}/{len(gapB)}")
i, j = np.unravel_index(np.argmax(np.where(ok, MI, -np.inf)), MI.shape)
print(f"  top co-varying pair: YeaG column {i+1} x YcgB column {j+1}, APC-MI {MI[i,j]:.3f}")
print(f"  MI distribution: median {np.median(MI):.4f}, 99.9th {np.quantile(MI,.999):.3f}")

# a contrast pair: same YeaG column, a YcgB column with near-zero coupling but real variation
varB = np.array([len(set(Mb[:, c])) for c in range(Mb.shape[1])])
cand = np.where((MI[i] < np.quantile(MI[i], .5)) & (varB > 6) & (gapB < .20))[0]
jlo = int(cand[np.argmin(np.abs(cand - j))]) if len(cand) else int(np.argmin(MI[i]))
print(f"  contrast pair:      YeaG column {i+1} x YcgB column {jlo+1}, APC-MI {MI[i,jlo]:.3f}")

# species rows chosen to SHOW the co-variation, not just to fill space: take the residue
# combinations (a at YeaG col i, b at YcgB col j) that carry most of the mass and sample a
# few named species from each, so the reader can see "when YeaG has a, YcgB has b".
from collections import Counter
joint = Counter((A[k][i], B[k][j]) for k in range(len(tax))
                if A[k][i] != "-" and B[k][j] != "-")
tot = sum(joint.values())
combos = [c for c, n in joint.most_common(3) if n / tot > .04]
print("\n  residue combinations at the co-varying pair:")
for (a, b), n in joint.most_common(6):
    print(f"    YeaG {a} / YcgB {b}   {n:5d}  ({100*n/tot:4.1f}%)")
print(f"  marginals: YeaG col {i+1} " +
      ", ".join(f"{c}{100*v/tot:.0f}%" for c, v in
                Counter(a for a, _ in joint.elements()).most_common(3)) +
      f" | YcgB col {j+1} " +
      ", ".join(f"{c}{100*v/tot:.0f}%" for c, v in
                Counter(b for _, b in joint.elements()).most_common(3)))

def nice(t):
    nm = names.get(t, "")
    p = nm.replace("Candidatus ", "").split()
    if len(p) < 2 or p[1] in ("sp.", "bacterium"):
        return None
    return p[0][0] + ". " + p[1]

keep, seen = [], set()
per = max(2, NSPP // max(len(combos), 1))
for a, b in combos:
    got = 0
    for k in range(len(tax)):
        nm = nice(tax[k])
        if nm is None or nm in seen or A[k][i] != a or B[k][j] != b:
            continue
        seen.add(nm); keep.append(k); got += 1
        if got >= per:
            break
ecoli = [k for k in range(len(tax)) if names.get(tax[k], "").startswith("Escherichia coli")]
if ecoli:
    keep = [ecoli[0]] + [k for k in keep if k != ecoli[0]]
keep = keep[:NSPP]

def window(seqs, c, k):
    lo = max(c - HALF, 0)
    return seqs[k][lo:lo + 2 * HALF + 1], c - lo

out = {"n_species_paired": len(tax), "n_species_common": int(ncommon),
       "yeaG_nseq": len(raw["yeaG"]), "ycgB_nseq": len(raw["ycgB"]),
       "score_top50": float(np.sort(MI.ravel())[::-1][:50].mean()), "yeaG_col": int(i) + 1, "ycgB_col": int(j) + 1,
       "ycgB_col_contrast": int(jlo) + 1, "mi_top": float(MI[i, j]),
       "mi_contrast": float(MI[i, jlo]), "mi_median": float(np.median(MI)),
       "combos": [{"a": a, "b": b, "n": n, "frac": n / tot,
                   "expected": (sum(v for (x, _), v in joint.items() if x == a) / tot) *
                               (sum(v for (_, y), v in joint.items() if y == b) / tot)}
                  for (a, b), n in joint.most_common(2)],
       "rows": []}
for k in keep:
    wa, ia = window(A, i, k)
    wb, ib = window(B, j, k)
    wc, ic = window(B, jlo, k)
    out["rows"].append({"species": nice(tax[k]) or names.get(tax[k], tax[k]),
                        "taxid": tax[k],
                        "yeaG": wa, "yeaG_hit": int(ia),
                        "ycgB": wb, "ycgB_hit": int(ib),
                        "ycgB_ctrl": wc, "ycgB_ctrl_hit": int(ic)})
json.dump(out, open(paths.intermediate("msa_panel.json"), "w"), indent=1)
print(f"\n  {'species':22s} {'YeaG window':>12s}   {'YcgB window':>12s}")
for r in out["rows"]:
    print(f"  {r['species']:22s} {r['yeaG']:>12s}   {r['ycgB']:>12s}")
# CONTROL: an unrelated anchor has an equally clean top pair. Every protein pair has
# co-varying residues through shared ancestry, which is why the screen ranks on the
# excess over 24 anchors rather than on the score.
cg, ca, cl = CTRL
rawc = load_msa(PATH[ca], cl)
A2, B2, t2 = pair_by_species(raw["yeaG"], rawc, max_n=MAXN)
Mc, Md = encode(A2), encode(B2)
w2 = seq_weights(np.concatenate([Mc, Md], axis=1), theta=0.8, cap=MAXN)
MI2 = mi_matrix_w(Mc[:len(w2)], Md[:len(w2)], w2)
print(f"\n  CONTROL yeaG x {cg} (unrelated anchor): {len(t2)} species, "
      f"top pair MI {MI2.max():.3f}, pair score {np.sort(MI2.ravel())[::-1][:50].mean():.3f}")
print(f"  yeaG x ycgB for comparison:            top pair MI {MI.max():.3f}, "
      f"pair score {np.sort(MI.ravel())[::-1][:50].mean():.3f}")
json.dump({"control_gene": cg, "control_top_MI": float(MI2.max()),
           "control_score_top50": float(np.sort(MI2.ravel())[::-1][:50].mean()),
           "ycgB_top_MI": float(MI.max()),
           "ycgB_score_top50": float(np.sort(MI.ravel())[::-1][:50].mean())},
          open(paths.intermediate("msa_panel_control.json"), "w"), indent=1)
print("wrote msa_panel.json + msa_panel_control.json")
