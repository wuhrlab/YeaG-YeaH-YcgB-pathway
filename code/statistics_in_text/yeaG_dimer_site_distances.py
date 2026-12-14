"""Distances at the nucleotide site of the AlphaFold 3 model of the YeaG dimer with ATP (Results, Fig. 2D).

For each of the ten models (two seeds by five diffusion samples; two YeaG chains, two ATP, two Mg2+) the script finds
protomer 1, the protomer whose ATP is reached by R323 of the other protomer (protomer 2), exactly as the render of
Fig. 2D does, and prints the smallest distances between non-hydrogen atoms:

    K116_ATP       K116 of protomer 1 to the ATP of its site
    K116_ATP_MG    K116 of protomer 1 to that ATP or its Mg2+
    K426_ATP       K426 of protomer 1 to the same ATP
    R323p_ATP      R323 of protomer 2 to that ATP
    K426NZ_Q104p   the amine of K426 of protomer 1 to the side chain of Q104 of protomer 2
    ATP_ATP        between the two ATP

The same distances are printed for the second site of each model (the roles of the two protomers exchanged). The values of
the top-ranked model are those recorded with the render (assets/figure2/yeaG_dimer_render.json), which plot_figure2.py
asserts; the script compares them.

Reads   data/large/structure_models/yeaG_dimer_ATP_af3/yeaG2_ATP_ranking_scores.csv and
        data/large/structure_models/yeaG_dimer_ATP_af3/yeaG2_ATP_seed-<s>_sample-<n>_model.cif  (ten files; see
        data/LARGE_FILES.tsv: AlphaFold 3 output, not shipped with the repository)
        assets/figure2/yeaG_dimer_render.json
Writes  output/statistics/yeaG_dimer_site_distances.tsv and prints the table and the ranges over the ten models.
Usage:  python -I -B code/statistics_in_text/yeaG_dimer_site_distances.py
"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

MODELS = ("structure_models", "yeaG_dimer_ATP_af3")
BACKBONE = {"N", "CA", "C", "O", "OXT"}


def read_atoms(path):
    """The _atom_site loop of an mmCIF file as a table (non-hydrogen atoms only)."""
    cols, rows, in_loop = [], [], False
    for line in open(path):
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".", 1)[1]); in_loop = True
        elif in_loop and (line.startswith("ATOM") or line.startswith("HETATM")):
            rows.append(line.split())
        elif in_loop and rows:
            break
    a = pd.DataFrame(rows, columns=cols)
    a = a[a.type_symbol != "H"].copy()
    for c in ("Cartn_x", "Cartn_y", "Cartn_z"):
        a[c] = a[c].astype(float)
    return a


def xyz(a, mask):
    return a.loc[mask, ["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy(float)


def md(A, B):
    """Smallest distance between two sets of atoms."""
    assert len(A) and len(B)
    return float(np.sqrt(((A[:, None] - B[None]) ** 2).sum(-1)).min())


def site_distances(a):
    chain, comp, seq, name = a.label_asym_id, a.label_comp_id, a.auth_seq_id, a.label_atom_id
    prot = lambda p, r: (chain == p) & (a.group_PDB == "ATOM") & (seq == str(r))
    atp_chains = sorted(set(chain[comp == "ATP"])); mg_chains = sorted(set(chain[comp == "MG"]))
    assert sorted(set(chain[a.group_PDB == "ATOM"])) == ["A", "B"] and len(atp_chains) == 2 and len(mg_chains) == 2
    for p, r, res in (("A", 116, "LYS"), ("A", 426, "LYS"), ("B", 323, "ARG"), ("B", 104, "GLN")):
        assert set(comp[prot(p, r)]) == {res}, (p, r, set(comp[prot(p, r)]))
    atp = lambda c: xyz(a, (chain == c) & (comp == "ATP"))
    lig = {p: min(atp_chains, key=lambda c: md(xyz(a, prot(p, 116)), atp(c))) for p in "AB"}      # the ATP at K116 of each protomer
    assert lig["A"] != lig["B"]
    other = {"A": "B", "B": "A"}
    first = min("AB", key=lambda p: md(xyz(a, prot(other[p], 323)), atp(lig[p])))                 # protomer 1 of the render
    out = {}
    for label, p1 in (("site of protomer 1", first), ("second site", other[first])):
        p2 = other[p1]
        mg = min(mg_chains, key=lambda c: md(xyz(a, chain == c), atp(lig[p1])))
        out[label] = {"protomer_1": p1, "protomer_2": p2,
                      "K116_ATP": md(xyz(a, prot(p1, 116)), atp(lig[p1])),
                      "K116_ATP_MG": md(xyz(a, prot(p1, 116)), np.vstack([atp(lig[p1]), xyz(a, chain == mg)])),
                      "K426_ATP": md(xyz(a, prot(p1, 426)), atp(lig[p1])),
                      "R323p_ATP": md(xyz(a, prot(p2, 323)), atp(lig[p1])),
                      "K426NZ_Q104p": md(xyz(a, prot(p1, 426) & (name == "NZ")), xyz(a, prot(p2, 104) & ~name.isin(BACKBONE))),
                      "ATP_ATP": md(atp(lig[p1]), atp(lig[p2]))}
    return out


rank = pd.read_csv(paths.large(*MODELS, "yeaG2_ATP_ranking_scores.csv")).sort_values("ranking_score", ascending=False).reset_index(drop=True)
assert len(rank) == 10
rows = []
for i, r in rank.iterrows():
    f = paths.large(*MODELS, f"yeaG2_ATP_seed-{int(r.seed)}_sample-{int(r['sample'])}_model.cif")
    for label, d in site_distances(read_atoms(f)).items():
        rows.append({"rank": i + 1, "seed": int(r.seed), "sample": int(r["sample"]), "ranking_score": r.ranking_score, "site": label, **d})
T = pd.DataFrame(rows)
T.round(3).to_csv(paths.statistic("yeaG_dimer_site_distances.tsv"), sep="\t", index=False)

KEYS = ["K116_ATP", "K116_ATP_MG", "K426_ATP", "R323p_ATP", "K426NZ_Q104p", "ATP_ATP"]
pd.set_option("display.width", 250)
print("Smallest distances between non-hydrogen atoms (A), ten models in the order of their ranking score:")
print(T.round(2).to_string(index=False))
top = T[(T["rank"] == 1) & (T.site == "site of protomer 1")].iloc[0]
print("\nTop-ranked model, site of protomer 1 (chain %s): " % top.protomer_1 + ", ".join(f"{k} {top[k]:.2f}" for k in KEYS))
rec = json.load(open(paths.asset("figure2", "yeaG_dimer_render.json")))["closest_heavy_atoms_A"]
print("  recorded with the render of Fig. 2D: " + ", ".join(f"{k} {v:.2f}" for k, v in rec.items()))
assert all(abs(top[k] - v) < .006 for k, v in rec.items()), "the top-ranked model does not give the distances recorded with the render"
print("  the two agree to the two decimals of the record")
for label in ("site of protomer 1", "second site"):
    s = T[T.site == label]
    print(f"\nRange over the ten models, {label}: " + "; ".join(f"{k} {s[k].min():.2f} to {s[k].max():.2f}" for k in KEYS))
