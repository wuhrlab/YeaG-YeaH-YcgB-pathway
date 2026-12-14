"""The predicted metal site of YcgB: coordination counts in the three prediction architectures and conservation of the four
site residues (text, Fig. 7C and Supplementary Fig. S7: "H122, H127 and E283 coordinate a modeled metal ion in three prediction architectures, and E95
... does so in most models (10 of 15, 3 of 5 and 5 of 5); each of the four is identical in 99.8% of the rows of the two family
alignments (18,491)"; "median 58%").

Coordination: per model, the distance from the site ion (the ion nearest the centroid of the donor atoms of the four residues)
to the nearest carboxylate oxygen (E95, E283) or imidazole nitrogen (H122, H127); a residue coordinates when that distance is at
most 2.8 A. Models: YcgB with YeaH, one Zn2+ and one Mn2+ in AlphaFold 3 (15 models), Boltz-2 (5) and Chai-1 (5).

Reads   data/processed/structure/metal_site_distances.csv     distances per model (measured on the predicted models)
        data/processed/structure/fig7_ycgB_conservation.tsv   per-column identity of YcgB over the two family alignments
Prints  the counts and the conservation numbers; nothing is written.

Usage:  python -I -B code/statistics_in_text/ycgB_metal_site.py
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

CUT = 2.8                                                               # A
SITE = {122: "H122", 127: "H127", 283: "E283", 95: "E95"}
ARM = {"AlphaFold 3": "YcgB+YeaH  Mn+Zn", "Boltz-2": "YcgB+YeaH  Zn+Mn", "Chai-1": "YcgB+YeaH  Zn+Mn"}      # YcgB + YeaH + Zn2+ + Mn2+
d = pd.read_csv(paths.data("structure", "metal_site_distances.csv"))
print(f"models in which a residue lies within {CUT} A of the site ion (YcgB with YeaH, Zn and Mn):")
print("  residue  " + "  ".join(f"{p:>11s}" for p in ARM))
g = {p: d[(d.predictor == p) & (d.arm == a) & (d.scored == True)] for p, a in ARM.items()}
assert [len(g[p]) for p in ARM] == [15, 5, 5], {p: len(g[p]) for p in ARM}
for r, name in SITE.items():
    print(f"  {name:7s}  " + "  ".join(f"{int((g[p][f'd{r}'] <= CUT).sum()):>5d} of {len(g[p]):<2d}" for p in ARM))

c = pd.read_csv(paths.data("structure", "fig7_ycgB_conservation.tsv"), sep="\t")
rows = (c.n_aligned / c.occupancy).median()                             # occupancy = n_aligned / rows, stored to four decimals
print(f"\nconservation: {len(c)} columns (positions of E. coli YcgB); rows of the two alignments taken together: about {rows:,.0f}")
print(f"  median identity over the columns (gap-exclusive): {100 * c.identity_gap_exclusive.median():.0f} %")
for r in sorted(SITE):
    x = c[c.pos == r].iloc[0]
    print(f"  {x.aa}{r}: identical in {100 * x.identity_gap_exclusive:.2f} % of the {int(x.n_aligned):,} rows with a residue at this position")
