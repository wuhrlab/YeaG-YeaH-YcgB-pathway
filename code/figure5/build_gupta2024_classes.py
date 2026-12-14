"""Protease classes published in the earlier survey (Gupta et al. 2024, Table S2), keyed by lower-case gene symbol (Supplementary Fig. S3C).

Reads   data/external/gupta2024/MOESM5.xlsx   Table S2: class and fractional contributions per protein (308 proteins)
Writes  output/intermediate/fig5_gupta_classes.tsv
            pid, gene, cls, f_red, f_clpP, f_lon, f_hslV, f_unexp   the published columns
            gl          gene symbol in lower case
            canonical   class is ClpP only, Lon only, HslV only, Additive or Redundant
            tko         class is "Actively degrading in Tripple KO" (spelling of the published table)
            f_best      largest of the three single-protease contributions

The table is read exactly as build_substrate_tests.py and build_halflife_panels.py read it.
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

CANON = {"ClpP only", "Lon only", "HslV only", "Additive", "Redundant"}

s2 = pd.read_excel(paths.external("gupta2024", "MOESM5.xlsx"), sheet_name="TableS2", header=3).dropna(axis=1, how="all")
s2.columns = ["pid", "gene", "cls", "f_red", "f_clpP", "f_lon", "f_hslV", "f_unexp"]
s2 = s2[s2.gene.notna() & (s2.gene.astype(str) != "Gene name")].copy()
for c in ("f_red", "f_clpP", "f_lon", "f_hslV", "f_unexp"):
    s2[c] = pd.to_numeric(s2[c], errors="coerce")
s2["gl"] = s2.gene.astype(str).str.lower().str.strip()
s2["canonical"] = s2.cls.isin(CANON)
s2["tko"] = s2.cls == "Actively degrading in Tripple KO"
s2["f_best"] = s2[["f_clpP", "f_lon", "f_hslV"]].max(axis=1)
s2.to_csv(paths.intermediate("fig5_gupta_classes.tsv"), sep="\t", index=False)
print(f"wrote {paths.intermediate('fig5_gupta_classes.tsv')}: {len(s2)} proteins")
print(s2.cls.value_counts().to_string())
