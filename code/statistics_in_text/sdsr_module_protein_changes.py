"""Change of the three module proteins in the sdsR deletion after 24 h of nitrogen starvation (data of McQuail et al. 2024).

Prints the Limma log2 change (sdsR deletion / wild type) and the fold change of YeaG, YeaH and YcgB, and the mRNA change
of the same genes (DESeq2), from the table written by code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py.

Reads   output/intermediate/sdsR_limma_with_fig5_sets.tsv
Usage:  python -I -B code/statistics_in_text/sdsr_module_protein_changes.py
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

L = pd.read_csv(paths.need(paths.intermediate("sdsR_limma_with_fig5_sets.tsv")), sep="\t").set_index("gl")
folds = []
for g in ("yeag", "yeah", "ycgb"):
    r = L.loc[g]; folds.append(2 ** r.logFC)
    print(f"{r.Gene}: protein log2 change {r.logFC:+.3f} = {2 ** r.logFC:.2f}-fold (p {r.pvalue:.1e}, FDR {r.fdr:.1e}); "
          f"mRNA log2 change {r.mrna:+.3f} = {2 ** r.mrna:.2f}-fold")
print(f"module proteins in the sdsR deletion: {min(folds):.1f}- to {max(folds):.1f}-fold of wild type")
