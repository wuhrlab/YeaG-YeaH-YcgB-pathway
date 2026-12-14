"""Supplementary Tables S1 to S4.

Usage:  python -I -B code/supplementary_tables/build_supplementary_tables.py

Nothing is re-fitted or re-analysed here: every sheet is a table that an earlier script of this repository wrote (or a
processed input table), re-labelled, with a README sheet that says what each column is. One Excel file per table in
output/tables/ plus one CSV per data sheet in output/tables/csv/.

    S1  time course                                   Table_S1_time_course.xlsx
    S2  apparent half-lives per strain and replicate  Table_S2_half_lives.xlsx
    S3  co-evolution with YeaG                        Table_S3_coevolution.xlsx
    S4  substrate classes; values of Fig. 5D          Table_S4_substrate_classes.xlsx

Reads
    data/processed/annotation/UP000000625_83333.fasta                       gene -> accession, protein name
    data/processed/chemostat_half_lives/lab_total_halflives_by_rep_ceiling8.csv
    data/processed/knockout_dia/design.tsv, genes_maxlfq_unique_log2.csv    (counts only)
    data/processed/structure/sub_yeaH_full_scores.tsv                       (counts only)
    data/external/mcquail2024/Supplementary Data 4.xlsx                     (counts only)
    output/intermediate/: fig1_trajectories_A1_k5.csv, fig1_sem_k5.csv, fig1_annotation_k5.csv,
        template_distance_all_proteins.csv, ecoli_k12_localization_from_features.tsv, coev_yeaG_normalised.tsv,
        substrate_sets_gupta_criterion.csv, fig5_sets.tsv, fig5_survival.tsv, fig5_halflives.tsv, fig5_gupta_halflives.tsv,
        carbon_runout_vs_fig5_sets.tsv (counts only), fig5_ftsh_batch.tsv (second sheet of S4: the values of Fig. 5D)

The counts of the substrate sets are asserted against the numbers the manuscript states; a mismatch stops the build before
Table S4 is written.
"""
import os, re, sys
import numpy as np, pandas as pd
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

OUT = paths.TABLES; CSV = paths.table("csv"); os.makedirs(CSV, exist_ok=True)
FASTA = paths.data("annotation", "UP000000625_83333.fasta")

# ---------------------------------------------------------------- gene -> accession, symbol, protein name
ACC, SYM, NAME = {}, {}, {}
for ln in open(FASTA):
    if ln.startswith(">"):
        m = re.match(r">\w+\|(\w+)\|\S+ (.*?) OS=.*?GN=(\S+)", ln)
        if m and m.group(3).lower() not in ACC:
            ACC[m.group(3).lower()] = m.group(1); SYM[m.group(3).lower()] = m.group(3); NAME[m.group(3).lower()] = m.group(2)


# synonyms (older gene names in the turnover tables): UniProt "Gene Names" of the localization table, unique matches only
_u = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t")
_syn = {}
for e, names, pn in zip(_u["Entry"], _u["Gene Names"].fillna(""), _u["Protein names"].fillna("")):
    toks = names.split()
    if toks and toks[0].lower() not in ACC:
        ACC[toks[0].lower()] = e; SYM[toks[0].lower()] = toks[0]; NAME[toks[0].lower()] = pn.split(" (")[0]
    for s in toks[1:]:
        _syn.setdefault(s.lower(), set()).add((e, toks[0] if toks else "", pn.split(" (")[0]))
SYN = {k: next(iter(v)) for k, v in _syn.items() if len(v) == 1 and k not in ACC}


def ident(genes):
    """gene symbol (any case) -> symbol, accession, protein name. A primary UniProt name is matched first; otherwise a
    synonym that belongs to exactly one UniProt entry (the symbol of the source table is kept); blank when neither."""
    gl = pd.Series(genes).astype(str).str.lower().values
    return pd.DataFrame({"gene": [SYM.get(g, o) for g, o in zip(gl, genes)],
                         "uniprot_accession": [ACC.get(g) or SYN.get(g, ("",))[0] for g in gl],
                         "protein_name": [NAME.get(g) or (SYN[g][2] if g in SYN else "") for g in gl],
                         "accession_matched_by": ["primary gene name" if g in ACC else "synonym" if g in SYN else
                                                  "ambiguous synonym" if g in _syn else "no match" for g in gl]})


# The paper carries one definition of substrates: the words of the two-level scheme must not reach a table.
OLD_WORDS = re.compile(r"\b(tiers?|strict|relaxed|loose)\b", re.I)


def write(fname, title, about, sources, sheets, coldoc):
    """sheets: {sheet name: DataFrame}; coldoc: list of (sheet, column or column group, description)."""
    path = f"{OUT}/{fname}.xlsx"
    # `sources` is not written into the sheet: it is the record, in this script, of where each table comes from.
    readme = [[title], [""], *[[a] for a in about], [""], ["Sheet", "Column", "Description"], *[list(c) for c in coldoc]]
    hits = [t for row in readme for t in row if OLD_WORDS.search(str(t))]
    for name, df in sheets.items():
        hits += [f"{name}: column {c}" for c in df.columns if OLD_WORDS.search(str(c))]
        for c in df.select_dtypes(exclude=["number", "bool"]).columns:
            hits += [f"{name}.{c}: {v}" for v in df[c].dropna().astype(str).unique() if OLD_WORDS.search(v)]
    assert not hits, (fname, hits[:10])
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame(readme).to_excel(xw, sheet_name="README", index=False, header=False)
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            df.to_csv(f"{CSV}/{fname}__{name}.csv", index=False)
        wb = xw.book
        wb._named_styles["Normal"].font = Font(name="Arial", size=10)
        ws = wb["README"]
        ws["A1"].font = Font(name="Arial", size=12, bold=True)
        ws.column_dimensions["A"].width = 30; ws.column_dimensions["B"].width = 38; ws.column_dimensions["C"].width = 120
        for row in ws.iter_rows():
            for c in row:
                c.alignment = Alignment(wrap_text=False, vertical="top")
            if row[0].value == "Sheet":
                for c in row: c.font = Font(name="Arial", size=10, bold=True)
        for name, df in sheets.items():
            ws = wb[name]; ws.freeze_panes = "B2"
            for j, col in enumerate(df.columns, 1):
                ws.cell(1, j).font = Font(name="Arial", size=10, bold=True)
                w = max(len(str(col)), int(df[col].astype(str).str.len().quantile(.9)) if len(df) else 0)
                ws.column_dimensions[get_column_letter(j)].width = min(max(w + 2, 8), 48)
    print(f"{fname}: " + ", ".join(f"{n} {df.shape[0]} x {df.shape[1]}" for n, df in sheets.items()))


# =============================================================== S1  time course
tr = pd.read_csv(paths.need(paths.intermediate("fig1_trajectories_A1_k5.csv"))); se = pd.read_csv(paths.need(paths.intermediate("fig1_sem_k5.csv")))
an = pd.read_csv(paths.need(paths.intermediate("fig1_annotation_k5.csv"))); di = pd.read_csv(paths.need(paths.intermediate("template_distance_all_proteins.csv")))
T = [c for c in tr.columns if c.replace(".", "").isdigit()]
assert (tr["Gene Symbol"] == se["Gene Symbol"]).all() and (tr["Gene Symbol"] == an["Gene Symbol"]).all()
assert sorted(tr.cluster.unique()) == [0, 1, 2, 3, 4]
idn = ident(tr["Gene Symbol"]).drop(columns="accession_matched_by")
REG = {"ribosomal": "ribosomal_protein", "ntrc": "NtrC_regulon", "rpoN": "sigma54_RpoN_regulon", "rpoS": "sigma38_RpoS_regulon",
       "rpoH": "sigma32_RpoH_regulon", "rpoE": "sigma24_RpoE_regulon", "flia": "sigma28_FliA_regulon", "rpoD": "sigma70_RpoD_regulon",
       "fecI": "sigma19_FecI_regulon"}
s1 = pd.concat([idn, (tr.cluster + 1).rename("cluster"),
                tr["Gene Symbol"].map(di.set_index("Gene Symbol").dist_ramp).rename("distance_to_induction_template").round(4),
                an[list(REG)].rename(columns=REG),
                tr[T].round(4).rename(columns={t: f"log2_rel_{float(t):g}h" for t in T})], axis=1)
s1sem = pd.concat([idn[["gene", "uniprot_accession"]], se[T].round(4).rename(columns={t: f"sem_{float(t):g}h" for t in T})], axis=1)
write("Table_S1_time_course",
      "Supplementary Table S1. Proteome time course of nitrogen starvation (2,580 proteins, 18 time points).",
      ["E. coli NCM3722 grown into nitrogen starvation on limiting ammonium; three biological replicate cultures, each one TMTpro 18-plex.",
       "Values are log2 relative abundance: replicate-averaged, each protein relative to its own mean over the 18 time points.",
       "The measurement is compositional (share of total protein). Growth stops at 6.25 h."],
      ["output/intermediate/fig1_trajectories_A1_k5.csv", "output/intermediate/fig1_sem_k5.csv",
       "output/intermediate/fig1_annotation_k5.csv (regulons from RegulonDB)", "output/intermediate/template_distance_all_proteins.csv"],
      {"log2_relative_abundance": s1, "SEM": s1sem},
      [("log2_relative_abundance", "gene / uniprot_accession / protein_name", "Gene symbol as in the search database; accession and name from UniProt proteome UP000000625."),
       ("log2_relative_abundance", "cluster", "k-means cluster (k = 5) on these trajectories, numbered 1 to 5 as in Supplementary Fig. S1."),
       # The idealized vector is drawn in Fig. 1B, the histogram of these distances is Supplementary Fig. S1E, and they are the x axis of
       # Fig. 4B.
       ("log2_relative_abundance", "distance_to_induction_template", "Root-mean-square deviation (log2 units) from the idealized induction template (Fig. 1B; Methods; histogram in Supplementary Fig. S1E; x axis of Fig. 4B); smaller = closer."),
       ("log2_relative_abundance", "ribosomal_protein, *_regulon", "TRUE if the gene is a ribosomal protein or a member of the named regulon (RegulonDB)."),
       ("log2_relative_abundance", "log2_rel_<t>h", "log2 relative abundance at t hours after inoculation into the limiting medium, mean of three replicates."),
       ("SEM", "sem_<t>h", "Standard error of the mean of the three replicates, log2 units.")])

# =============================================================== S2  half-lives per replicate
hl = pd.read_csv(paths.data("chemostat_half_lives", "lab_total_halflives_by_rep_ceiling8.csv"), index_col=0)
hl = hl[hl.index.notna() & (hl.index != "gene names")]                       # one entry has no gene symbol in the source table ("nan"); omitted
loc = pd.read_csv(paths.need(paths.intermediate("ecoli_k12_localization_from_features.tsv")), sep="\t").drop_duplicates("g").set_index("g")
COMP = {"cytoplasm-facing": "cytoplasm", "IM cytoplasm-facing": "cytoplasm", "IM periplasm-facing": "membrane",
        "IM topology unknown": "membrane", "exported": "periplasm / exported"}
chk = pd.read_csv(paths.need(paths.intermediate("fig5_halflives.tsv")), sep="\t").dropna(subset=["compartment"])
assert (chk["class"].map(COMP) == chk.compartment).all()            # same mapping as Figure 5 of the manuscript
RN = {"WT_1": "WT_rep1", "WT_2": "WT_rep2", "dyeaG_1": "delta_yeaG_rep1", "dyeaG_2": "delta_yeaG_rep2",
      "dyeaH_1": "delta_yeaH_rep1", "dyeaH_2": "delta_yeaH_rep2", "dycgB_1": "delta_ycgB_rep1", "dycgB_2": "delta_ycgB_rep2",
      "yeaG-K116A_1": "yeaG_K116A_rep1", "yeaG-K426A_1": "yeaG_K426A_rep1", "yeaG-K426A_2": "yeaG_K426A_rep2"}
assert set(RN) == set(hl.columns)
s2 = pd.concat([ident(hl.index), pd.Series(hl.index.map(loc["class"].map(COMP)), name="compartment").fillna(""),
                hl[list(RN)].round(3).rename(columns={k: f"half_life_h_{v}" for k, v in RN.items()}).reset_index(drop=True)], axis=1)
write("Table_S2_half_lives",
      "Supplementary Table S2. Apparent protein half-lives in nitrogen-limited chemostats, per strain and replicate.",
      ["Chemostats at a nominal doubling time of 6 h; half-lives from the decay of the pre-existing (light) protein after the label switch.",
       "The half-life is the apparent one: dilution by growth plus degradation. A protein that is not degraded has the dilution half-life (about 6 h).",
       "Values at or above the fit ceiling are set to 8 h; a non-positive fitted half-life (no decay) is also set to 8 h. Empty = not quantified in that run.",
       "Nothing is corrected for run-to-run differences in dilution rate.",
       "One entry without a gene symbol in the source table is omitted."],
      ["data/processed/chemostat_half_lives/lab_total_halflives_by_rep_ceiling8.csv", "output/intermediate/ecoli_k12_localization_from_features.tsv"],
      {"half_lives": s2},
      [("half_lives", "uniprot_accession / accession_matched_by", "The gene names of the turnover tables come from the sequence database of the original search. Accession by the primary UniProt K-12 gene name, else by a synonym that belongs to one entry only; blank where the name is ambiguous or absent in UniProt K-12."),
       ("half_lives", "compartment", "Subcellular assignment from UniProt annotation, as used in Fig. 5A (cytoplasm includes inner-membrane proteins facing the cytoplasm)."),
       ("half_lives", "half_life_h_<strain>_rep<n>", "Apparent half-life in hours; WT = NCM3722 wild type; yeaG_K116A has one replicate.")])

# =============================================================== S3  co-evolution
co = pd.read_csv(paths.need(paths.intermediate("coev_yeaG_normalised.tsv")), sep="\t")
s3 = pd.DataFrame({"gene": co.gene, "uniprot_accession": co.acc, "protein_name": co.gene.astype(str).str.lower().map(NAME).fillna(""),
                   "rank_final": co.nrank, "local_z": co.local_z.round(3), "rank_anchor_corrected": co["rank"],
                   "excess": co.excess.round(5), "raw_score_vs_YeaG": co.score.round(5), "mean_score_vs_24_anchors": co.ref_mean.round(5),
                   "sd_score_vs_24_anchors": co.ref_sd.round(5), "n_anchors": co.n_ref, "protein_length": co["len"],
                   "alignment_depth": co.ndepth, "depth_decile": co.dbin + 1, "percentile_of_excess_within_depth_decile": (100 * co.pct_in_decile).round(2),
                   "neighborhood_median_excess": co.local_med.round(5), "neighborhood_scaled_MAD": co.local_mad.round(5)}).sort_values("rank_final")
write("Table_S3_coevolution",
      "Supplementary Table S3. Co-evolution of every E. coli protein with YeaG (3,679 proteins).",
      ["Each protein is scored against YeaG and against 24 unrelated anchor proteins; 'excess' is the score against YeaG minus the mean over the anchors.",
       "The final statistic compares each protein with its 300 nearest neighbors in alignment depth and protein length: local_z = (excess - neighborhood median) / (1.4826 x neighborhood MAD).",
       "Proteins are ranked on local_z (rank_final); rank_anchor_corrected ranks on the excess alone."],
      ["output/intermediate/coev_yeaG_normalised.tsv"],
      {"coevolution_with_YeaG": s3},
      [("coevolution_with_YeaG", "rank_final / local_z", "Rank and value of the depth- and length-normalized statistic (Fig. 4B; Supplementary Fig. S2B,C)."),
       ("coevolution_with_YeaG", "rank_anchor_corrected / excess", "Rank and value before the depth and length step."),
       ("coevolution_with_YeaG", "raw_score_vs_YeaG", "Raw co-evolution score of the protein against YeaG."),
       ("coevolution_with_YeaG", "mean/sd_score_vs_24_anchors, n_anchors", "The same score against the unrelated anchor proteins."),
       ("coevolution_with_YeaG", "alignment_depth / depth_decile", "Number of sequences in the protein's alignment; decile 1 = shallowest."),
       ("coevolution_with_YeaG", "percentile_of_excess_within_depth_decile", "Rank-based alternative to local_z (100 = highest excess in its depth decile).")])

# =============================================================== S4  substrate classes
b = pd.read_csv(paths.need(paths.intermediate("substrate_sets_gupta_criterion.csv"))).drop_duplicates("gl")
b = b[b.gl.notna() & (b.gl != "gene names")].set_index("gl")
f5 = pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")), sep="\t").drop_duplicates("gl").set_index("gl")
f5 = f5[f5.index.notna() & (f5.index != "gene names")]; assert set(f5.index) <= set(b.index)
b = b.loc[f5.index]
# ONE definition of substrates (legend of Fig. 5 and Supplementary Methods): degrading in wild type at p < 0.05, stabilized in
# the knockout at p < 0.10, at least 60 % of active degradation removed. fig5_sets.tsv codes that as 'strict'; 'loose' = passes
# only when both p-values are doubled; 'none' = passes at neither pair of thresholds.
#   YeaG-pathway substrate        tier_pooled == 'strict'  (dyeaG, dyeaH, dycgB pooled; the gold set of Figure 5)
#   canonical-protease substrate  tier_canon  == 'strict'  (dclpP dlon dhslV; the purple set)
#   assigned to neither pathway   tier_pooled == 'none' and tier_canon == 'none', the comparison group of Figure 5 (panels E
#                                 and H) and of the Supplementary Methods. The proteins that pass only at doubled p-values are
#                                 FALSE in all three columns.
# The column for dyeaG alone (tier_yeaG) is not carried: the manuscript defines no set from dyeaG alone; only measured
# quantities are from dyeaG alone, and those columns (this_study_delta_yeaG_*) stay.
assert set(f5.tier_pooled) | set(f5.tier_canon) <= {"strict", "loose", "none"}
SUB_Y, SUB_C = f5.tier_pooled == "strict", f5.tier_canon == "strict"
NEITHER = (f5.tier_pooled == "none") & (f5.tier_canon == "none")
ONLY_DOUBLED_Y = f5.tier_pooled == "loose"                           # needed for one reference group of the text, not a column


def passes(pref, ko, p_deg, p_stab):
    return (b[f"{pref}p_deg"] < p_deg) & (b[f"{pref}p_{ko}"] < p_stab) & (b[f"{pref}f_{ko}"] >= 0.60)


# the three columns are exactly the stated thresholds on the p-values and fractions that the table itself carries
assert (passes("L_", "pathway", .05, .10) == SUB_Y).all() and (passes("G_", "TKO", .05, .10) == SUB_C).all()
assert ((~passes("L_", "pathway", .10, .20) & ~passes("G_", "TKO", .10, .20)) == NEITHER).all()
assert not (NEITHER & (SUB_Y | SUB_C)).any()

# ---- counts of each set against the numbers of the manuscript and of its figures. Counting only; every universe is an
# existing table. The last argument of expect() says where the number is used.
CHK = []


def expect(what, got, want, quote):
    CHK.append((what, got, want)); print(f"  {'ok      ' if got == want else 'MISMATCH'} {what}: {got:,} (expected {want:,})   <- {quote}")


def n_in(flag, genes):
    """number of the given proteins (lower-case gene symbols) that carry the flag"""
    return int(flag.reindex(pd.Index(genes), fill_value=False).sum())


print("Table S4, counts of the sets against the manuscript:")
sv = pd.read_csv(paths.need(paths.intermediate("fig5_survival.tsv")), sep="\t"); h9 = pd.read_csv(paths.need(paths.intermediate("fig5_halflives.tsv")), sep="\t"); gu = pd.read_csv(paths.need(paths.intermediate("fig5_gupta_halflives.tsv")), sep="\t")
for d_, n_, q_ in ((gu, 2373, "Fig. 5B, proteins of the panel"), (h9, 996, "Fig. 5C, proteins of the panel (Supplementary Methods: 996 proteins)"),
                   (sv, 697, "Fig. 5F, proteins with a wild-type rate above 0.005 per h in both datasets (Supplementary Methods: 697 proteins)")):
    assert not d_.gl.duplicated().any(); expect("proteins of the panel", len(d_), n_, q_)
Q_I = "Supplementary Fig. S3B, sets among the 697 proteins of Fig. 5F"
expect("YeaG-pathway substrates among the 697 proteins of Fig. 5F", n_in(SUB_Y, sv.gl), 155, Q_I)
expect("assigned to neither pathway among the 697 proteins of Fig. 5F", n_in(NEITHER, sv.gl), 226, Q_I)
# the n of the sets of Figure 5 (printed in the keys of B, C and F and of Supplementary Fig. S3B; those of E are not printed) - not in the legend text
FIGN = "sets of Figure 5, not in the legend text"
expect("Fig. 5B key, YeaG-pathway substrates among the 2,373", n_in(SUB_Y, gu.gl), 186, FIGN)
expect("Fig. 5C key, canonical-protease substrates among the 996", n_in(SUB_C, h9.gl), 198, FIGN)
expect("Fig. 5E, YeaG-pathway substrates among the 996", n_in(SUB_Y, h9.gl), 160, FIGN)
expect("Fig. 5E, assigned to neither among the 996", n_in(NEITHER, h9.gl), 471, FIGN)
expect("keys of Fig. 5F and Supplementary Fig. S3B, canonical-protease substrates among the 697", n_in(SUB_C, sv.gl), 180, FIGN)
# Supplementary Fig. S3C: classes of the earlier survey with a fraction removed by the yeaG deletion
Q_J = "Supplementary Fig. S3C, proteins per class of the earlier survey with a value in ΔyeaG"
vj = b.G_S2_class[b.L_f_dyeaG.notna()].value_counts()
for cls_, n_ in (("Actively degrading in Tripple KO", 84), ("Redundant", 34), ("Additive", 67), ("ClpP only", 53), ("Lon only", 12)):
    expect(f"Supplementary Fig. S3C, class '{cls_}' with a value in ΔyeaG", int(vj.get(cls_, 0)), n_, Q_J)
# knockout set: nitrogen-starved runs, proteins with at least two wild-type values
kd = pd.read_csv(paths.data("knockout_dia", "design.tsv"), sep="\t"); kd = kd[kd.condition == "N"]; km = pd.read_csv(paths.data("knockout_dia", "genes_maxlfq_unique_log2.csv"), index_col=0)
kx = km[kd.run]; kx = kx[kx[list(kd[kd.group == "WT_N"].run)].notna().sum(1) >= 2]
klow = {g.lower(): g for g in km.index}; kgl = [g for g in f5.index if klow.get(g) in kx.index]
Q_K = "Supplementary Fig. S5: 182 YeaG-pathway substrates among the 2,468 proteins quantified in at least two wild-type runs"
expect("proteins of the knockout set", len(kx), 2468, Q_K)
expect("YeaG-pathway substrates quantified in the knockout set", n_in(SUB_Y, kgl), 182, Q_K)
expect("canonical-protease substrates quantified in the knockout set", n_in(SUB_C, kgl), 394, "Supplementary Fig. S5: canonical-protease substrates (n = 394)")
# carbon run-out of Manzanarez et al. 2026 (carbon_runout_vs_fig5_sets.tsv; proteins with a value at 24 h)
cx = pd.read_csv(paths.need(paths.intermediate("carbon_runout_vs_fig5_sets.tsv")), sep="\t"); cx = cx[cx.dep_24.notna() & cx.gl.isin(f5.index)]; assert not cx.gl.duplicated().any()
Q_C = "Discussion, carbon run-out of Manzanarez et al. 2026: proteins of the two groups compared"
expect("YeaG-pathway substrates in the carbon run-out", n_in(SUB_Y, cx.gl), 179, Q_C)
expect("assigned to neither pathway in the carbon run-out", n_in(NEITHER, cx.gl), 1223, Q_C)
# ΔsdsR proteome of McQuail et al. 2024: module proteins and substrates of both pathways left out
sl = pd.read_excel(paths.external("mcquail2024", "Supplementary Data 4.xlsx"), "Limma_results_V1")
sl = sl.assign(gl=sl.Gene.astype(str).str.lower()).drop_duplicates("gl"); sl = sl[sl.logFC.notna()]
MOD = {"yeag", "yeah", "ycgb"}; sy, sc = set(f5.index[SUB_Y]) - MOD, set(f5.index[SUB_C]) - MOD; sb = sy & sc; sy -= sb; sc -= sb
sd_ = set(f5.index[ONLY_DOUBLED_Y]) - MOD - sc
Q_S = "Fig. 6B: YeaG-pathway substrates (n = 156) and canonical-protease substrates (n = 333) in the ΔsdsR proteome"
expect("YeaG-pathway substrates in the ΔsdsR proteome", int(sl.gl.isin(sy).sum()), 156, Q_S)
expect("canonical-protease substrates in the ΔsdsR proteome", int(sl.gl.isin(sc).sum()), 333, Q_S)
expect("reference group of the ΔsdsR proteome", int((~sl.gl.isin(sy | sc | sb | sd_)).sum()), 1523,
       "Fig. 6B: all other quantified proteins (n = 1,523; in neither substrate set, without the proteins that pass the YeaG-pathway criteria only at doubled p-values)")
# MIDAS co-folding screen (sub_yeaH_full_scores.tsv): the 446 screened proteins
ms = pd.read_csv(paths.data("structure", "sub_yeaH_full_scores.tsv"), sep="\t"); ms = ms[ms.set != "shuffled"]; mg = ms.gene.astype(str).str.lower(); assert not mg.duplicated().any()
Q_M = "Results, MIDAS co-folding screen: 446 proteins, of which 148 YeaG-pathway substrates"
expect("proteins of the MIDAS screen", len(ms), 446, Q_M)
expect("YeaG-pathway substrates in the MIDAS screen", n_in(SUB_Y, mg), 148, Q_M)
bad = [c for c in CHK if c[1] != c[2]]
assert not bad, f"counts differ from the manuscript, Table S4 NOT written: {bad}"
print(f"  all {len(CHK)} counts agree. In the table ({len(f5):,} proteins of either dataset): YeaG-pathway substrates {int(SUB_Y.sum())}, canonical-protease substrates "
      f"{int(SUB_C.sum())} (both {int((SUB_Y & SUB_C).sum())}), assigned to neither pathway {int(NEITHER.sum()):,}, in no set and not in the comparison group "
      f"{int((~SUB_Y & ~SUB_C & ~NEITHER).sum())}; set from ΔyeaG alone (not carried) {int((f5.tier_yeaG == 'strict').sum())}, of which {int(((f5.tier_yeaG == 'strict') & SUB_Y).sum())} in the pooled set")

s4 = ident(b.index)
s4["compartment"] = pd.Series(b.index.map(loc["class"].map(COMP))).fillna("").values
s4["YeaG_pathway_substrate"] = SUB_Y.values
s4["canonical_protease_substrate"] = SUB_C.values
s4["assigned_to_neither_pathway"] = NEITHER.values
# the column is named after the file of the earlier survey that carries the classes (its Supplementary Data 2)
s4["class_in_Gupta_2024_Supplementary_Data_2"] = b.G_S2_class.fillna("").values


def block(pref, lab, kos):
    d = pd.DataFrame(index=b.index)
    d[f"{lab}_WT_n_replicates"] = b[f"{pref}n_wt"]; d[f"{lab}_WT_half_life_h"] = b[f"{pref}t_wt"].round(3)
    d[f"{lab}_WT_p_degrading"] = b[f"{pref}p_deg"]; d[f"{lab}_WT_active_rate_per_h"] = b[f"{pref}k_act"].round(5)
    for ko, name in kos:
        d[f"{lab}_{name}_n_replicates"] = b[f"{pref}n_{ko}"]; d[f"{lab}_{name}_half_life_h"] = b[f"{pref}t_{ko}"].round(3)
        d[f"{lab}_{name}_p_stabilized"] = b[f"{pref}p_{ko}"]; d[f"{lab}_{name}_fraction_of_active_degradation_removed"] = b[f"{pref}f_{ko}"].round(4)
    return d.reset_index(drop=True)


s4 = pd.concat([s4, block("L_", "this_study", [("dyeaG", "delta_yeaG"), ("dyeaH", "delta_yeaH"), ("dycgB", "delta_ycgB"), ("pathway", "pathway_pooled")]),
                block("G_", "Gupta2024", [("TKO", "delta_clpP_lon_hslV"), ("clpP", "delta_clpP"), ("lon", "delta_lon"), ("hslV", "delta_hslV")])], axis=1)
# ---- second sheet: the values of Fig. 5D (batch nitrogen starvation of the ftsH deletion and of its parent strain; written by
# code/figure5/build_ftsh_batch.py). The two set columns are the ones of the first sheet; the comparison group of the panel is
# the cytoplasmic part of the proteins assigned to neither pathway.
fb = pd.read_csv(paths.need(paths.intermediate("fig5_ftsh_batch.tsv")), sep="\t")
assert len(fb) == 1084 and not fb.gl.duplicated().any() and fb[["parent", "ftsH"]].notna().all().all()
assert (fb.set_yeaG.values == SUB_Y.reindex(fb.gl, fill_value=False).values).all()
assert (fb.set_canonical.values == SUB_C.reindex(fb.gl, fill_value=False).values).all()
assert (fb.neither.values == (NEITHER.reindex(fb.gl, fill_value=False).values & (fb.compartment == "cytoplasm").values)).all()
assert (fb.compartment.values == pd.Series(fb.gl.map(loc["class"].map(COMP))).values).all()
s4b = ident(fb.gl)
s4b["compartment"] = fb.compartment.values
s4b["YeaG_pathway_substrate"] = fb.set_yeaG.values
s4b["canonical_protease_substrate"] = fb.set_canonical.values
s4b["cytoplasmic_and_assigned_to_neither_pathway"] = fb.neither.values
s4b["log2_change_parent_strain"] = fb.parent.values
s4b["log2_change_delta_ftsH"] = fb.ftsH.values
print(f"  second sheet (Fig. 5D): {len(s4b):,} proteins; YeaG-pathway substrates {int(fb.set_yeaG.sum())}, canonical-protease substrates "
      f"{int(fb.set_canonical.sum())}, cytoplasmic and assigned to neither pathway {int(fb.neither.sum())}")

write("Table_S4_substrate_classes",
      "Supplementary Table S4. Substrate classes: the YeaG pathway and the canonical proteases, by one procedure on both datasets.",
      ["Columns 'this_study_*': nitrogen-limited chemostats of this study (wild type, ΔyeaG, ΔyeaH, ΔycgB; 'pathway_pooled' = the three deletions pooled as replicates).",
       "Columns 'Gupta2024_*': our re-analysis of the replicate half-lives published by Gupta et al. 2024 (wild type, ΔclpP Δlon ΔhslV and the single deletions), by the same procedure.",
       "Procedure (Gupta et al. 2024): (1) degrading in wild type: one-tailed t-test of the replicate half-lives against 6 h; (2) stabilized in a knockout: one-tailed pooled-variance t-test, knockout against wild type;",
       "(3) fraction of active degradation removed = max(0, k_WT - k_KO) / (k_WT - D), with k = ln2 / half-life and D = ln2 / 6 h.",
       "Substrates, by one definition for both pathways (Fig. 5): p(degrading) < 0.05 in wild type, p(stabilized) < 0.10 in the knockout, and fraction of active degradation removed >= 0.60.",
       "YeaG-pathway substrates: the knockout is ΔyeaG, ΔyeaH and ΔycgB pooled ('pathway_pooled'). Canonical-protease substrates: the knockout is ΔclpP Δlon ΔhslV.",
       "Proteins that pass these criteria only when both p-values are doubled (p < 0.10 and p < 0.20) are not substrates and are kept out of the comparison group:",
       "a protein is assigned to neither pathway when it passes the criteria for neither the YeaG pathway nor the canonical proteases even with both p-values doubled.",
       "The tests need both wild-type replicates and at least two knockout replicates; where these are missing the p-value is empty and the protein cannot pass the criteria of that pathway.",
       "The table lists the proteins of both datasets, so the number of proteins in a set depends on the proteins quantified in the dataset at hand.",
       "Half-lives are means over replicates after setting values at or above the ceiling to 8 h. The fraction removed is unstable (and can exceed 1) where the wild-type active rate is near zero.",
       "One entry without a gene symbol in the source tables is omitted.",
       "Sheet 'batch_starvation_ftsH': the values of Fig. 5D, the change in protein abundance over nitrogen starvation in batch culture in ΔftsH and in its parent strain (four multiplexed proteomes of Gupta et al. 2024, PRIDE PXD042444), for the 1,084 proteins quantified in all four runs."],
      ["output/intermediate/substrate_sets_gupta_criterion.csv", "output/intermediate/fig5_sets.tsv",
       "output/intermediate/ecoli_k12_localization_from_features.tsv", "output/intermediate/fig5_ftsh_batch.tsv"],
      {"substrate_classes": s4, "batch_starvation_ftsH": s4b},
      [("substrate_classes", "uniprot_accession / accession_matched_by", "The gene names of the turnover tables come from the sequence database of the original search. Accession by the primary UniProt K-12 gene name, else by a synonym that belongs to one entry only; blank where the name is ambiguous or absent in UniProt K-12."),
       ("substrate_classes", "YeaG_pathway_substrate", "TRUE = YeaG-pathway substrate: passes the three criteria with ΔyeaG, ΔyeaH and ΔycgB pooled (columns this_study_WT_p_degrading and this_study_pathway_pooled_*). The YeaG-pathway substrates of Fig. 5."),
       ("substrate_classes", "canonical_protease_substrate", "TRUE = canonical-protease substrate: passes the three criteria in ΔclpP Δlon ΔhslV against wild type in the Gupta et al. 2024 data (columns Gupta2024_WT_p_degrading and Gupta2024_delta_clpP_lon_hslV_*). The canonical-protease substrates of Fig. 5."),
       ("substrate_classes", "assigned_to_neither_pathway", "TRUE = assigned to neither pathway: passes the criteria for neither the YeaG pathway nor the canonical proteases even with both p-values doubled; the comparison group of Fig. 5E and Fig. 5H. FALSE for substrates and for proteins that pass the criteria of a pathway only at doubled p-values."),
       ("substrate_classes", "class_in_Gupta_2024_Supplementary_Data_2", "Class as published in Supplementary Data 2 of Gupta et al. 2024 (blank = not in that table); the classes of Supplementary Fig. S3C."),
       ("substrate_classes", "*_WT_p_degrading", "One-tailed p of the test that the wild-type half-life is below 6 h (empty when fewer than two replicates)."),
       ("substrate_classes", "*_WT_active_rate_per_h", "ln2 / half-life minus the dilution rate ln2 / 6 h."),
       ("substrate_classes", "*_<knockout>_p_stabilized", "One-tailed p of the test that the half-life is longer in the knockout than in wild type."),
       ("substrate_classes", "*_<knockout>_fraction_of_active_degradation_removed", "See procedure (3) above."),
       ("batch_starvation_ftsH", "log2_change_parent_strain / log2_change_delta_ftsH", "Mean log2 signal of the last three of the six samples minus that of the first three, minus the median of this difference over the cytoplasmic proteins assigned to neither pathway; mean of the two experiments of the strain (Supplementary Methods)."),
       ("batch_starvation_ftsH", "YeaG_pathway_substrate / canonical_protease_substrate", "As in the sheet substrate_classes; the two substrate sets of Fig. 5D."),
       ("batch_starvation_ftsH", "cytoplasmic_and_assigned_to_neither_pathway", "TRUE = assigned to neither pathway (as in the sheet substrate_classes) and cytoplasmic: the proteins the changes are relative to, and the comparison group of Fig. 5D."),
       ("batch_starvation_ftsH", "compartment", "Subcellular assignment from UniProt annotation, as used in Fig. 5A.")])
