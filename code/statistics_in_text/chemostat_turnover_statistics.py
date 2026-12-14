"""Numbers quoted in the text for the chemostat half-lives and for the two degradation pathways
(Results on Figures 3 and 5, the corresponding Discussion paragraphs, and the Supplementary Methods sections
"15N chemostat labeling and half-lives" and "Substrate assignment and attribution between the two pathways").

Every value is recomputed from the tables the figure scripts read; nothing is fitted here.
Each line printed gives the statistic, the value computed, and the value as it is printed in the text.

Reads   output/intermediate/  (written by code/figure3 and code/figure5; run those first)
            strain_means_TD6.csv, fig5_survival.tsv, fig5_meta.json, fig5_sets.tsv, fig5_tier_fdr.json,
            fig5_decomposition.json, fig5_halflives.tsv, fig5_keywords_rank.tsv, fig5_keywords_rank.json,
            fig3_halflives_by_strain.tsv, gupta_Nlim6_halflives_by_strain_rep.csv,
            per_protein_kdeg_lab_and_gupta_TD6_tmin0.csv, and through code/figure5/panels_protease_knockouts.py
            per_protein_kdeg_lab_and_gupta_empiricalD.csv, fig5_gupta_classes.tsv
        data/processed/chemostat_half_lives/, data/processed/structure/fig5_structure.tsv,
        data/processed/annotation/uniprot_keywords_by_gene.csv, data/processed/annotation/UP000000625_83333.fasta
        data/external/gupta2024/MOESM4.xlsx (Table S1 of Gupta et al. 2024: half-lives in carbon-, phosphate- and
        nitrogen-limited chemostats)
Writes  output/statistics/chemostat_turnover_statistics.tsv
"""
import glob, json, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
paths.use("figure5")
import panels_protease_knockouts

I = lambda name: paths.need(paths.intermediate(name))
LN2 = np.log(2)
ROWS = []


def row(topic, statistic, value, in_text):
    ROWS.append(dict(topic=topic, statistic=statistic, computed=value, in_text=in_text))
    print(f"[{topic}] {statistic}: {value}   (text: {in_text})")


# ---------------------------------------------------------------- tables
surv = pd.read_csv(I("fig5_survival.tsv"), sep="\t")
meta = json.load(open(I("fig5_meta.json")))
tiers = pd.read_csv(I("fig5_sets.tsv"), sep="\t").set_index("gl")
fdr = json.load(open(I("fig5_tier_fdr.json")))
dec = json.load(open(I("fig5_decomposition.json")))
hl = pd.read_csv(I("fig5_halflives.tsv"), sep="\t")
f3 = pd.read_csv(I("fig3_halflives_by_strain.tsv"), sep="\t")
_f3 = f3.groupby("gl", as_index=False)[["WT", "dyeaG"]].median()          # one row per gene symbol, as in plot_figure5.py
hl = hl.merge(_f3.rename(columns={"WT": "hl_WT", "dyeaG": "hl_dyeaG"}), on="gl", how="left")
for df in (hl, surv):
    df["tier_path"] = df.gl.map(tiers.tier_pooled).fillna("none")
    df["tier_canon"] = df.gl.map(tiers.tier_canon).fillna("none")

# ---------------------------------------------------------------- Supplementary Methods: runs, ceiling, numbers of proteins
runs = {}
for f in sorted(glob.glob(os.path.join(paths.data("chemostat_half_lives", "per_run"), "*.csv"))):
    m = re.match(r"(.+)_Rep(\d)\.csv", os.path.basename(f)); runs.setdefault(m.group(1).replace("D-", "d"), []).append(int(m.group(2)))
row("design", "replicate runs per strain", "; ".join(f"{s} {len(r)}" for s, r in runs.items()),
    "wild type, dyeaG, dyeaH, dycgB and yeaG(K426A) two replicates, yeaG(K116A) one")
per_rep = pd.read_csv(paths.data("chemostat_half_lives", "lab_total_halflives_by_rep_ceiling8.csv"), index_col=0)
row("design", "largest half-life in the per-replicate table (h)", f"{np.nanmax(per_rep.to_numpy()):g}", "half-lives of 8 h or more set to 8 h")
row("proteins", "with a rate in all nine strains", len(pd.read_csv(I("strain_means_TD6.csv"))), "996")
row("proteins", "wild-type rate above 0.005 per h in both datasets", len(surv), "697")
row("proteins", "of these with a concentration and a molecular weight (partition)", dec["shapley_flux"]["n"], "690")
g24 = pd.read_csv(I("gupta_Nlim6_halflives_by_strain_rep.csv"))
g24["g"] = g24["gene"].astype(str).str.split(r"[;\s,/]+").str[0].str.lower(); g24 = g24.drop_duplicates("g").set_index("g")
kg0 = (LN2 / g24[["WT_t12_rep1", "WT_t12_rep2"]]).sub(LN2 / 6).clip(lower=0).mean(axis=1)
n_ref = int(((kg0 < 0.005) & g24[["WT_t12_rep1", "WT_t12_rep2"]].notna().all(axis=1)).sum())
row("proteins", "reference proteins for the dilution rate of a run (Supplementary Fig. S3B)", n_ref, "447")

# ---------------------------------------------------------------- false-discovery rates of the substrate sets
for side, txt in (("YeaG pathway", "13%"), ("canonical", "8%")):
    v = fdr[side]["strict"]
    row("FDR", f"{side}: control proteins passing / control proteins, FDR",
        f"{v['control_pass']} / {fdr[side]['n_control']}, {v['FDR_pct']}%", txt)
row("sets", "YeaG-pathway substrates / canonical substrates / in both (all genes of the set table)",
    f"{int((tiers.tier_pooled == 'strict').sum())} / {int((tiers.tier_canon == 'strict').sum())} / "
    f"{int(((tiers.tier_pooled == 'strict') & (tiers.tier_canon == 'strict')).sum())}", "see Supplementary Table S4")
row("sets", "MetB, MetE, MetK are YeaG-pathway substrates",
    ", ".join(f"{g} {tiers.tier_pooled.get(g)}" for g in ("metb", "mete", "metk")), "they include MetB, MetE and MetK")

# ---------------------------------------------------------------- Fig. 5A: half-lives by compartment
for c in ("cytoplasm", "membrane", "periplasm / exported"):
    d = hl[hl.compartment == c]
    row("Fig. 5A", f"{c}: n, median half-life wild type -> dyeaG (h), median gain per protein (h), fraction above 5.5 h",
        f"{len(d)}, {d.hl_WT.median():.2f} -> {d.hl_dyeaG.median():.2f}, {(d.hl_dyeaG - d.hl_WT).median():.2f}, "
        f"{100 * (d.hl_WT > 5.5).mean():.0f}% -> {100 * (d.hl_dyeaG > 5.5).mean():.0f}%",
        "5.1 h -> 6.1 h, 0.74 h, 30% -> 75%" if c == "cytoplasm" else "move little")

# ---------------------------------------------------------------- Fig. 5E: wild-type half-life of each set
neither = (hl.tier_path == "none") & (hl.tier_canon == "none")
for name, sel, txt in (("canonical substrates", hl.tier_canon == "strict", "4.3 h"), ("YeaG-pathway substrates", hl.tier_path == "strict", "4.7 h"),
                       ("neither", neither, "5.8 h")):
    v = hl.hl_WT[sel].dropna()
    row("Fig. 5E", f"{name}: n, median wild-type half-life (h)", f"{len(v)}, {v.median():.2f}", txt)

# ---------------------------------------------------------------- Fig. 5F: fraction left by each knockout
pp = meta["per_protein"]
row("Fig. 5F", "Spearman correlation of the two survivals, p", f"{pp['spearman_surv_canon_vs_surv_yeaG']:.3f}, {pp['p']:.1e}", "-0.38, 2e-25")
row("Fig. 5F", "partial rank correlation controlling for both wild-type rates", f"{pp['partial_controlling_both_WT_rates']:.3f}", "-0.36")
ok = surv.dropna(subset=["surv_canon", "surv_yeaG"])
b = pd.qcut(ok.surv_canon.rank(method="first"), 10, labels=False)
rm = ok.groupby(b).agg(x=("surv_canon", "median"), y=("surv_yeaG", "median"), n=("g", "size"))
print("running median, ten bins of equal size (x = fraction left by the triple knockout, y = fraction left by dyeaG):")
print(rm.round(3).to_string())
row("Fig. 5F", "fraction left by dyeaG where the triple removes nearly all (medians of the two lowest bins; their mean)",
    f"{rm.y.iloc[0]:.2f}, {rm.y.iloc[1]:.2f}; {rm.y.iloc[:2].mean():.2f}", "~84%")
row("Fig. 5F", "bin in which the triple removes about two-thirds: fraction left by the triple, by dyeaG",
    f"{rm.x.iloc[3]:.2f}, {rm.y.iloc[3]:.2f}", "~22%")
row("Fig. 5F", "fraction left by dyeaG in the six highest bins (range of the bin medians; median over their proteins)",
    f"{rm.y.iloc[4:].min():.3f} to {rm.y.iloc[4:].max():.3f}; {ok.surv_yeaG[b >= 4].median():.3f}", "~4%")
row("median protein", "ratio of the median rates over the 697 proteins: dyeaG / wild type, triple / wild type",
    f"{ok.L_dyeaG.median() / ok.L_WT.median():.3f}, {ok.G_TKO.median() / ok.G_WT.median():.3f}", "11% and 44%")

# ---------------------------------------------------------------- Fig. 5G: partition
for key, txt in (("shapley_flux", "48% / 43% / 8%"), ("shapley_per_protein", "38% / 51% / 11%")):
    t = dec[key]["total_pct"]
    row("Fig. 5G", f"{dec[key]['weight']}: canonical / YeaG pathway / neither (%), n",
        f"{t['canonical']} / {t['yeaG']} / {t['unexplained']}, {dec[key]['n']}", txt)
row("Fig. 5G", "canonical + YeaG pathway, by mass flux and per protein (%)",
    f"{dec['shapley_flux']['total_pct']['canonical'] + dec['shapley_flux']['total_pct']['yeaG']:.1f}, "
    f"{dec['shapley_per_protein']['total_pct']['canonical'] + dec['shapley_per_protein']['total_pct']['yeaG']:.1f}", "about 90% of turnover")

# ---------------------------------------------------------------- mass flux left by a knockout, the measure of the earlier survey
MW_AA = dict(zip("ACDEFGHIKLMNPQRSTVWY", [71.08, 103.14, 115.09, 129.12, 147.18, 57.05, 137.14, 113.16, 128.17, 113.16,
                                         131.19, 114.10, 97.12, 128.13, 156.19, 87.08, 101.10, 99.13, 186.21, 163.18]))
seqs, key, cur = {}, None, []
for ln in open(paths.data("annotation", "UP000000625_83333.fasta")):
    if ln.startswith(">"):
        if key: seqs[key] = "".join(cur)
        mm = re.search(r"GN=(\S+)", ln); key = mm.group(1).lower() if mm else None; cur = []
    elif key: cur.append(ln.strip())
if key: seqs[key] = "".join(cur)
MW = pd.Series({g: sum(MW_AA.get(c, 110) for c in q) + 18.0 for g, q in seqs.items()})
K = pd.read_csv(I("per_protein_kdeg_lab_and_gupta_TD6_tmin0.csv"), keep_default_na=False, na_values=[""]).set_index("g")
conc = K["conc"].astype(float)


def pct(k, idx):
    """Mass flux in per cent of protein mass per hour over the proteins idx: sum(MW x concentration x rate) / sum(MW x concentration)."""
    k = k.dropna(); w = MW.reindex(k.index) * conc.reindex(k.index); use = w.notna() & k.index.isin(idx)
    return 100 * float((w[use] * k[use]).sum() / w[use].sum()), int(use.sum())


for name, cols, wt_cols, txt in (("dclpP dlon dhslV (earlier survey)", ["G_TKO_1", "G_TKO_2"], ["G_WT_1", "G_WT_2"], "40%, 2,272 proteins"),
                                 ("dyeaG", ["L_dyeaG_1", "L_dyeaG_2"], ["L_WT_1", "L_WT_2"], "72%, 1,850 proteins")):
    k, wt = K[cols].astype(float).mean(axis=1, skipna=True), K[wt_cols].astype(float).mean(axis=1, skipna=True)
    common = k.dropna().index.intersection(wt.dropna().index)
    a, n = pct(k, common); w, _ = pct(wt, common)
    row("mass flux", f"{name}: mass flux left (knockout / wild type over the proteins with a rate in both), proteins", f"{a / w:.3f}, {n:,}", txt)

# ---------------------------------------------------------------- Fig. 5H: predicted disorder
st = pd.read_csv(paths.data("structure", "fig5_structure.tsv"), sep="\t")
st["tier_path"] = st.gl.map(tiers.tier_pooled).fillna("none")
st["tier_canon"] = st.gl.map(tiers.tier_canon).fillna("none")
st["deg_notpath"] = st.gl.map(tiers.deg_yeaG_strict).eq(True) & (st.tier_path == "none")
dis = {"whole proteome": st.f_disorder, "degrading, not YeaG": st.f_disorder[st.deg_notpath],
       "canonical substrates": st.f_disorder[st.tier_canon == "strict"], "YeaG-pathway substrates": st.f_disorder[st.tier_path == "strict"]}
for name, v in dis.items():
    row("Fig. 5H", f"{name}: n, median disordered fraction", f"{len(v):,}, {v.median():.3f}",
        {"YeaG-pathway substrates": "0.010", "degrading, not YeaG": "0.054", "canonical substrates": "0.040"}.get(name, "dashed line"))
y, d_, c_ = dis["YeaG-pathway substrates"], dis["degrading, not YeaG"], dis["canonical substrates"]
row("Fig. 5H", "degrading, not YeaG / YeaG-pathway substrates (fold), two-sided Mann-Whitney p",
    f"{d_.median() / y.median():.1f}, {mannwhitneyu(y, d_, alternative='two-sided').pvalue:.1e}", "five-fold, p = 4e-17")
row("Fig. 5H", "canonical substrates / YeaG-pathway substrates (fold), two-sided Mann-Whitney p",
    f"{c_.median() / y.median():.1f}, {mannwhitneyu(y, c_, alternative='two-sided').pvalue:.1e}", "four-fold")

# ---------------------------------------------------------------- Supplementary Fig. S3A: UniProt keywords (as in plot_figure_S3.py)
kr = pd.read_csv(I("fig5_keywords_rank.tsv"), sep="\t"); kr["q"] = multipletests(kr.p, method="fdr_bh")[1]
REDUNDANT = {"Transmembrane", "Transmembrane helix", "Cell membrane", "Cell inner membrane", "Transcription", "Cell shape"}
sel = kr[(kr.q < .05) & ~kr.keyword.isin(REDUNDANT)]
rib = json.load(open(I("fig5_keywords_rank.json")))["ribosomal"]
kwt = pd.read_csv(paths.data("annotation", "uniprot_keywords_by_gene.csv"))[["g", "kw"]]; kwt["gl"] = kwt.g.str.lower()
e = surv.assign(gl=surv.g.str.lower()).merge(kwt[["gl", "kw"]], on="gl", how="left").dropna(subset=["surv_yeaG"])
e["kws"] = e.kw.astype(str).apply(lambda s_: {x.strip() for x in s_.split(";")})
e["rib"] = e.kws.apply(lambda s_: "Ribosomal protein" in s_); nr = e[~e.rib]
share = lambda v: 100 * float((v <= 0.4).mean())
rows_h = [("Ribosomal protein (tested separately)", rib["n"], share(e.surv_yeaG[e.rib]), rib["p"])]
for _, r in sel.iterrows():
    rows_h.append((r.keyword, int(r.n), share(nr.surv_yeaG[nr.kws.apply(lambda s_: r.keyword in s_)]), r.q))
row("Supplementary Fig. S3A", "keywords tested (carried by at least 12 and absent from at least 12 non-ribosomal proteins); share among all proteins that lose at least 60 % (%)",
    f"{len(kr)}; {share(e.surv_yeaG):.1f}", "dashed line")
for name, n, s_, q in sorted(rows_h, key=lambda r: -r[2]):
    row("Supplementary Fig. S3A", f"{name}: proteins, share that lose at least 60 % of their degradation in dyeaG (%), q (ribosomal: p)", f"{n}, {s_:.0f}, {q:.1e}", "panel A")

# ---------------------------------------------------------------- ribosomal proteins
isr = f3.gl.astype(str).str.match(r"^(rpl|rps|rpm)[a-z]$")
v = pd.to_numeric(f3.WT[isr], errors="coerce").dropna()
row("ribosome", "ribosomal proteins: n, median half-life in wild type (h)", f"{len(v)}, {v.median():.2f}", "5.9 h")

# ---------------------------------------------------------------- Supplementary Fig. S3B and S3C
fig, (a1, a2) = plt.subplots(1, 2); pij = pd.concat([panels_protease_knockouts.draw_knockout_runs(a1), panels_protease_knockouts.draw_survey_classes(a2)], ignore_index=True); plt.close(fig)
pi = pij[(pij.panel == "S3B") & (pij.strain == "TKO")]
for name, txt in (("YeaG, p < .05/.10", "0.81 and 0.49"), ("neither", "0.79 and 0.58"), ("canonical, p < .05/.10", "0.25 and 0.13")):
    d = pi[pi["set"] == name].sort_values("replicate")
    row("Supplementary Fig. S3B", f"{name.split(',')[0]}: median rate in dclpP dlon dhslV / wild type, run 1 and run 2 (proteins)",
        f"{d['median'].iloc[0]:.2f} and {d['median'].iloc[1]:.2f} ({int(d.n.iloc[0])}, {int(d.n.iloc[1])})", txt)
for _, r in pij[pij.panel == "S3C"].iterrows():
    row("Supplementary Fig. S3C", f"{r['set']}: proteins, median fraction of active degradation removed by dyeaG", f"{int(r.n)}, {r['median']:.2f}",
        {"Actively degrading in Tripple KO": "0.95", "Redundant": "0.56"}.get(r["set"], "none"))

# ---------------------------------------------------------------- Discussion: carbon-, phosphate- and nitrogen-limited chemostats (Gupta et al. 2024)
s1 = pd.read_excel(paths.external("gupta2024", "MOESM4.xlsx"), sheet_name="TableS1", header=4)
num = lambda s: pd.to_numeric(pd.Series(s).astype(str).str.replace("*", "", regex=False).str.strip(), errors="coerce")
s1 = s1.assign(gl=s1[s1.columns[2]].astype(str).str.lower().str.strip())
t1 = tiers[~tiers.index.duplicated()]
s1["cls"] = np.where(s1.gl.map(t1.tier_pooled) == "strict", "YeaG-pathway substrates",
                     np.where(s1.gl.map(t1.tier_canon) == "strict", "canonical substrates", "other"))
for cond, txt in (("C-lim6", "5.6 h against 5.7 h"), ("P-lim6", "5.7 h against 5.7 h"), ("N-lim6", "4.3 h against 5.1 h")):
    m_ = pd.concat([num(s1[f"{cond}_1"]), num(s1[f"{cond}_2"])], axis=1).mean(axis=1, skipna=True)
    ys, os_ = m_[s1.cls == "YeaG-pathway substrates"].dropna(), m_[s1.cls == "other"].dropna()
    row("limitation", f"{cond}: median half-life (h) of YeaG-pathway substrates against other proteins (n)",
        f"{ys.median():.3f} against {os_.median():.3f} ({len(ys)}, {len(os_)})", txt)

out = pd.DataFrame(ROWS)
out.to_csv(paths.statistic("chemostat_turnover_statistics.tsv"), sep="\t", index=False)
print("\nwrote", paths.statistic("chemostat_turnover_statistics.tsv"), f"({len(out)} rows)")
