"""Proteome of the sdsR deletion (McQuail et al. 2024, 24 h of nitrogen starvation) scored against the substrate classes of
Figure 5: class test, continuous dose-response, mRNA control and replicate-level set scores; draws Supplementary Fig. S4.

Reads   data/external/mcquail2024/Supplementary Data 4.xlsx (sheet Limma_results_V1; protein, sdsR deletion / wild type)
        data/external/mcquail2024/Supplementary Data 5.xlsx (sheet DESeq2; mRNA of the same strains)
        data/external/mcquail2024/P2514_fractionated_protein.tsv and metadata.csv (PRIDE PXD045656; TMT channels)
        data/external/manzanarez2026/sd03.xlsx (sheet "Group B, protein mass fraction"; abundance proxy and the yeaG
        dependence in the carbon run-out, columns carbon_runout_dep_24h and ab_log10 of the table written here)
        output/intermediate/fig5_sets.tsv (substrate classes; code/figure5)
Writes  output/intermediate/sdsR_limma_with_fig5_sets.tsv (read by Figure 6 and by the statistics scripts)
        output/intermediate/dose_response.tsv (medians of the eight bins)
        output/statistics/sdsr_substrate_test.log (the printed summary)
        output/figures/Figure_S4.png / .pdf
The substrate classes are used without the three module proteins and without the proteins that are substrates of both
pathways; "YeaG loose" are proteins that pass the YeaG-pathway criteria only with both p-values doubled.
Usage:  python -I -B code/supplementary_figures/sdsr_substrate_test_and_figure_S4.py
"""
import os, sys
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
class _Tee:                                                    # printed summary -> terminal and the log in OUT
    def __init__(s,*f): s.f=f
    def write(s,x): [g.write(x) for g in s.f]
    def flush(s): [g.flush() for g in s.f]
_log=open(paths.statistic("sdsr_substrate_test.log"),"w"); sys.stdout=_Tee(sys.__stdout__,_log)
L=pd.read_excel(paths.external("mcquail2024","Supplementary Data 4.xlsx"),"Limma_results_V1"); L["gl"]=L.Gene.astype(str).str.lower(); L=L.drop_duplicates("gl").set_index("gl")
R=pd.read_excel(paths.external("mcquail2024","Supplementary Data 5.xlsx"),"DESeq2"); R["gl"]=R.Gene.astype(str).str.lower(); R=R.drop_duplicates("gl").set_index("gl")
f5=pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")),sep="\t").drop_duplicates("gl").set_index("gl"); MOD={"yeag","yeah","ycgb"}
yeaG=set(f5.index[f5.tier_pooled=="strict"])-MOD; canon=set(f5.index[f5.tier_canon=="strict"])-MOD; both=yeaG&canon; yeaG-=both; canon-=both
loose=set(f5.index[f5.tier_pooled=="loose"])-MOD-canon
L["set"]=["YeaG strict" if g in yeaG else "YeaG loose" if g in loose else "canonical strict" if g in canon else "both" if g in both else "other" for g in L.index]
L["mrna"]=R.log2FoldChange.reindex(L.index)
# continuous YeaG dependence from the chemostats: f_yeaG = fraction of the WT degradation rate lost in dyeaG (column f_yeaG of fig5_sets.tsv)
L["f_yeaG"]=f5.f_yeaG.reindex(L.index); L["dep_log2"]=np.log2(f5.t_L_dyeaG/f5.t_L_WT).reindex(L.index)
L["f_canon"]=f5.f_canon.reindex(L.index)
# dyeaG dependence in the carbon run-out of Manzanarez et al. 2026 (24 h): log2(dyeaG/B13) - log2(WT/B3-5)
B=pd.read_excel(paths.external("manzanarez2026","sd03.xlsx"),"Group B, protein mass fraction"); B["gl"]=B.gene.str.lower(); B=B.set_index("gl")
ok=(B[["B3","B4","B5","B9","B13","B16"]]>0).all(1); ro=B[ok]
L["carbon_runout_dep_24h"]=(np.log2(ro.B16/ro.B13)-np.log2(ro.B9/ro[["B3","B4","B5"]].mean(1))).reindex(L.index)
L["ab_log10"]=np.log10(B[["B3","B4","B5"]].mean(1).replace(0,np.nan)).reindex(L.index)
print("=== class medians, dsdsR/WT log2 (Limma) ==="); print(L.groupby("set").logFC.agg(["count","median"]).round(3).to_string())
o=L[L.set=="other"].logFC
for s in ["YeaG strict","YeaG loose","canonical strict"]:
    x=L[L.set==s].logFC; print(f"  {s} vs other MWU p={stats.mannwhitneyu(x,o)[1]:.1e}; frac<0 {(x<0).mean():.2f}")
# abundance-matched null
rng=np.random.default_rng(0)
for s in ["YeaG strict","canonical strict"]:
    x=L[(L.set==s)&L.ab_log10.notna()]; pool=L[(L.set=="other")&L.ab_log10.notna()]
    bins=np.quantile(x.ab_log10,np.linspace(0,1,9)); xb=np.digitize(x.ab_log10,bins[1:-1]); pb=np.digitize(pool.ab_log10,bins[1:-1])
    dr=[pool.loc[np.concatenate([rng.choice(pool.index[pb==b],size=(xb==b).sum(),replace=True) for b in range(8) if (xb==b).sum() and (pb==b).sum()])].logFC.median() for _ in range(2000)]
    print(f"  {s}: median {x.logFC.median():+.3f} vs abundance-matched null {np.median(dr):+.3f} [{np.percentile(dr,2.5):+.3f},{np.percentile(dr,97.5):+.3f}], P(null<=obs)={np.mean(np.array(dr)<=x.logFC.median()):.4f}")
print("\n=== continuous: dsdsR change vs YeaG dependence (all proteins with chemostat half-lives) ===")
for col,lab in [("f_yeaG","f_yeaG (fraction of WT degradation lost in dyeaG, chemostat)"),("dep_log2","log2 t1/2(dyeaG)/t1/2(WT), chemostat"),("carbon_runout_dep_24h","carbon run-out 24 h dyeaG-dependence (Manzanarez et al. 2026)"),("f_canon","f_canon (fraction lost in triple KO, Gupta)")]:
    d=L[[col,"logFC"]].dropna(); r,p=stats.spearmanr(d[col],d.logFC); print(f"  {lab}: Spearman rho={r:+.3f}, p={p:.1e}, n={len(d)}")
d=L[["dep_log2","logFC","mrna","carbon_runout_dep_24h"]].dropna(subset=["dep_log2","logFC"]); d["bin"]=pd.qcut(d.dep_log2,8,duplicates="drop")
tab=d.groupby("bin",observed=True).agg(n=("logFC","size"),dep_log2_med=("dep_log2","median"),dsdsR_med=("logFC","median"),dsdsR_mean=("logFC","mean"),mrna_med=("mrna","median"),carbon_runout_dep_med=("carbon_runout_dep_24h","median")).round(3)
print("\n  dsdsR change by octile of chemostat YeaG dependence log2 t1/2(dyeaG)/t1/2(WT):"); print(tab.to_string()); tab.to_csv(paths.intermediate("dose_response.tsv"),sep="\t")
dd=L[["dep_log2","f_canon","logFC"]].dropna(); dd["canon_log2"]=np.log2(f5.t_G_TKO/f5.t_G_WT).reindex(dd.index); dd=dd.dropna()
r1=stats.spearmanr(dd.dep_log2,dd.logFC)[0]; r2=stats.spearmanr(dd.canon_log2,dd.logFC)[0]
print(f"  same proteins (n={len(dd)}): rho vs YeaG dependence {r1:+.3f}, rho vs canonical dependence log2 t1/2(TKO)/t1/2(WT) {r2:+.3f}")
# partial: dependence on YeaG vs on canonical (both continuous) -> which predicts the dsdsR drop?

# mRNA control
x=L[(L.set=="YeaG strict")].dropna(subset=["mrna"]); of=L[(L.set=="other")].dropna(subset=["mrna"])
print(f"\n=== mRNA control: YeaG strict mRNA median {x.mrna.median():+.3f}, protein-mRNA {(x.logFC-x.mrna).median():+.3f} (n={len(x)}); other mRNA {of.mrna.median():+.3f}, protein-mRNA {(of.logFC-of.mrna).median():+.3f}")
L.to_csv(paths.intermediate("sdsR_limma_with_fig5_sets.tsv"),sep="\t")
# replicate level from PRIDE
P=pd.read_csv(paths.external("mcquail2024","P2514_fractionated_protein.tsv"),sep="\t"); M=pd.read_csv(paths.external("mcquail2024","metadata.csv"),sep=";")
P=P[P.Gene.notna()]; P["gl"]=P.Gene.str.lower(); P=P.drop_duplicates("gl").set_index("gl")
X=np.log2(P[M["col.name"]].replace(0,np.nan).astype(float).dropna()); X=X-X.median(); wt=M[M.condition=="WT"]["col.name"].tolist(); Yr=X.sub(X[wt].mean(1),axis=0)
oth=[g for g in Yr.index if g not in yeaG|canon|both|MOD]; rep={}
for cond in ["sdsR","oxyS","zbiJ","hfq"]:
    cols=M[M.condition==cond]["col.name"].tolist(); rep[cond]={s:(Yr.loc[[g for g in S if g in Yr.index],cols].median()-Yr.loc[oth,cols].median()).values for s,S in [("YeaG",yeaG),("canon",canon)]}
    rep[cond]["module"]=[Yr.loc[g,cols].mean() for g in ["yeag","yeah","ycgb"]]
# ---------- figure ----------
GOLD,PURPLE,GREY,INK,GRID="#eda100","#6a3d9a","#9b9a95","#0b0b0b","#d9d8d4"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7.2,"axes.linewidth":.7,"pdf.fonttype":42})
fig,axs=plt.subplots(1,2,figsize=(5.5,2.7),dpi=300); fig.subplots_adjust(left=.115,right=.99,top=.86,bottom=.24,wspace=.45)
# the class medians and the dose-response are drawn in Figure 6 (code/figure6/plot_figure6.py), not here
ax=axs[0]; d=L[["mrna","logFC","set"]].dropna()
for s,col,z in [("other",GREY,1),("canonical strict",PURPLE,2),("YeaG strict",GOLD,3)]:
    e=d[d.set==s]; ax.scatter(e.mrna,e.logFC,s=5,color=col,alpha=.55,lw=0,zorder=z,label={"other":"all other","canonical strict":"canonical","YeaG strict":"YeaG-pathway"}[s])
ax.plot([-2,2],[-2,2],color=GRID,lw=.9); ax.axhline(0,color=GRID,lw=.6); ax.axvline(0,color=GRID,lw=.6); ax.set_xlim(-2,2); ax.set_ylim(-1.5,1.5)
ax.set_xlabel(r"mRNA log$_2$ Δ$\it{sdsR}$ / WT (RNA-seq)"); ax.set_ylabel(r"protein log$_2$ Δ$\it{sdsR}$ / WT"); ax.set_title("A   Protein vs mRNA",loc="left",fontsize=7.2,fontweight="bold"); ax.legend(fontsize=5.8,frameon=False,loc="upper left")
ax=axs[1]; conds=["sdsR","oxyS","zbiJ","hfq"]; xs=np.arange(len(conds))
for j,(s,col) in enumerate([("YeaG",GOLD),("canon",PURPLE)]):
    for i,c in enumerate(conds):
        v=rep[c][s]; ax.scatter([xs[i]+(j-.5)*.3]*len(v),v,s=14,color=col,lw=0,zorder=3); ax.hlines(np.mean(v),xs[i]+(j-.5)*.3-.1,xs[i]+(j-.5)*.3+.1,color=INK,lw=1.2)
ax.axhline(0,color=GRID,lw=.9); ax.set_xticks(xs); ax.set_xticklabels([""]*len(conds)); ax.set_ylim(-.55,.35); ax.set_xlim(-.6,3.6)
# first row of the tick labels: the strain, gene name in italics, set on the baseline of that row (11.56 pt below the axis: tick 3.5 pt,
# pad 3.5 pt, ascent of a 6-pt line 4.56 pt); the letters of a name do not move the two rows below it
for x_,c in zip(xs,conds): ax.annotate(f"Δ$\\it{{{c}}}$",(x_,0),xycoords=("data","axes fraction"),xytext=(0,-11.56),textcoords="offset points",ha="center",va="baseline",fontsize=6.0)
# below the strain: the log2 change of each of the three module proteins in that mutant, one row per protein (7.5 pt apart), the
# name of the protein once, left of the first column
for k,name in enumerate(["YeaG","YeaH","YcgB"]):
    dy=-11.56-8.5-7.5*k
    ax.annotate(name,(0,0),xycoords="axes fraction",xytext=(-4,dy),textcoords="offset points",ha="right",va="baseline",fontsize=6.0,color="#4a4a48")
    for x_,c in zip(xs,conds): ax.annotate(f"{rep[c]['module'][k]:+.2f}".replace("-","−"),(x_,0),xycoords=("data","axes fraction"),xytext=(0,dy),textcoords="offset points",ha="center",va="baseline",fontsize=6.0)
ax.set_ylabel("set median − all other (log$_2$)"); ax.set_title("B   Per replicate, per mutant",loc="left",fontsize=7.2,fontweight="bold")
ax.plot([],[],color=GOLD,lw=2,label="YeaG-pathway substrates"); ax.plot([],[],color=PURPLE,lw=2,label="canonical substrates"); ax.legend(fontsize=5.8,frameon=False,loc="lower right")
fig.savefig(paths.figure("Figure_S4.pdf")); fig.savefig(paths.figure("Figure_S4.png"))
print("\nreplicate-level:",{c:{k:(np.round(v,2).tolist()) for k,v in rep[c].items()} for c in conds})
