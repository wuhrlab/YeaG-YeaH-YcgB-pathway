"""Substrate-set scores per run of the label-free knockout set, compared strain against the wild type of the same condition
(nitrogen starvation, carbon starvation) at the RUN level (n=3 vs 3, Welch t), so correlation between genes in a set cannot
inflate significance.
Per run: score = median over set of (log2 x - protein's wild-type mean of that condition) - same median over all proteins.
Sets: YeaG-pathway substrates (tier_pooled strict; loose = criteria passed only with both p-values doubled) and
canonical-protease substrates (tier_canon strict) of fig5_sets.tsv. Proteins need >=2 wild-type values in that condition.
Reads   data/processed/knockout_dia/design.tsv, genes_maxlfq_unique_log2.csv; output/intermediate/fig5_sets.tsv
Writes  output/statistics/gene_set_scores.csv and prints the shifts (the text quotes dyeaG under carbon and nitrogen starvation)
Usage:  python -I -B code/statistics_in_text/knockout_set_scores_by_condition.py
"""
import pandas as pd, numpy as np
from scipy import stats
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
d=pd.read_csv(paths.data("knockout_dia","design.tsv"),sep="\t"); m=pd.read_csv(paths.data("knockout_dia","genes_maxlfq_unique_log2.csv"),index_col=0)
low={g.lower():g for g in m.index}
f5=pd.read_csv(paths.need(paths.intermediate("fig5_sets.tsv")),sep="\t"); f5["gene"]=f5.gl.map(low)
sets={"YeaG_substr_strict":set(f5[f5.tier_pooled=="strict"].gl),"YeaG_substr_loose":set(f5[f5.tier_pooled=="loose"].gl),
      "canon_substr_strict":set(f5[f5.tier_canon=="strict"].gl)}
sets={k:{low.get(g.lower()) for g in v}-{None} for k,v in sets.items()}
rows=[]
for cond in "NC":
    dc=d[d.condition==cond]; wt=dc[dc.strain=="WT"].run
    X=m[dc.run]; X=X[X[wt].notna().sum(1)>=2]; Y=X.sub(X[wt].mean(1),axis=0)
    allmed=Y.median()
    for k,S in sets.items():
        S=[g for g in S if g in Y.index]
        score=Y.loc[S].median()-allmed
        for grp in dict.fromkeys(dc.group):
            if grp.startswith("WT"): continue
            a=score[dc[dc.group==grp].run]; b=score[wt]
            t,p=stats.ttest_ind(a,b,equal_var=False)
            rows.append(dict(cond=cond,set=k,n_genes=len(S),group=grp,delta=a.mean()-b.mean(),
                             per_run=", ".join(f"{v:+.2f}" for v in a), p=p))
    # condition effect in WT relative to N
r=pd.DataFrame(rows); r.to_csv(paths.statistic("gene_set_scores.csv"),index=False)
pv=r.pivot_table(index=["set","n_genes"],columns="group",values="delta",aggfunc="first")
pp=r.pivot_table(index=["set","n_genes"],columns="group",values="p",aggfunc="first")
cols=["dyeaG_N","dyeaH_N","dycgB_N","K116A_N","K426A_N","dyeaG_C"]
pv=pv[cols]; pp=pp[cols]
fmt=pv.round(2).astype(str)+pp.map(lambda p:"**" if p<0.01 else ("*" if p<0.05 else ""))
pd.set_option("display.width",250); print("log2 set shift vs same-condition WT (run-level Welch: * p<0.05, ** p<0.01; n=3 v 3)"); print(fmt.to_string())
