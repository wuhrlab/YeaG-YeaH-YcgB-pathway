"""Levels of YeaG, YeaH and YcgB in each strain of the label-free knockout set, per run, relative to the wild-type mean of the
same condition (Supplementary Fig. S2D reads the table written here).

Genes.MaxLFQ.Unique (DIA-NN) with the sample labels of design.tsv. A protein is called ABSENT in a run with <= 4 precursors
of it (the deletion runs show 0 to 4 noise precursors).
Reads   data/processed/knockout_dia/design.tsv, genes_maxlfq_unique_log2.csv, precursors_q01.parquet
Writes  output/intermediate/module_levels_per_run.csv
Usage:  python -I -B code/supplementary_figures/knockout_module_levels.py
"""
import pandas as pd, numpy as np
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths
d=pd.read_csv(paths.data("knockout_dia","design.tsv"),sep="\t"); m=pd.read_csv(paths.data("knockout_dia","genes_maxlfq_unique_log2.csv"),index_col=0)
r=pd.read_parquet(paths.data("knockout_dia","precursors_q01.parquet"))
npre=r[r.Genes.isin(["yeaG","yeaH","ycgB"])].groupby(["Genes","Run"])["Precursor.Id"].nunique().unstack().reindex(columns=d.run).fillna(0)
rows=[]
for _,x in d.iterrows():
    wt=d[(d.strain=="WT")&(d.condition==x.condition)].run
    for gname in ["yeaG","yeaH","ycgB"]:
        n=int(npre.loc[gname,x.run]); v=m.loc[gname,x.run]-m.loc[gname,wt].mean()
        rows.append(dict(run=x.run,group=x.group,rep=x.rep,gene=gname,n_prec=n,
                         log2_vs_WT=np.nan if n<=4 else round(v,2)))
t=pd.DataFrame(rows); t.to_csv(paths.intermediate("module_levels_per_run.csv"),index=False)
order=["WT_N","dyeaG_N","dyeaH_N","dycgB_N","K116A_N","K426A_N","WT_C","dyeaG_C"]
def summ(s):
    v=s.dropna()
    if len(v)==0: return "ABSENT"
    return f"{v.mean():+.2f} [{', '.join(f'{a:+.2f}' for a in s.fillna(np.nan))}] ({2**v.mean():.2f}x)"
p=t.pivot_table(index="group",columns="gene",values="log2_vs_WT",aggfunc=lambda s: summ(s)).reindex(order)[["yeaG","yeaH","ycgB"]]
p=t.groupby(["group","gene"]).log2_vs_WT.apply(summ).unstack().reindex(order)[["yeaG","yeaH","ycgB"]]
pd.set_option("display.width",250); pd.set_option("display.max_colwidth",60); print(p.to_string())
# absolute: WT across conditions
wt=d[d.strain=="WT"]; 
for gname in ["yeaG","yeaH","ycgB"]:
    a={c: m.loc[gname, wt[wt.condition==c].run].mean() for c in "NC"}
    print(gname, "C vs N %+.2f (log2)"%(a["C"]-a["N"]))
