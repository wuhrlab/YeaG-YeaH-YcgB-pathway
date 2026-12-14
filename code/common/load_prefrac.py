"""Loader for the prefractionated TMTpro 18-plex N-starvation time course (R1/R2/R3).

Raw S/N in, summed to protein. Deliberately does NOT column-normalise on load, so the
normalisation is a separate, visible step of the scripts that use this loader.

Reads the three peptide-level tables of data/processed/timecourse_tmt/ (one per replicate; the
columns Gene Symbol, Parsimony, Sum Sn and the 18 reporter-ion S/N columns of the search export).
The 18 channels are the 18 timepoints, in the order of TIMES.
Onset of N starvation = 6.25 h = channel 8 (128n), 1-indexed.
"""
import pandas as pd, numpy as np, glob, os, sys, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paths

CH=['126','127n','127c','128n','128c','129n','129c','130n','130c','131n','131c','132n','132c',
    '133n','133c','134n','134c','135n']
S=[f'{c} Sn' for c in CH]
TIMES=[3.0,4.0,5.0,5.25,5.5,5.75,6.0,6.25,6.5,6.75,7.0,7.5,8.25,9.5,11.0,15.0,18.0,24.0]
ONSET=6.25
ONSET_IDX=TIMES.index(ONSET)          # 7 (0-indexed) -> channel 8
DATA=paths.data('timecourse_tmt')

def load_rep(f, min_sn=100):
    """Return per-protein summed raw S/N, index=Gene Symbol, columns=18 channels."""
    use=['Gene Symbol','Parsimony','Sum Sn']+S
    d=pd.read_csv(f,usecols=lambda c:c in use,low_memory=False)
    d=d[d['Sum Sn']>=min_sn]
    # Parsimony blank for 96% of R1 rows (a difference of the search export, not a data difference).
    if d.Parsimony.notna().mean()>0.5:
        d=d[d.Parsimony=='U']
    else:
        d=d[d.Parsimony.isna()|(d.Parsimony=='U')]
    p=d.groupby('Gene Symbol')[S].sum()
    return p[(p>0).all(1)]

def load_all(min_sn=100):
    reps={}
    for f in sorted(glob.glob(os.path.join(DATA,'timecourse_search*_R*.csv.gz'))):
        r='R'+os.path.basename(f).split('_R')[1][0]
        reps[r]=load_rep(f,min_sn)
    return reps

def relative(p):
    """log2 abundance relative to each protein's own mean across channels (shape only)."""
    return np.log2(p.div(p.mean(1),axis=0))

def column_factors(p, anchor_genes=None):
    """log2 factor per channel. anchor_genes=None -> global median anchor."""
    L=relative(p)
    if anchor_genes is None:
        return L.median(0)
    g=[x for x in anchor_genes if x in L.index]
    return L.loc[g].median(0), len(g)
