"""Half-lives of the earlier survey (Gupta et al. 2024, Nat Commun 15:5890), nitrogen-limited chemostats at a 6 h doubling
time, per strain and replicate, with the cellular concentrations of that survey.

Reads   data/external/gupta2024/MOESM4.xlsx   Table S1  per-protein total half-lives (h), all strains
        data/external/gupta2024/MOESM9.xlsx   Table S6  per-protein cellular concentrations (M)
Writes  output/intermediate/gupta_Nlim6_halflives_by_strain_rep.csv

Both sheets carry five header rows; the real header is row 5 (header=4).
Half-lives written as "8.000*" in Table S1 are at the fitting ceiling; the '*'
is stripped and the value kept, so downstream code can decide how to treat it.

Output columns are TOTAL half-lives in hours (degradation + dilution), i.e. the
quantity the survey reports, NOT k_deg.  Convert with
    k_deg = max(0, ln2/t12 - ln2/doubling_time)      (doubling time 6 h in N-lim6)
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import paths

GUPTA = paths.external('gupta2024', 'MOESM4.xlsx')
CONC = paths.external('gupta2024', 'MOESM9.xlsx')
OUT = paths.intermediate('gupta_Nlim6_halflives_by_strain_rep.csv')

STRAINS = {'WT': 'N-lim6', 'clpP': 'clpPN-lim6', 'lon': 'lonN-lim6',
           'hslV': 'hslVN-lim6', 'TKO': 'TripleN-lim6', 'smpB': 'smpBN-lim6'}


def num(s):
    return pd.to_numeric(pd.Series(s).astype(str)
                         .str.replace('*', '', regex=False).str.strip(), errors='coerce')


df = pd.read_excel(GUPTA, sheet_name='TableS1', header=4)
df = df.rename(columns={df.columns[1]: 'pid', df.columns[2]: 'gene'})

out = pd.DataFrame({'accession': df['pid'].astype(str).str.split('|').str[1],
                    'gene': df['gene']})
for short, col in STRAINS.items():
    for rep in ('1', '2'):
        out[f'{short}_t12_rep{rep}'] = num(df[f'{col}_{rep}'])

c = pd.read_excel(CONC, sheet_name='TableS6', header=4)
c = c.rename(columns={c.columns[1]: 'pid', c.columns[3]: 'conc_M'})
c['accession'] = c['pid'].astype(str).str.split('|').str[1]
c['conc_M'] = pd.to_numeric(c['conc_M'], errors='coerce')

out = out.merge(c[['accession', 'conc_M']].drop_duplicates('accession'),
                on='accession', how='left')

# half-lives rounded to 4 decimals (differences from the full precision of the published table are <1e-4 h)
for col in out.columns:
    if col.endswith(('rep1', 'rep2')):
        out[col] = out[col].round(4)
out['conc_M'] = out['conc_M'].map(lambda v: v if pd.isna(v) else float(f'{v:.6g}'))
out.to_csv(OUT, index=False)
print(f'wrote {OUT}: {len(out)} proteins')
