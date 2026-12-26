"""Rebuild rows_scored_final.csv: independent recomputation of strict support (check) + Cyp51-paralog variant."""
import os
import numpy as np, pandas as pd
W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
D = pd.read_csv(f'{W}/run/rows_scored.csv'); D = D[D.in_table1].copy()
f = pd.read_csv(f'{W}/fungamr_repo/FungAMR_070425.tsv', sep='\t', low_memory=False)
dc = pd.read_csv(f'{W}/fungamr_repo/drugs_class.csv', sep=';'); f = f.merge(dc[['drug', 'class']], on='drug', how='left')
f = f[(f['confidence score'] > 0) & ~f.ortho_homolog.astype(str).str.contains(',')]
def dm(dr):
    if dr == 'azoles': return f['class'] == 'Clinical azoles'
    if dr == 'flucytosine': return f.drug == '5-fluorocytosine'
    return f.drug.str.lower() == dr
def indep(r):
    if not (isinstance(r.family, str) and r.rbh): return np.nan
    x = f[(f.ortho_homolog == r.family) & dm(r.drug)]
    return x['confidence score'].min() if len(x) else np.nan
D['indep'] = D.apply(indep, axis=1)
agree = (D.indep.isna() & D.ortho_exact.isna()) | (D.indep == D.ortho_exact)
print('independent recomputation agrees on', int(agree.sum()), 'of', len(D))
cyp = (D.family == 'Cyp51') & (~D.rbh) & D.drug.isin(['fluconazole', 'itraconazole', 'voriconazole'])
D['co'] = D.ortho_exact.notna() | cyp
D.to_csv(f'{W}/run/rows_scored_final.csv', index=False)
