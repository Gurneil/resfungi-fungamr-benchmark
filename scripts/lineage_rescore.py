"""Lineage-aware rescoring (gap 5).
Cyp51 rows: evidence restricted to FungAMR entries named for the same lineage (Cyp51A / Cyp51B);
single-copy yeast/basidiomycete Erg11 keep family-level Cyp51 evidence; the unresolved Cyp51C-like
clade (FGSG_11024 + two Chaetothyriales copies) is scored both ways.
FKS rows: FKS1/2-lineage genes keep Fks evidence; Candida GSL-type paralogs stay unsupported;
CIHG_05826 is a split fragment of CIHG_05825 (adjacent loci, complementary halves) and inherits its status.
"""
import os
import pandas as pd, numpy as np
W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
D = pd.read_csv(f'{W}/run/rows_scored_final.csv'); D = D[D.in_table1].copy()
L = pd.read_csv(f'{W}/run/paralog_lineages.csv')
f = pd.read_csv(f'{W}/fungamr_repo/FungAMR_070425.tsv', sep='\t', low_memory=False)
f = f[f['confidence score'] > 0]
EXACT = {'fluconazole': 'Fluconazole', 'itraconazole': 'Itraconazole', 'voriconazole': 'Voriconazole'}

def named_best(gene, drug):
    x = f[(f['gene or protein name'] == gene) & (f.drug == EXACT[drug])]
    return x['confidence score'].min() if len(x) else np.nan

def tier(s):
    return 'none' if pd.isna(s) else ('high' if s <= 2 else 'medium' if s <= 6 else 'low')

D = D.merge(L[['species', 'gene_id', 'lineage', 'clade_bootstrap']], on=['species', 'gene_id'], how='left')
D['lin_score'] = D['ortho_exact']; D['lin_score_Clike'] = D['ortho_exact']
cyp = (D.family == 'Cyp51') & D.drug.isin(EXACT)
for i, r in D[cyp].iterrows():
    if r.lineage == 'Cyp51A':
        s = named_best('Cyp51A', r.drug); D.at[i, 'lin_score'] = s; D.at[i, 'lin_score_Clike'] = s
    elif r.lineage == 'Cyp51B':
        s = named_best('Cyp51B', r.drug); D.at[i, 'lin_score'] = s; D.at[i, 'lin_score_Clike'] = s
    elif r.lineage == 'unassigned':  # Cyp51C-like
        D.at[i, 'lin_score'] = np.nan
        D.at[i, 'lin_score_Clike'] = named_best('Cyp51C', r.drug)
        D.at[i, 'lineage'] = 'Cyp51C-like (unresolved)'
    # Erg11 single copy: keep family-level score
frag = (D.species == 'Coccidioides immitis H538.4') & (D.gene_id == 'CIHG_05826')
for i, r in D[frag].iterrows():
    mate = D[(D.species == r.species) & (D.gene_id == 'CIHG_05825') & (D.drug == r.drug)]
    D.at[i, 'lin_score'] = mate.ortho_exact.iloc[0] if len(mate) else np.nan
    D.at[i, 'lin_score_Clike'] = D.at[i, 'lin_score']
D['lin_tier'] = D.lin_score.map(tier); D['lin_tier_Clike'] = D.lin_score_Clike.map(tier)
D.to_csv(f'{W}/run/rows_scored_lineage.csv', index=False)

if __name__ == '__main__':
    pd.set_option('display.width', 220)
    for c in ['ortho_exact_tier', 'lin_tier', 'lin_tier_Clike']:
        print(c, D[c].value_counts().reindex(['high', 'medium', 'low', 'none']).to_dict(),
              'precision', round((D[c] != 'none').mean(), 3), int((D[c] != 'none').sum()))
    print(D.groupby('drug').apply(lambda x: pd.Series({c: round((x[c] != 'none').mean(), 3) for c in
          ['ortho_exact_tier', 'lin_tier', 'lin_tier_Clike']}), include_groups=False))
    ch = D[(D.ortho_exact_tier != D.lin_tier)]
    print(ch[['species', 'gene_id', 'drug', 'lineage', 'ortho_exact_tier', 'lin_tier', 'lin_tier_Clike']].to_string(index=False))
