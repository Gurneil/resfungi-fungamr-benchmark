"""Significance tests for Step 3 and gene-level overlap with ChroQueTas for Step 4."""
import os
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
rng = np.random.default_rng(1)
D = pd.read_csv(f'{W}/run/rows_scored.csv'); D = D[D.in_table1]
D['match'] = D.ortho_exact_tier != 'none'

def chi2(df, by):
    t = pd.crosstab(df[by], df.match)
    return chi2_contingency(t)[0], chi2_contingency(t)[1]

res = {}
res['drug_chi2'], res['drug_p'] = chi2(D, 'drug')
res['order_chi2'], res['order_p'] = chi2(D, 'order')
# order effect controlling for drug: permute match labels within each drug stratum
obs = res['order_chi2']; null = []
for _ in range(10000):
    perm = D.copy()
    perm['match'] = perm.groupby('drug').match.transform(lambda s: rng.permutation(s.values))
    null.append(chi2(perm, 'order')[0])
res['order_given_drug_perm_p'] = (np.sum(np.array(null) >= obs) + 1) / (len(null) + 1)
# same for drug controlling for order
obs = res['drug_chi2']; null = []
for _ in range(10000):
    perm = D.copy()
    perm['match'] = perm.groupby('order').match.transform(lambda s: rng.permutation(s.values))
    null.append(chi2(perm, 'drug')[0])
res['drug_given_order_perm_p'] = (np.sum(np.array(null) >= obs) + 1) / (len(null) + 1)
# order precision excluding the Azoles profile, and gene-level (unique genes)
noaz = D[D.drug != 'azoles']
res['order_noazoles_chi2'], res['order_noazoles_p'] = chi2(noaz, 'order')
by_order_noaz = noaz.groupby('order').match.agg(['sum', 'count', 'mean']).round(3)
genes = D.groupby(['species', 'order', 'gene_id']).match.max().reset_index()
by_order_genes = genes.groupby('order').match.agg(['sum', 'count', 'mean']).round(3)

# ---- ChroQueTas gene-level overlap (8 species it supports)
S = pd.read_csv(f'{W}/run/chroquetas_py_summary.csv')
cq = S.dropna(subset=['located']).assign(locus=lambda x: x.located.str.split(';')).explode('locus')
acc2sp = {'GCF_000182965.3': 'Candida albicans SC5314', 'GCA_002759435.2': 'Candida auris B8441',
          'GCF_000149245.1': 'Cryptococcus neoformans H99', 'GCF_000002655.1': 'Aspergillus fumigatus AF293',
          'GCF_000149615.1': 'Aspergillus terreus NIH2624', 'GCF_000150115.1': 'Histoplasma capsulatum G186AR',
          'GCF_000151425.1': 'Trichophyton rubrum CBS 118892', 'GCF_000240135.3': 'Fusarium graminearum PH-1'}
cq['species'] = cq.accession.map(acc2sp)
rf = D[D.species.isin(acc2sp.values())].drop_duplicates(['species', 'gene_id'])
cqset = set(zip(cq.species, cq.locus)); rfset = set(zip(rf.species, rf.gene_id))
both = cqset & rfset
ov = pd.DataFrame([dict(species=s,
                        resfungi_genes=sum(1 for x in rfset if x[0] == s),
                        chroquetas_genes=sum(1 for x in cqset if x[0] == s),
                        shared=sum(1 for x in both if x[0] == s)) for s in acc2sp.values()])
shared_names = cq[[ (a, b) in both for a, b in zip(cq.species, cq.locus)]][['species', 'gene', 'locus']]
# ResFungi genes that are FungAMR-supported (RBH, exact drug) in these species vs ChroQueTas coverage of them
rf_sup = D[D.species.isin(acc2sp.values()) & D.match].drop_duplicates(['species', 'gene_id'])
sup_cov = sum((s, g) in cqset for s, g in zip(rf_sup.species, rf_sup.gene_id))

if __name__ == '__main__':
    pd.set_option('display.width', 200)
    for k, v in res.items(): print(f'{k}: {v:.4g}')
    print('\norder precision, excluding Azoles profile\n', by_order_noaz)
    print('\norder precision, unique genes\n', by_order_genes)
    print('\nChroQueTas overlap\n', ov.to_string(index=False), '\n', ov[['resfungi_genes', 'chroquetas_genes', 'shared']].sum().to_dict())
    print(shared_names.to_string(index=False))
    print(f'FungAMR-supported ResFungi genes in these 8 species: {len(rf_sup)}; also screened by ChroQueTas: {sup_cov}')
    ov.to_csv(f'{W}/run/chroquetas_overlap.csv', index=False)
    pd.Series(res).to_csv(f'{W}/run/stats_tests.csv')
