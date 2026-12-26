"""Sensitivity analysis: unit of analysis = unique gene (species x gene_id) instead of gene-drug row.
A gene is 'supported' if any of its rows is supported; its tier is its best tier across rows."""
import os
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, norm
W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
D = pd.read_csv(f'{W}/run/rows_scored_lineage.csv')
def wilson(k, n, z=norm.ppf(0.975)):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)
RANK = {'high': 3, 'medium': 2, 'low': 1, 'none': 0}; INV = {v: k for k, v in RANK.items()}
out = []
for name, col in [('strict', 'ortho_exact_tier'), ('copy-aware', 'lin_tier')]:
    G = D.assign(r=D[col].map(RANK)).groupby(['species', 'gene_id']).agg(order=('order', 'first'), r=('r', 'max'), n_rows=('drug', 'size')).reset_index()
    G['tier'] = G.r.map(INV); G['sup'] = G.r > 0
    for grp, sub in [('ALL', G)] + list(G.groupby('order')):
        k, n = int(sub.sup.sum()), len(sub); lo, hi = wilson(k, n)
        t = sub.tier.value_counts()
        out.append(dict(metric=name, group=grp, genes=n, supported=k, precision=round(k / n, 3), ci_low=round(lo, 3), ci_high=round(hi, 3),
                        **{c: int(t.get(c, 0)) for c in ['high', 'medium', 'low', 'none']}))
    p = chi2_contingency(pd.crosstab(G.order, G.sup))[1]
    out.append(dict(metric=name, group='chi-square p, order (gene level)', genes=len(G), precision=round(p, 5)))
O = pd.DataFrame(out); O.to_csv(f'{W}/run/gene_level_precision.csv', index=False)
pd.set_option('display.width', 200); print(O.to_string(index=False))
print('rows per gene: mean', round(D.groupby(['species', 'gene_id']).size().mean(), 2), 'max', D.groupby(['species', 'gene_id']).size().max())
