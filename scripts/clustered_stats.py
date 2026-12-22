"""Gene- and species-clustered sensitivity analyses for the ResFungi/FungAMR benchmark.
Reads the repo's Table S1 (261 scored gene-drug rows). Does NOT change the headline (row-level) numbers;
it adds clustered CIs and cluster-aware tests as supplementary checks.
Usage: python clustered_stats.py <S1 csv> <output dir>"""
import sys, numpy as np, pandas as pd
from scipy.stats import chi2_contingency
S1, OUT = sys.argv[1], sys.argv[2]
D = pd.read_csv(S1)
D['gene'] = D.species + '|' + D.gene_id
METRICS = {'strict': 'tier_strict', 'copy-aware': 'tier_copyaware'}
B = 10000
rng = np.random.default_rng(20261219)

def boot_ci(df, ycol, cluster='gene', B=B):
    """Cluster bootstrap of row-level precision: resample whole clusters with replacement."""
    g = df.groupby(cluster)[ycol].agg(['sum', 'size']).values
    n = len(g); idx = rng.integers(0, n, size=(B, n))
    k = g[idx, 0].sum(1); m = g[idx, 1].sum(1)
    p = k / m
    return np.percentile(p, [2.5, 97.5])

rows = []
for mname, col in METRICS.items():
    D['y'] = (D[col] != 'none').astype(int)
    groups = [('overall', 'ALL', D)] + [('drug', d, x) for d, x in D.groupby('drug')] + [('order', o, x) for o, x in D.groupby('order')]
    for grp, name, x in groups:
        k, n = int(x.y.sum()), len(x)
        gcl = x.gene.nunique(); lo, hi = boot_ci(x, 'y', 'gene')
        slo, shi = boot_ci(x, 'y', 'species') if x.species.nunique() > 1 else (np.nan, np.nan)
        # gene-level precision: gene supported if any of its rows supported
        gl = x.groupby('gene').y.max()
        rows.append(dict(metric=mname, grouping=grp, group=name, rows=n, genes=gcl, species=x.species.nunique(),
                         supported_rows=k, row_precision=round(k / n, 3),
                         gene_boot_ci_low=round(lo, 3), gene_boot_ci_high=round(hi, 3),
                         species_boot_ci_low=round(slo, 3) if slo == slo else np.nan,
                         species_boot_ci_high=round(shi, 3) if shi == shi else np.nan,
                         gene_level_precision=round(gl.mean(), 3)))
C = pd.DataFrame(rows); C.to_csv(f'{OUT}/S_clustered_precision_CIs.csv', index=False)

def chi_np(order_codes, y, k):
    """Pearson chi-square (no correction) of an order x supported table, numpy only."""
    obs = np.bincount(order_codes * 2 + y, minlength=k * 2).reshape(k, 2).astype(float)
    rs, cs = obs.sum(1, keepdims=True), obs.sum(0, keepdims=True)
    keep = rs[:, 0] > 0
    exp = rs * cs / obs.sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        term = np.where(exp > 0, (obs - exp) ** 2 / exp, 0.0)
    return term[keep].sum()

def species_perm(df, stratify, B=B):
    """Permute order labels across SPECIES (rows travel with their species), keeping the number of species per order."""
    sp = df[['species', 'order']].drop_duplicates().reset_index(drop=True)
    orders = sorted(sp.order.unique()); k = len(orders)
    ocode = {o: i for i, o in enumerate(orders)}
    sp_idx = df.species.map({s: i for i, s in enumerate(sp.species)}).values
    base = sp.order.map(ocode).values
    y = df.y.values; drugs = df.drug.values
    masks = [drugs == d for d in np.unique(drugs)] if stratify else [np.ones(len(df), bool)]
    def stat(lab):
        oc = lab[sp_idx]
        return sum(chi_np(oc[m], y[m], k) for m in masks)
    obs = stat(base); cnt = 0
    for _ in range(B):
        cnt += stat(rng.permutation(base)) >= obs - 1e-9
    return obs, (cnt + 1) / (B + 1)

tests = []
for mname, col in METRICS.items():
    D['y'] = (D[col] != 'none').astype(int)
    for label, df, strat in [('order (rows, chi-square statistic)', D, False),
                             ('order | drug (sum of within-drug chi-squares)', D, True),
                             ('order, excluding azoles profile', D[D.drug != 'azoles'], False)]:
        obs, p = species_perm(df, strat)
        tests.append(dict(metric=mname, test=label + ' - species-level permutation', statistic=round(obs, 2), p=round(p, 4)))
    G = D.groupby('gene').agg(order=('order', 'first'), y=('y', 'max')).reset_index()
    c2 = chi2_contingency(pd.crosstab(G.order, G.y), correction=False)
    tests.append(dict(metric=mname, test='order, gene level (one row per gene), ordinary chi-square', statistic=round(c2[0], 2), p=round(c2[1], 5)))
    a = D[D.drug == 'azoles']; r = D[D.drug != 'azoles']
    gg = D.groupby(['gene', D.drug == 'azoles']).y.agg(['sum', 'size']).unstack(fill_value=0)
    ka = gg[('sum', True)].values; na = gg[('size', True)].values
    kr = gg[('sum', False)].values; nr = gg[('size', False)].values
    idx = rng.integers(0, len(gg), size=(B, len(gg)))
    diff = (ka[idx].sum(1) / na[idx].sum(1)) - (kr[idx].sum(1) / nr[idx].sum(1))
    lo, hi = np.percentile(diff, [2.5, 97.5])
    tests.append(dict(metric=mname, test='precision difference, azoles profile minus other profiles - gene-cluster bootstrap',
                      statistic=round(a.y.mean() - r.y.mean(), 3), p=f'95% CI {lo:.3f} to {hi:.3f}'))
T = pd.DataFrame(tests); T.to_csv(f'{OUT}/S_clustered_tests.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30); pd.set_option('display.max_colwidth', 90)
print(C.to_string(index=False)); print(); print(T.to_string(index=False))
