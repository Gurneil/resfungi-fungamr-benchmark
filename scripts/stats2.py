"""Gap 6: Wilson 95% CIs for every precision estimate; omnibus and post-hoc tests with Holm correction.
Metrics: strict (RBH ortholog, exact drug) and lineage-aware (Cyp51A/B-specific evidence)."""
import os
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, fisher_exact, norm

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
rng = np.random.default_rng(1)
D = pd.read_csv(f'{W}/run/rows_scored_lineage.csv')
METRICS = {'strict': 'ortho_exact_tier', 'lineage': 'lin_tier'}

def wilson(k, n, z=norm.ppf(0.975)):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0, c - h), min(1, c + h))

def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0
    for rank, i in enumerate(o):
        run = max(run, (m - rank) * p[i]); adj[i] = min(1, run)
    return adj

def table(by, col):
    rows = []
    for g, x in list(D.groupby(by)) + [('ALL', D)]:
        k = int((x[col] != 'none').sum()); n = len(x); lo, hi = wilson(k, n)
        t = x[col].value_counts()
        rows.append({by: g, 'n': n, 'supported': k, 'precision': round(k / n, 3), 'ci_low': round(lo, 3), 'ci_high': round(hi, 3),
                     **{c: int(t.get(c, 0)) for c in ['high', 'medium', 'low', 'none']}})
    return pd.DataFrame(rows)

def chi(df, by, m):
    t = pd.crosstab(df[by], df[m]); return chi2_contingency(t)[0], chi2_contingency(t)[1]

def perm(df, by, strat, m, B=10000):
    obs = chi(df, by, m)[0]; cnt = 0
    for _ in range(B):
        p = df.copy(); p[m] = p.groupby(strat)[m].transform(lambda s: rng.permutation(s.values))
        cnt += chi(p, by, m)[0] >= obs
    return (cnt + 1) / (B + 1)

out_tables, tests, posthoc = [], [], []
for name, col in METRICS.items():
    D['m'] = D[col] != 'none'
    for by in ['drug', 'order']:
        t = table(by, col); t.insert(0, 'metric', name); t.insert(1, 'grouping', by)
        out_tables.append(t.rename(columns={by: 'group'}))
    for label, fn in [('drug', lambda: chi(D, 'drug', 'm')[1]), ('order', lambda: chi(D, 'order', 'm')[1]),
                      ('order | drug (stratified permutation)', lambda: perm(D, 'order', 'drug', 'm')),
                      ('drug | order (stratified permutation)', lambda: perm(D, 'drug', 'order', 'm')),
                      ('order, excluding Azoles profile', lambda: chi(D[D.drug != 'azoles'], 'order', 'm')[1])]:
        tests.append(dict(metric=name, test=label, p=fn()))
    for by in ['drug', 'order']:
        ps = []
        for g in sorted(D[by].unique()):
            a = D[D[by] == g].m; b = D[D[by] != g].m
            OR, p = fisher_exact([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])
            ps.append(dict(metric=name, grouping=by, group=g, precision=round(a.mean(), 3), rest=round(b.mean(), 3),
                           odds_ratio=round(OR, 2), p=p))
        ph = pd.DataFrame(ps); ph['p_holm'] = holm(ph.p); posthoc.append(ph)
T = pd.concat(out_tables); P = pd.DataFrame(tests)
P['p_holm'] = np.concatenate([holm(P[P.metric == m].p) for m in METRICS])
H = pd.concat(posthoc)
T.to_csv(f'{W}/run/precision_with_ci.csv', index=False)
P.to_csv(f'{W}/run/omnibus_tests_holm.csv', index=False)
H.to_csv(f'{W}/run/posthoc_one_vs_rest_holm.csv', index=False)

if __name__ == '__main__':
    pd.set_option('display.width', 220); pd.set_option('display.max_rows', 100)
    print(T.to_string(index=False)); print(P.to_string(index=False)); print(H.to_string(index=False))
