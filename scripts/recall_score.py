"""Gap 4 (scoring): recall of ResFungi against FungAMR genes located in the 15 proteomes.
Truth set for a drug class = located genes whose FungAMR family has a positive single-gene entry for a drug
of that class (azoles: any azole; echinocandins: caspofungin/micafungin; flucytosine: 5-FC).
Retrieved = ResFungi reports the gene under any profile of that class at the given thresholds."""
import os
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xref2 as X
from stats2 import wilson

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
F = X.F; single = F.fams.map(len) == 1
d = F.drug.astype(str).str.lower(); c = F['class'].astype(str).str.lower()
CLASS_MASK = {'azoles': c.isin(X.AZOLE_CLASSES),
              'echinocandins': d.isin(['caspofungin', 'micafungin']),
              'flucytosine': d == '5-fluorocytosine'}
PROFILE_CLASS = {'azoles': 'azoles', 'fluconazole': 'azoles', 'itraconazole': 'azoles', 'voriconazole': 'azoles',
                 'caspofungin': 'echinocandins', 'micafungin': 'echinocandins', 'flucytosine': 'flucytosine'}
fambest, fampubs = {}, {}
for cl, m in CLASS_MASK.items():
    sub = F[m & single & F.pos.notna()].copy(); sub['fam'] = sub.fams.map(lambda x: next(iter(x)))
    for fam, g in sub.groupby('fam'):
        fambest[(fam, cl)] = g.pos.min()
        fampubs[(fam, cl)] = g.loc[g.pos <= 2, 'pubmedid'].astype(str).nunique()  # papers with high-confidence evidence

L = pd.read_csv(f'{W}/run/fungamr_genes_located.csv')
truth = []
for r in L.itertuples():
    for cl in CLASS_MASK:
        if (r.family, cl) in fambest:
            s = fambest[(r.family, cl)]
            truth.append(dict(species=r.species, order=r.order, gene_id=r.gene_id, family=r.family, drug_class=cl,
                              best_score=s, tier='high' if s <= 2 else 'medium' if s <= 6 else 'low',
                              n_pubs=fampubs[(r.family, cl)]))
T = pd.DataFrame(truth)
S = pd.read_csv(f'{W}/run/sweep_rows.csv')  # all rows down to seq>=50, dom>=25
S['drug_class'] = S.drug.map(PROFILE_CLASS)

def recall_at(seq, dom):
    hits = S[(S.seq_score >= seq) & (S.best_dom_score >= dom)]
    got = set(zip(hits.species, hits.gene_id, hits.drug_class))
    t = T.copy(); t['retrieved'] = [(a, b, c) in got for a, b, c in zip(t.species, t.gene_id, t.drug_class)]
    return t

t = recall_at(100, 50); t.to_csv(f'{W}/run/recall_truth_table.csv', index=False)

def summarize(df, by):
    rows = []
    for g, x in list(df.groupby(by)) + [('ALL', df)]:
        k, n = int(x.retrieved.sum()), len(x); lo, hi = wilson(k, n)
        rows.append({by if isinstance(by, str) else 'group': g, 'truth_genes': n, 'retrieved': k,
                     'recall': round(k / n, 3), 'ci_low': round(lo, 3), 'ci_high': round(hi, 3)})
    return pd.DataFrame(rows)

by_class = summarize(t, 'drug_class')
by_tier = summarize(t, 'tier')
by_order = summarize(t, 'order')
high = t[t.tier == 'high']
by_class_high = summarize(high, 'drug_class')
core = t[(t.tier == 'high') & (t.n_pubs >= 2)]
by_class_core = summarize(core, 'drug_class')
fam = t.groupby(['drug_class', 'family']).agg(genes=('retrieved', 'size'), retrieved=('retrieved', 'sum'),
                                               best_score=('best_score', 'min')).reset_index()
fam['recall'] = (fam.retrieved / fam.genes).round(2)
fam = fam.sort_values(['drug_class', 'genes'], ascending=[True, False])
sweep = []
for s_, d_ in [(50, 25), (75, 50), (100, 50), (150, 50), (200, 50), (300, 50)]:
    x = recall_at(s_, d_); xh = x[x.tier == 'high']
    sweep.append(dict(seq_min=s_, dom_min=d_, recall_all=round(x.retrieved.mean(), 3),
                      recall_high_conf=round(xh.retrieved.mean(), 3), retrieved_high=int(xh.retrieved.sum()), truth_high=len(xh)))
SW = pd.DataFrame(sweep)
for n, df in [('recall_by_class', by_class), ('recall_by_tier', by_tier), ('recall_by_order', by_order),
              ('recall_by_class_highconf', by_class_high), ('recall_by_class_core', by_class_core), ('recall_by_family', fam), ('recall_vs_threshold', SW)]:
    df.to_csv(f'{W}/run/{n}.csv', index=False)

if __name__ == '__main__':
    pd.set_option('display.width', 220); pd.set_option('display.max_rows', 200)
    print('truth genes (distinct gene x class):', len(T), ' distinct genes:', T[['species', 'gene_id']].drop_duplicates().shape[0])
    for n, df in [('class', by_class), ('tier', by_tier), ('order', by_order), ('class, high-confidence truth only', by_class_high), ('class, core truth (high conf, >=2 papers)', by_class_core), ('threshold', SW)]:
        print(f'\n== recall by {n}'); print(df.to_string(index=False))
    print('\n== high-confidence families'); print(fam[fam.best_score <= 2].to_string(index=False))
    print('\n== core families'); print(core.groupby(['drug_class','family']).retrieved.agg(['size','sum']).to_string())
