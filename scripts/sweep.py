"""Step 4a: threshold sensitivity. Precision (RBH ortholog with FungAMR evidence for the exact drug)
at each sequence/domain score cut-off, overall and per drug, plus the number of supported rows kept."""
import os
import sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reproduce import SPECIES, PROFILE_TO_DRUG
from score import evidence
import xref2 as X

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
h = pd.read_csv(f'{W}/run/case15_hits_raw.csv')
h[['accession', 'gene_id']] = h['query'].str.split('|', n=1, expand=True)
h['species'] = h.accession.map(lambda a: SPECIES[a][0]); h['order'] = h.accession.map(lambda a: SPECIES[a][1])
h['binomial'] = h.species.map(X.SPK); h['drug'] = h.profile.map(PROFILE_TO_DRUG)
h = h[(h.seq_score >= 50) & (h.best_dom_score >= 25)]
h = h.sort_values('seq_score', ascending=False).drop_duplicates(['accession', 'gene_id', 'drug'])
G = pd.read_csv(f'{W}/run/gene_family_assignment_sweep.csv')
h = h.merge(G, on=['accession', 'gene_id'], how='left')

cache = {}
def supported(r):
    k = (r.family, bool(r.rbh), r.drug)
    if k not in cache:
        fams = {r.family} if (isinstance(r.family, str) and r.rbh) else set()
        cache[k] = evidence(fams, r.drug, None, 'exact', 'all')[0]
    return cache[k]
h['best_conf'] = h.apply(supported, axis=1)
h['match'] = h.best_conf.notna()
h.to_csv(f'{W}/run/sweep_rows.csv', index=False)

grid = []
for S in [50, 75, 100, 125, 150, 200, 300]:
    for D in [25, 50, 100]:
        if D > S: continue
        p = h[(h.seq_score >= S) & (h.best_dom_score >= D)]
        rec = dict(seq_min=S, dom_min=D, rows=len(p), genes=p.drop_duplicates(['accession', 'gene_id']).shape[0],
                   supported_rows=int(p.match.sum()), precision=round(p.match.mean(), 3))
        for d in PROFILE_TO_DRUG.values():
            q = p[p.drug == d]
            rec[f'prec_{d}'] = round(q.match.mean(), 3) if len(q) else float('nan')
            rec[f'n_{d}'] = len(q)
        grid.append(rec)
T = pd.DataFrame(grid)
T.to_csv(f'{W}/run/threshold_sweep_case15.csv', index=False)

if __name__ == '__main__':
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
    print(T[['seq_min', 'dom_min', 'rows', 'genes', 'supported_rows', 'precision'] +
            [f'prec_{d}' for d in PROFILE_TO_DRUG.values()]].to_string(index=False))
    # what the extra rows below the published threshold are
    low = h[(h.seq_score < 100) | (h.best_dom_score < 50)]
    print('\nfamilies among rows that pass only below the published cut-off:')
    print(low.assign(fam=low.family.fillna('none') + low.rbh.map({True: ' (RBH)', False: ' (paralog)'}).fillna(''))
          .groupby(['drug', 'fam']).size().sort_values(ascending=False).head(25).to_string())
