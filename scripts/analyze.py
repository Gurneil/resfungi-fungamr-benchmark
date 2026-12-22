"""Precision tables + threshold sensitivity for the two test sets that are reachable here:
 (A) S. cerevisiae S288C full proteome (SGD R64, 6,722 proteins)  -> proteome-wide precision
 (B) 210 FungAMR reference proteins across 57 species (ChroQueTas db) -> profile specificity / redundancy
"""
import sys; sys.path.insert(0, 'scripts')
import pandas as pd
from xref import F, lookup, tier

ALIAS = {'GSC2': 'FKS2'}
hdr = {l[1:].split()[0]: l for l in open('dl/sgd/sgd_sandbox/orf_trans_all.fasta') if l.startswith('>')}
sc = pd.read_csv('run/scer_hits.csv')
sc['gene'] = sc['query'].map(lambda q: (hdr[q][1:].split() + [q])[1])
sc['names'] = sc.apply(lambda r: [r.gene, r.query, ALIAS.get(r.gene, '')], axis=1)
sc['species'] = 'Saccharomyces_cerevisiae'

rf = pd.read_csv('run/refs_hits.csv')
rf[['species', 'gene']] = rf['query'].str.split('|', expand=True)
rf['names'] = rf['gene'].map(lambda g: [g, {'Cytochrome_b': 'CytB'}.get(g, '')])

def annotate(h):
    out = []
    for _, r in h.iterrows():
        out.append({**{k: r[k] for k in ['species', 'query', 'gene', 'profile', 'seq_score', 'best_dom_score']},
                    **lookup(r['names'], r['profile'])})
    return pd.DataFrame(out)

A = annotate(sc); B = annotate(rf)
A.to_csv('run/scer_annotated_allpairs.csv', index=False)
B.to_csv('run/refs_annotated_allpairs.csv', index=False)

def summarize(X, S, D, level):
    p = X[(X.seq_score >= S) & (X.best_dom_score >= D)]
    col = 'gene_tier' if level == 'gene' else 'drug_tier'
    # protein level: best tier across its passing profiles
    order = {'high': 0, 'medium': 1, 'low': 2, 'none': 3}
    prot = p.assign(o=p[col].map(order)).sort_values('o').drop_duplicates(['species', 'query'])
    n = len(prot); c = prot[col].value_counts()
    return dict(S=S, D=D, level=level, pairs=len(p), proteins=n,
                **{t: int(c.get(t, 0)) for t in ['high', 'medium', 'low', 'none']},
                precision_any=round((n - c.get('none', 0)) / n, 3) if n else float('nan'))

grid = []
for S in [25, 50, 75, 100, 150, 200, 300]:
    for D in [25, 50, 100]:
        if D > S: continue
        for lvl in ['gene', 'drug']:
            grid.append({'set': 'Scer_proteome', **summarize(A, S, D, lvl)})
G = pd.DataFrame(grid); G.to_csv('run/threshold_sweep_scer.csv', index=False)

# per-profile ("drug class") precision at the published thresholds, S. cerevisiae proteome
p = A[(A.seq_score >= 100) & (A.best_dom_score >= 50)]
per = p.groupby('profile').apply(lambda g: pd.Series(dict(
    hits=len(g), gene_match=(g.gene_tier != 'none').sum(), drug_match=(g.drug_tier != 'none').sum(),
    high=(g.drug_tier == 'high').sum(), medium=(g.drug_tier == 'medium').sum(), low=(g.drug_tier == 'low').sum(),
    genes=','.join(g.sort_values('seq_score', ascending=False).gene))), include_groups=False)
per.to_csv('run/per_profile_scer.csv')

# reference-protein set: which FungAMR genes each profile captures (specificity / redundancy)
pb = B[(B.seq_score >= 100) & (B.best_dom_score >= 50)]
cross = pd.crosstab(pb.gene, pb.profile); cross.to_csv('run/refs_gene_by_profile.csv')
redund = pb.groupby(['species', 'query']).profile.nunique().value_counts().sort_index()

if __name__ == '__main__':
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 20)
    print('== S. cerevisiae proteome, per profile @ S>=100, D>=50'); print(per.to_string())
    print('\n== threshold sweep (S. cerevisiae)'); print(G.to_string(index=False))
    print('\n== FungAMR reference proteins: # passing profiles per protein'); print(redund.to_string())
    print('\n== genes per profile (refs)'); print(cross.to_string())
