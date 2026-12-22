"""Cross-reference ResFungi hits to FungAMR.

For each passing hit (seq score >= S, best-domain score >= D, hmmscan top profile per protein
and also all profiles), look up FungAMR entries by gene name (gene/protein name or ortho_homolog,
case-insensitive) and record the best (lowest) positive confidence score.

Matching levels:
  gene_any   : gene appears in FungAMR with any positive score, any drug
  drug_match : gene appears in FungAMR with a positive score for the drug(s) the profile is named for

Confidence tiers (our grouping; FungAMR itself defines only scores 1..8, 1 = strongest):
  high = 1-2 (mutation engineered and phenotype measured)
  medium = 3-6 (DMS, experimental evolution, deletion, overexpression)
  low = 7-8 (association / found in resistant isolate only)
"""
import re, sys
import pandas as pd

F = pd.read_csv('fungamr_repo/FungAMR_070425.tsv', sep='\t', low_memory=False)
DC = pd.read_csv('fungamr_repo/drugs_class.csv', sep=';')
F = F.merge(DC[['drug', 'class']], on='drug', how='left')
F['g1'] = F['gene or protein name'].astype(str).str.lower().str.strip()
F['g2'] = F['ortho_homolog'].astype(str).str.lower().str.strip()
F['pos'] = F['confidence score'].where(F['confidence score'] > 0)

def drugs_for(profile):
    d = F['drug'].astype(str)
    if profile == '5-fluorocytosine':
        return d.str.contains('5-fluorocytosine', case=False)
    if profile == 'Azoles':
        return F['class'].astype(str).str.contains('azole', case=False) | d.str.contains('azole', case=False)
    return d.str.contains(profile, case=False)

DRUG_MASK = {p: drugs_for(p) for p in ['5-fluorocytosine', 'Azoles', 'Caspofungin', 'Fluconazole',
                                        'Itraconazole', 'Micafungin', 'Voriconazole']}

def tier(s):
    if pd.isna(s): return 'none'
    return 'high' if s <= 2 else ('medium' if s <= 6 else 'low')

def lookup(names, profile, species=None):
    names = {n.lower() for n in names if n}
    m = F['g1'].isin(names) | F['g2'].isin(names)
    if species is not None:
        m &= F['species'].str.replace(' ', '_') == species
    sub = F[m]
    gene_best = sub['pos'].min()
    drug_best = sub.loc[DRUG_MASK[profile].reindex(sub.index, fill_value=False), 'pos'].min()
    return dict(fungamr_entries=len(sub), gene_best=gene_best, gene_tier=tier(gene_best),
                drug_best=drug_best, drug_tier=tier(drug_best),
                homolog=';'.join(sorted(sub['ortho_homolog'].dropna().astype(str).unique())))

def filt(hits, S=100, D=50, top_only=True):
    h = hits[(hits.seq_score >= S) & (hits.best_dom_score >= D)]
    if top_only:  # hmmscan reports profiles per query sorted by score; keep best profile per protein
        h = h.sort_values('seq_score', ascending=False).drop_duplicates('query')
    return h
