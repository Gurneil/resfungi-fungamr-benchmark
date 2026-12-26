"""Steps 2-3: score every reproduced ResFungi row against FungAMR and stratify by drug and order."""
import os
import re, sys, pickle
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xref2 as X
from reproduce import SPECIES, PROFILE_TO_DRUG

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
F, MASKS, tier = X.F, X.MASKS, X.tier

# annotation keyword -> FungAMR family (ortho_homolog), checked in order
ANNOT = [
    (r'sterol 14|14-alpha|14 alpha|family 51|p450 51|cyp51', 'Cyp51'),
    (r'glucan synthase|glucan-udp glucosyltransferase|fksp|fks1|gls2|bgs2', 'Fks'),
    (r'cytosine deaminase-uracil', 'Fur1'),
    (r'uracil phosphoribosyltransferase', 'Fur1'),
    (r'cytosine deaminase', 'Fcy1'),
    (r'cytosine permease', 'Fcy2'),
    (r'udp-glucuronate decarboxylase', 'Uxs1'),
    (r'protoheme ix farnesyltransferase|heme a biosynthesis', 'Cox10'),
    (r'hape|hap5|transcription factor y subunit c', 'HapE'),
    (r'nrg1', 'Nrg1'),
    (r'phospholipid-translocating atpase', 'Dnf1|Dnf2'),
    (r'\bcdr1\b', 'Cdr1'), (r'\bcdr2\b', 'Cdr2'), (r'atrf', 'AtrF'),
    (r'abc|atp-binding cassette|efflux|xenobiotic|multidrug|brefeldin', 'ABC transporter (family only)'),
]
def annot_family(a):
    a = str(a).lower()
    for pat, fam in ANNOT:
        if re.search(pat, a): return fam
    return None

def evidence(fams, drug, binomial, dlevel, splevel):
    if not fams: return float('nan'), 0
    m = F['fams'].map(lambda s: len(s) == 1 and bool(s & fams)) & MASKS[(drug, dlevel)]  # single-gene entries only
    if splevel == 'species': m &= F['species'] == binomial
    sub = F[m & F['pos'].notna()]
    return sub['pos'].min(), len(sub)

def build():
    rows, _ = None, None
    rows = pd.read_csv(f'{W}/run/case15_pass.csv')
    rows = rows.sort_values('seq_score', ascending=False).drop_duplicates(['species', 'drug', 'gene_id'])
    t1 = pd.read_csv(f'{W}/run/table1_clean.csv')[['species', 'drug', 'gene_id', 'annotation', 'in_MARDy']]
    rows = rows.merge(t1, on=['species', 'drug', 'gene_id'], how='left')
    rows['in_table1'] = rows.annotation.notna()
    meta = pd.read_csv(f'{W}/run/case15_meta.csv').drop_duplicates(['accession', 'locus_tag'])
    rows = rows.merge(meta[['accession', 'locus_tag', 'ncbi_desc']].rename(columns={'locus_tag': 'gene_id'}),
                      on=['accession', 'gene_id'], how='left')
    rows['annotation'] = rows.annotation.fillna(rows.ncbi_desc)
    rows['binomial'] = rows.species.map(X.SPK)
    G = pd.read_csv(f'{W}/run/gene_family_assignment.csv')
    rows = rows.merge(G, on=['accession', 'gene_id'], how='left')
    idm = X.IDMAP
    out = []
    for _, r in rows.iterrows():
        rec = dict(species=r.species, binomial=r.binomial, order=r.order, drug=r.drug, gene_id=r.gene_id,
                   annotation=r.annotation, in_table1=r.in_table1, in_MARDy=r.in_MARDy,
                   seq_score=r.seq_score, best_dom_score=r.best_dom_score,
                   family=r.family, rbh=r.rbh, best_ref=r.best_ref)
        # --- ID level: FungAMR rows citing this exact protein
        fr = idm[(idm.binomial == r.binomial) & (idm.locus_tag == r.gene_id)].frow
        sub = F.loc[fr]
        rec['id_cited'] = len(sub) > 0
        subd = sub[MASKS[(r.drug, 'exact')].loc[sub.index] & sub['pos'].notna()]
        rec['id_best_exact'] = subd['pos'].min() if len(subd) else float('nan')
        subp = sub[sub['pos'].notna()]
        rec['id_best_any'] = subp['pos'].min() if len(subp) else float('nan')
        # --- ortholog level (RBH) and family level (best hit, maybe paralog)
        fams = {r.family} if isinstance(r.family, str) else set()
        ortho = fams if r.rbh else set()
        for dl in ('any', 'class', 'exact'):
            rec[f'ortho_{dl}'], rec[f'ortho_{dl}_n'] = evidence(ortho, r.drug, r.binomial, dl, 'all')
            rec[f'fam_{dl}'], _ = evidence(fams, r.drug, r.binomial, dl, 'all')
        rec['ortho_exact_samesp'], rec['ortho_exact_samesp_n'] = evidence(ortho, r.drug, r.binomial, 'exact', 'species')
        # --- annotation level
        af = annot_family(r.annotation)
        rec['annot_family'] = af
        afs = set(af.split('|')) if af and 'family only' not in af else set()
        rec['annot_exact'], _ = evidence(afs, r.drug, r.binomial, 'exact', 'all')
        rec['annot_any'], _ = evidence(afs, r.drug, r.binomial, 'any', 'all')
        out.append(rec)
    D = pd.DataFrame(out)
    for c in ['id_best_exact', 'ortho_any', 'ortho_class', 'ortho_exact', 'ortho_exact_samesp', 'fam_exact', 'annot_exact']:
        D[c + '_tier'] = D[c].map(tier)
    D.to_csv(f'{W}/run/rows_scored.csv', index=False)
    return D

def strat(D, by, col):
    g = D.groupby(by)
    res = g.apply(lambda x: pd.Series(dict(
        n=len(x),
        high=(x[col] == 'high').sum(), medium=(x[col] == 'medium').sum(),
        low=(x[col] == 'low').sum(), none=(x[col] == 'none').sum(),
        precision=round((x[col] != 'none').mean(), 3))), include_groups=False)
    tot = pd.Series(dict(n=len(D), high=(D[col] == 'high').sum(), medium=(D[col] == 'medium').sum(),
                         low=(D[col] == 'low').sum(), none=(D[col] == 'none').sum(),
                         precision=round((D[col] != 'none').mean(), 3)), name='ALL')
    return pd.concat([res, tot.to_frame().T])

if __name__ == '__main__':
    pd.set_option('display.width', 250); pd.set_option('display.max_rows', 300); pd.set_option('display.max_columns', 30)
    D = build()
    T = D[D.in_table1]
    print('rows', len(D), 'in Table 1', len(T))
    for col in ['ortho_exact_tier', 'ortho_class_tier', 'ortho_any_tier', 'fam_exact_tier', 'annot_exact_tier', 'id_best_exact_tier', 'ortho_exact_samesp_tier']:
        print(f'\n=== {col} by drug (Table 1 rows)'); print(strat(T, 'drug', col).to_string())
    print('\n=== ortho_exact_tier by order'); print(strat(T, 'order', 'ortho_exact_tier').to_string())
