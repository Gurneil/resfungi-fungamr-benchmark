"""Gap 4: recall. Which FungAMR resistance genes (positive single-gene evidence for a ResFungi drug)
are present in the 15 proteomes, and how many does ResFungi retrieve?

A FungAMR gene of family X is 'located' in species S when protein P is the top phmmer hit of a family-X
reference in S's proteome AND P's own best reference is family X (reciprocal best hit).
"""
import os
import os, sys, pickle
import pandas as pd
import pyhmmer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xref2 as X
from reproduce import SPECIES, PROFILE_TO_DRUG

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
F = X.F
DRUGS = list(PROFILE_TO_DRUG.values())
single = F.fams.map(len) == 1
ev = {}
for d in DRUGS:
    m = F.pos.notna() & single & X.MASKS[(d, 'exact')]
    for fam, s in F[m].groupby(F[m].fams.map(lambda x: next(iter(x)))).pos:
        ev[(fam, d)] = s.min()
fams = sorted({f for f, _ in ev if f in {r[1] for r in X.refs}})

def run_reverse():
    rev = pickle.load(open(f'{W}/run/reverse_top.pkl', 'rb'))
    done = {k[0] for k in rev}
    todo = [r for r in X.refs if r[1] in fams and r[0] not in done]
    print(len(todo), 'refs to search', flush=True)
    if todo:
        blk = X.block([r[3] for r in todo], [r[0] for r in todo])
        for hits in pyhmmer.hmmer.phmmer(blk, X.case_block, cpus=0):
            r = hits.query.name; r = r.decode() if isinstance(r, bytes) else r
            for h in hits:
                n = h.name.decode() if isinstance(h.name, bytes) else h.name
                acc = n.split('|')[0]
                if (r, acc) not in rev: rev[(r, acc)] = (n, h.score)
            rev.setdefault((r, '__done__'), None)
            print('rev done', r, flush=True)
            pickle.dump(rev, open(f'{W}/run/reverse_top.pkl', 'wb'))
    return rev

def locate(rev):
    cands = {}
    for (r, acc), v in rev.items():
        if acc == '__done__' or v is None or X.REF_FAM.get(r) not in fams: continue
        cands.setdefault(v[0], set()).add(X.REF_FAM[r])
    names = sorted(cands)
    idx = [X.name_to_idx[n][0] for n in names]
    qb = pyhmmer.easel.DigitalSequenceBlock(X.alpha, [X.case_block[i] for i in idx])
    rb = X.block([r[3] for r in X.refs], [r[0] for r in X.refs])
    best = {}
    for hits in pyhmmer.hmmer.phmmer(qb, rb, cpus=0):
        q = hits.query.name; q = q.decode() if isinstance(q, bytes) else q
        top = [h for h in hits if h.included]
        if top:
            n = top[0].name; n = n.decode() if isinstance(n, bytes) else n
            best[q] = (X.REF_FAM[n], top[0].score)
    out = []
    for q in names:
        if q in best and best[q][0] in cands[q]:
            acc, lt = q.split('|', 1)
            out.append(dict(accession=acc, species=SPECIES[acc][0], order=SPECIES[acc][1], gene_id=lt,
                            family=best[q][0], score_to_ref=round(best[q][1], 1)))
    L = pd.DataFrame(out)
    L.to_csv(f'{W}/run/fungamr_genes_located.csv', index=False)
    return L

if __name__ == '__main__':
    print(len(fams), 'families with FungAMR evidence for a ResFungi drug and a reference sequence;',
          len({f for f, _ in ev if not f.lower().startswith('chr')}), 'families with evidence (excluding chr*)')
    rev = run_reverse()
    L = locate(rev)
    print(len(L), 'FungAMR genes located;', L.family.nunique(), 'families')
