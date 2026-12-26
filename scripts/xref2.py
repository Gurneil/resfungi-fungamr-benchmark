"""Step 2: cross-reference the 262 reproduced ResFungi rows (187 genes) to FungAMR.

Three independent ways to link a ResFungi gene G (species S) to FungAMR:
  ID     : G's locus tag / protein accession is cited in FungAMR's accession field for species S
  ORTHO  : G is the reciprocal best hit (phmmer) of a FungAMR reference protein of family X
           (refs = ChroQueTas/FungAMR reference proteins + FungAMR-cited proteins in the 15 proteomes
           + S. cerevisiae proteins named in FungAMR)
  ANNOT  : G's annotation text names a FungAMR gene family (keyword map)
Family-only (best FungAMR family, but not reciprocal best hit) is recorded as PARALOG.

A row (G, drug) is then scored against FungAMR entries of family X with a POSITIVE confidence score:
  any drug / same drug class / exact drug, any species / same species.
Confidence tier = best (lowest) positive score: high 1-2, medium 3-6, low 7-8.
"""
import os
import re, glob, os, sys
import pandas as pd
import pyhmmer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reproduce import SPECIES, PROFILE_TO_DRUG

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
alpha = pyhmmer.easel.Alphabet.amino()

# ---------------- FungAMR -----------------
F = pd.read_csv(f'{W}/fungamr_repo/FungAMR_070425.tsv', sep='\t', low_memory=False)
DC = pd.read_csv(f'{W}/fungamr_repo/drugs_class.csv', sep=';')
F = F.merge(DC[['drug', 'class']], on='drug', how='left')
F['pos'] = F['confidence score'].where(F['confidence score'] > 0)
F['species'] = F['species'].replace({'Candidozyma auris': 'Candida auris'})
F['fams'] = F['ortho_homolog'].fillna('').map(lambda s: {x.strip() for x in s.split(',') if x.strip()})

def drug_mask(drug, level):
    d = F['drug'].astype(str).str.lower(); c = F['class'].astype(str).str.lower()
    if level == 'any':
        return pd.Series(True, index=F.index)
    # single drugs only (combinations such as '5-fluorocytosine+Fluconazole' excluded); azole class = FungAMR
    # 'Clinical azoles' (set AZOLE_CLASSES to include 'agricultural azoles' for the sensitivity analysis)
    if drug == 'flucytosine':
        return (d == '5-fluorocytosine') | ((c == 'pyrimidine analogs') if level == 'class' else False)
    if drug in ('caspofungin', 'micafungin'):
        return (d == drug) | ((c == 'echinocandins') if level == 'class' else False)
    az = c.isin(AZOLE_CLASSES)
    if drug == 'azoles' or level == 'class':
        return az
    return d == drug

import os as _os
AZOLE_CLASSES = ['clinical azoles'] + (['agricultural azoles'] if _os.environ.get('AGRI_AZOLES') == '1' else [])
MASKS = {(dr, lv): drug_mask(dr, lv) for dr in PROFILE_TO_DRUG.values() for lv in ('any', 'class', 'exact')}

def tier(s):
    if pd.isna(s): return 'none'
    return 'high' if s <= 2 else ('medium' if s <= 6 else 'low')

# ---------------- proteins -----------------
meta = pd.read_csv(f'{W}/run/case15_meta.csv')
meta['pid_base'] = meta.protein_id.str.replace(r'\.\d+$', '', regex=True)
seqs = {}
with pyhmmer.easel.SequenceFile(f'{W}/run/case15.faa', digital=True, alphabet=alpha) as sf:
    case_block = sf.read_block()
# per-row index aligned with meta order
meta['seqname'] = meta.accession + '|' + meta.locus_tag
name_to_idx = {}
for i, s in enumerate(case_block):
    n = s.name.decode() if isinstance(s.name, bytes) else s.name
    name_to_idx.setdefault(n, []).append(i)

def norm_token(t):
    t = t.strip().upper()
    m = re.match(r'^AFU(\d)G(\d{5})$', t)
    if m: return f'AFUA_{m.group(1)}G{m.group(2)}'
    return re.sub(r'\.\d+$', '', t)

def tokens(acc):
    return [norm_token(x) for x in re.split(r'[|,;\s]+', str(acc)) if x.strip() and x.strip() not in ('.', 'nan')]

# index of IDs for the 15 species
id_index = {}
for _, r in meta.iterrows():
    for k in (r.locus_tag.upper(), r.pid_base.upper()):
        id_index.setdefault((r.species_key if 'species_key' in r else None, k), None)
SPK = {v[0]: v[0].split()[0] + ' ' + v[0].split()[1] for v in SPECIES.values()}  # table name -> binomial
meta['binomial'] = meta.species.map(SPK)
loc_by_id = {}
for _, r in meta.iterrows():
    loc_by_id[(r.binomial, r.locus_tag.upper())] = r.locus_tag
    loc_by_id[(r.binomial, r.pid_base.upper())] = r.locus_tag

# ---------------- ID matches (FungAMR rows citing a case-study protein) -----------------
idrows = []
for i, r in F[F.species.isin(set(SPK.values()))].iterrows():
    for t in tokens(r['accession number for protein name']):
        lt = loc_by_id.get((r.species, t))
        if lt: idrows.append((r.species, lt, i))
IDMAP = pd.DataFrame(idrows, columns=['binomial', 'locus_tag', 'frow']).drop_duplicates()

# ---------------- reference set for orthology -----------------
refs = []  # (ref_name, family, source, sequence-digital)
def add_ref(name, fam, src, dseq):
    refs.append((name, fam, src, dseq))

# A. ChroQueTas / FungAMR bundled reference proteins
for fpath in sorted(glob.glob(f'{W}/fungamr/db-v0.6.0/*/*.faa')):
    sp = fpath.split('/')[-2]; g = os.path.basename(fpath)[:-4].replace('_', ' ')
    seq = ''.join(l.strip() for l in open(fpath) if not l.startswith('>'))
    ts = pyhmmer.easel.TextSequence(name=f'CQT|{sp}|{g}'.encode(), sequence=seq)
    add_ref(f'CQT|{sp}|{g}', g, 'ChroQueTas', ts.digitize(alpha))
# B. case-study proteins cited by ID in FungAMR (single-gene rows only)
single = F['fams'].map(len) == 1
for _, r in IDMAP.iterrows():
    fr = F.loc[r.frow]
    if not single[r.frow]: continue
    fam = next(iter(fr.fams))
    if fam.lower().startswith('chr'): continue
    acc = meta.loc[(meta.binomial == r.binomial) & (meta.locus_tag == r.locus_tag), 'accession'].iloc[0]
    idx = name_to_idx[f'{acc}|{r.locus_tag}'][0]
    add_ref(f'ID|{r.binomial}|{r.locus_tag}|{fam}', fam, 'FungAMR-ID', case_block[idx])
# C. S. cerevisiae proteins whose standard name is a single-gene FungAMR entry
EXTRA_SC = {'COX10': 'Cox10'}  # FungAMR Cox10 (A. fumigatus) cites an A1163 locus absent from Af293
sc = F[(F.species == 'Saccharomyces cerevisiae') & single]
sc_names = {}
for _, r in sc.iterrows():
    fam = next(iter(r.fams))
    if fam.lower().startswith('chr'): continue
    sc_names.setdefault(str(r['gene or protein name']).upper(), fam)
with pyhmmer.easel.SequenceFile(f'{W}/dl/sgd/sgd_sandbox/orf_trans_all.fasta', digital=True, alphabet=alpha) as sf:
    for s in sf.read_block():
        d = s.description.decode() if isinstance(s.description, bytes) else s.description
        gname = d.split()[0].upper() if d else ''
        if gname in sc_names:
            add_ref(f'SC|{gname}|{sc_names[gname]}', sc_names[gname], 'Scer-named', s)
        elif gname in EXTRA_SC:
            add_ref(f'SC|{gname}|{EXTRA_SC[gname]}', EXTRA_SC[gname], 'Scer-named(extra)', s)

# deduplicate ref names
seen = set(); R = []
for r in refs:
    if r[0] in seen: continue
    seen.add(r[0]); R.append(r)
refs = R
REF_FAM = {r[0]: r[1] for r in refs}

def block(seq_list, names):
    out = []
    for s, n in zip(seq_list, names):
        s2 = s.copy(); s2.name = n.encode(); out.append(s2)
    return pyhmmer.easel.DigitalSequenceBlock(alpha, out)

def main():
    rows = pd.read_csv(f'{W}/run/case15_pass.csv')
    rows = rows.sort_values('seq_score', ascending=False).drop_duplicates(['species', 'drug', 'gene_id'])
    rows = rows.merge(pd.read_csv(f'{W}/run/table1_clean.csv')[['species', 'drug', 'gene_id', 'annotation', 'in_MARDy']],
                      on=['species', 'drug', 'gene_id'], how='left')
    rows['binomial'] = rows.species.map(SPK)
    genes = rows[['accession', 'species', 'binomial', 'order', 'gene_id', 'query']].drop_duplicates(['accession', 'gene_id'])
    OUT = f'{W}/run/gene_family_assignment.csv'
    if 'sweep' in sys.argv:  # all genes passing the loosest sweep setting (seq>=50, dom>=25)
        h = pd.read_csv(f'{W}/run/case15_hits_raw.csv')
        h = h[(h.seq_score >= 50) & (h.best_dom_score >= 25)].sort_values('seq_score', ascending=False)
        h[['accession', 'gene_id']] = h['query'].str.split('|', n=1, expand=True)
        genes = h.drop_duplicates(['accession', 'gene_id'])[['accession', 'gene_id', 'query']]
        OUT = f'{W}/run/gene_family_assignment_sweep.csv'
    # one representative isoform per gene: the one that scored best
    qidx = [name_to_idx[q][0] for q in genes['query']]
    qblock = pyhmmer.easel.DigitalSequenceBlock(alpha, [case_block[i] for i in qidx])
    rblock = block([r[3] for r in refs], [r[0] for r in refs])
    print(f'{len(genes)} genes x {len(refs)} reference proteins')

    # forward: each ResFungi gene vs refs
    best = {}
    for hits in pyhmmer.hmmer.phmmer(qblock, rblock, cpus=0):
        q = hits.query.name; q = q.decode() if isinstance(q, bytes) else q
        top = [(h.score, h.name.decode() if isinstance(h.name, bytes) else h.name) for h in hits if h.included]
        best[q] = sorted(top, reverse=True)
    import pickle
    pickle.dump(best, open(f'{W}/run/forward_best.pkl', 'wb'))
    fams_needed = {REF_FAM[v[0][1]] for v in best.values() if v}
    rsub = [r for r in refs if r[1] in fams_needed]
    print(len(rsub), 'refs in', len(fams_needed), 'families for reverse search', flush=True)
    rblock2 = block([r[3] for r in rsub], [r[0] for r in rsub])
    rev = pickle.load(open(f'{W}/run/reverse_top.pkl', 'rb')) if os.path.exists(f'{W}/run/reverse_top.pkl') else {}
    done = {k[0] for k in rev}
    rsub = [r for r in rsub if r[0] not in done]
    print(len(rsub), 'refs still to search', flush=True)
    rblock2 = block([r[3] for r in rsub], [r[0] for r in rsub]) if rsub else []
    for hits in (pyhmmer.hmmer.phmmer(rblock2, case_block, cpus=0) if rsub else []):
        r = hits.query.name; r = r.decode() if isinstance(r, bytes) else r
        for h in hits:  # sorted by score
            n = h.name.decode() if isinstance(h.name, bytes) else h.name
            acc = n.split('|')[0]
            if (r, acc) not in rev: rev[(r, acc)] = (n, h.score)
        print('rev done', r, flush=True)
    pickle.dump(rev, open(f'{W}/run/reverse_top.pkl', 'wb'))
    out = []
    for _, g in genes.iterrows():
        b = best.get(g['query'], [])
        fam = REF_FAM[b[0][1]] if b else None
        bscore = b[0][0] if b else None
        # reciprocal: some ref of the same family has G as its top hit in G's proteome
        rbh = [r for r in REF_FAM if REF_FAM[r] == fam and rev.get((r, g.accession), (None,))[0] == g['query']]
        out.append(dict(accession=g.accession, gene_id=g.gene_id, best_ref=b[0][1] if b else None,
                        best_ref_score=bscore, family=fam, rbh=bool(rbh), rbh_refs=';'.join(rbh[:3])))
    G = pd.DataFrame(out)
    G.to_csv(OUT, index=False)
    return rows, G

if __name__ == '__main__':
    rows, G = main()
    print(G.family.value_counts(dropna=False).to_string())
    print('RBH:', G.rbh.sum(), 'of', len(G))
