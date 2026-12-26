"""Python reimplementation of ChroQueTas v1.0.1 proteome mode (-p), for the comparator in Step 4.

Original logic (bin/ChroQueTas.sh): for each FungAMR reference protein of the species, BLASTP it against
the proteome (E<=1e-10), keep proteins with identity > 90% and coverage > 75% of the reference
((aln_len - gaps) / ref_len), align with MAFFT, skip proteins with insertions, then report every listed
FungAMR position where the query carries a listed resistance amino acid.

Here: candidates from phmmer (E<=1e-10), identity/coverage from a Smith-Waterman alignment (parasail,
BLOSUM62, open 11 / extend 1 = BLASTP defaults), position mapping from a semi-global alignment.
BLAST/MAFFT/miniprot could not be installed in this environment.
"""
import os
import glob, os, sys
import pandas as pd
import parasail
import pyhmmer

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
CQT_SPECIES = {  # case-study accession -> ChroQueTas species folder
    'GCF_000182965.3': 'Candida_albicans', 'GCA_002759435.2': 'Candidozyma_auris',
    'GCF_000149245.1': 'Cryptococcus_neoformans', 'GCF_000002655.1': 'Aspergillus_fumigatus',
    'GCF_000149615.1': 'Aspergillus_terreus', 'GCF_000150115.1': 'Histoplasma_capsulatum',
    'GCF_000151425.1': 'Trichophyton_rubrum', 'GCF_000240135.3': 'Fusarium_graminearum',
}
MINID, MINCOV = 90, 75
B62 = parasail.blosum62
alpha = pyhmmer.easel.Alphabet.amino()

def text(seq):
    return seq.textize().sequence if hasattr(seq, 'textize') else seq.sequence

def sw_stats(q, r):
    res = parasail.sw_trace_striped_32(q, r, 11, 1, B62)
    tb = res.traceback
    alen = len(tb.comp)
    ident = tb.comp.count('|')
    gaps = tb.query.count('-') + tb.ref.count('-')
    return 100 * ident / alen, 100 * (alen - gaps) / len(r)

def map_positions(q, r):
    """semi-global alignment; returns ref_pos(1-based) -> query aa ('-' if deleted), and insertion flag"""
    res = parasail.sg_trace_striped_32(q, r, 11, 1, B62)
    qa, ra = res.traceback.query, res.traceback.ref
    m, rp, ins = {}, 0, False
    # interior insertions in the query relative to the reference (ignore terminal overhangs)
    first = next(i for i, c in enumerate(ra) if c != '-'); last = max(i for i, c in enumerate(ra) if c != '-')
    for i, (a, b) in enumerate(zip(qa, ra)):
        if b != '-':
            rp += 1; m[rp] = a
        elif first < i < last and a != '-':
            ins = True
    return m, ins

def run():
    meta = pd.read_csv(f'{W}/run/case15_meta.csv')
    with pyhmmer.easel.SequenceFile(f'{W}/run/case15.faa', digital=True, alphabet=alpha) as sf:
        allseq = sf.read_block()
    by_acc = {}
    for s in allseq:
        n = s.name.decode() if isinstance(s.name, bytes) else s.name
        by_acc.setdefault(n.split('|')[0], []).append(s)
    summary, muts = [], []
    for acc, folder in CQT_SPECIES.items():
        prot = pyhmmer.easel.DigitalSequenceBlock(alpha, by_acc[acc])
        ptext = {(s.name.decode() if isinstance(s.name, bytes) else s.name): text(s) for s in by_acc[acc]}
        for faa in sorted(glob.glob(f'{W}/fungamr/db-v0.6.0/{folder}/*.faa')):
            gene = os.path.basename(faa)[:-4]
            rseq = ''.join(l.strip() for l in open(faa) if not l.startswith('>'))
            tab = pd.read_csv(faa[:-4] + '.txt', sep='\t')
            q = pyhmmer.easel.TextSequence(name=gene.encode(), sequence=rseq).digitize(alpha)
            cands = []
            for hits in pyhmmer.hmmer.phmmer(pyhmmer.easel.DigitalSequenceBlock(alpha, [q]), prot, E=1e-10):
                cands = [(h.name.decode() if isinstance(h.name, bytes) else h.name) for h in hits if h.evalue <= 1e-10]
            passed = []
            for c in cands[:20]:
                pid, cov = sw_stats(ptext[c], rseq)
                if pid > MINID and cov > MINCOV:
                    passed.append((c, pid, cov))
            summary.append(dict(accession=acc, cqt_species=folder, gene=gene, ref_len=len(rseq),
                                n_positions=tab.Position.nunique(), n_candidates=len(cands),
                                located=';'.join(p[0].split('|')[1] for p in passed),
                                best_id=round(max([p[1] for p in passed], default=float('nan')), 1)))
            for c, pid, cov in passed:
                m, ins = map_positions(ptext[c], rseq)
                if ins:
                    muts.append(dict(accession=acc, gene=gene, protein=c, position='NA', ref='NA', query='NA',
                                     result='insertion: not screened (as in ChroQueTas)', drugs=''))
                    continue
                tab = tab[pd.to_numeric(tab.Position, errors='coerce').notna()]
                for pos, grp in tab.groupby('Position'):
                    qa = m.get(int(pos), None)
                    refaa = grp.Reference.iloc[0]
                    if qa and qa in set(grp.Mutation):
                        muts.append(dict(accession=acc, gene=gene, protein=c, position=pos, ref=refaa, query=qa,
                                         result='FungAMR MUTATION',
                                         drugs=grp.loc[grp.Mutation == qa, 'Fungicide_resistance'].iloc[0]))
                    elif qa and qa not in ('-', refaa):
                        muts.append(dict(accession=acc, gene=gene, protein=c, position=pos, ref=refaa, query=qa,
                                         result='New mutation', drugs='Unknown'))
    S = pd.DataFrame(summary); M = pd.DataFrame(muts)
    S.to_csv(f'{W}/run/chroquetas_py_summary.csv', index=False)
    M.to_csv(f'{W}/run/chroquetas_py_mutations.csv', index=False)
    return S, M

if __name__ == '__main__':
    pd.set_option('display.width', 250); pd.set_option('display.max_rows', 400)
    S, M = run()
    print(S.groupby('cqt_species').apply(lambda x: pd.Series(dict(genes=len(x), located=(x.located != '').sum())), include_groups=False))
    print(M[M.result == 'FungAMR MUTATION'].to_string() if len(M) else 'no mutations')
    print(M.result.value_counts() if len(M) else '')
