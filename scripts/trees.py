"""Gap 5: assign Cyp51 and FKS paralogs to lineages with gene trees, then score them against
lineage-specific FungAMR evidence.

Alignment: FAMSA (pyfamsa); columns with >50% gaps removed. Tree: neighbour-joining on BLOSUM62
distances (Biopython), 100 bootstrap replicates. Cyp51 rooted on S. cerevisiae ERG5 (CYP61);
FKS midpoint-rooted.
Lineage of a gene = which anchor it groups with: the largest clade containing anchor X but none of
the other anchors.
"""
import os
import sys, io, glob, os
import pandas as pd
import pyfamsa
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Phylo.Consensus import bootstrap_trees, get_support

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
SHORT = {'Candida albicans SC5314': 'Calb', 'Candida auris B8441': 'Caur', 'Cryptococcus neoformans H99': 'Cneo',
         'Aspergillus fumigatus AF293': 'Afum', 'Aspergillus terreus NIH2624': 'Ater', 'Sporothrix brasiliensis 5110': 'Sbra',
         'Sporothrix schenckii ATCC58251': 'Ssch', 'Histoplasma capsulatum G186AR': 'Hcap', 'Coccidioides immitis H538.4': 'Cimm',
         'Paracoccidioides brasiliensis Pb03': 'Pbra', 'Trichophyton rubrum CBS 118892': 'Trub', 'Microsporum canis CBS 113480': 'Mcan',
         'Fusarium graminearum PH-1': 'Fgra', 'Exophiala mesophila CBS 40295': 'Emes', 'Fonsecaea multimorphosa CBS 102226': 'Fmul'}

def load_fasta(path):
    seqs, name = {}, None
    for l in open(path):
        if l.startswith('>'):
            name = l[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(l.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

CASE = None
def case_seq(acc, lt):
    global CASE
    if CASE is None: CASE = load_fasta(f'{W}/run/case15.faa')
    return CASE[f'{acc}|{lt}']

SC = load_fasta(f'{W}/dl/sgd/sgd_sandbox/orf_trans_all.fasta')

def build(family, extra, outgroup=None, nboot=100):
    rows = pd.read_csv(f'{W}/run/rows_scored_final.csv')
    rows = rows[rows.in_table1 & (rows.family == family)].drop_duplicates(['species', 'gene_id'])
    meta = pd.read_csv(f'{W}/run/case15_meta.csv').drop_duplicates(['accession', 'locus_tag'])
    acc_of = {(r.species, r.locus_tag): r.accession for r in meta.itertuples()}
    seqs = {}
    for r in rows.itertuples():
        seqs[f'{SHORT[r.species]}_{r.gene_id}'] = case_seq(acc_of[(r.species, r.gene_id)], r.gene_id)
    seqs.update(extra)
    names = list(seqs)
    aln = pyfamsa.Aligner(guide_tree='upgma').align(
        [pyfamsa.Sequence(n.encode(), seqs[n].rstrip('*').encode()) for n in names])
    cols = list(zip(*[s.sequence.decode() for s in aln]))
    keep = [i for i, c in enumerate(cols) if c.count('-') / len(c) <= 0.5]
    msa = MultipleSeqAlignment([SeqRecord(Seq(''.join(s.sequence.decode()[i] for i in keep)), id=s.id.decode())
                                for s in aln])
    calc = DistanceCalculator('blosum62'); cons = DistanceTreeConstructor(calc, 'nj')
    tree = cons.build_tree(msa)
    boots = list(bootstrap_trees(msa, nboot, cons))
    tree = get_support(tree, boots)
    if outgroup: tree.root_with_outgroup(outgroup)
    else: tree.root_at_midpoint()
    for c in tree.get_nonterminals(): c.name = None  # keep bootstrap as the only internal label
    Phylo.write(tree, f'{W}/run/tree_{family}.nwk', 'newick')
    return tree, msa, rows

def lineage(tree, leaf, anchors):
    """anchors: {label: leafname}. Return label whose 'largest clade without other anchors' contains leaf."""
    for lab, a in anchors.items():
        others = [b for l2, b in anchors.items() if l2 != lab]
        path = tree.get_path(a)  # root -> leaf clades
        best = None
        for clade in reversed(path):
            terms = {t.name for t in clade.get_terminals()}
            if any(o in terms for o in others): break
            best = (clade, terms)
        if best and leaf in best[1]:
            return lab, (best[0].confidence if best[0].confidence is not None else float('nan'))
    return 'unassigned', float('nan')

if __name__ == '__main__':
    out = []
    # ---------- Cyp51
    extra = {'Scer_ERG11': SC['YHR007C'], 'Scer_ERG5_outgroup': SC['YMR015C']}
    for f in ['Aspergillus_terreus', 'Colletotrichum_acutatum', 'Zymoseptoria_tritici']:
        extra[f'ref_{f}_Cyp51'] = ''.join(l.strip() for l in open(f'{W}/fungamr/db-v0.6.0/{f}/Cyp51.faa') if not l.startswith('>'))
    tree, msa, rows = build('Cyp51', extra, outgroup='Scer_ERG5_outgroup')
    anchors = {'Cyp51A': 'Afum_AFUA_4G06890', 'Cyp51B': 'Afum_AFUA_7G03740', 'Erg11 (yeast single copy)': 'Scer_ERG11'}
    for r in rows.itertuples():
        leaf = f'{SHORT[r.species]}_{r.gene_id}'
        lab, sup = lineage(tree, leaf, anchors)
        out.append(dict(family='Cyp51', species=r.species, order=r.order, gene_id=r.gene_id, rbh=r.rbh,
                        lineage=lab, clade_bootstrap=sup))
    print(f'Cyp51: {len(msa)} sequences, {msa.get_alignment_length()} columns')
    Phylo.draw_ascii(tree)
    # ---------- FKS
    extra = {'Scer_FKS1': SC['YLR342W'], 'Scer_FKS2_GSC2': SC['YGR032W'], 'Scer_FKS3': SC['YMR306W']}
    tree2, msa2, rows2 = build('Fks', extra)
    anchors2 = {'Fks1/2 (FKS1 lineage)': 'Scer_FKS1', 'Fks3 lineage': 'Scer_FKS3'}
    for r in rows2.itertuples():
        leaf = f'{SHORT[r.species]}_{r.gene_id}'
        lab, sup = lineage(tree2, leaf, anchors2)
        out.append(dict(family='Fks', species=r.species, order=r.order, gene_id=r.gene_id, rbh=r.rbh,
                        lineage=lab, clade_bootstrap=sup))
    print(f'FKS: {len(msa2)} sequences, {msa2.get_alignment_length()} columns')
    Phylo.draw_ascii(tree2)
    O = pd.DataFrame(out); O.to_csv(f'{W}/run/paralog_lineages.csv', index=False)
    pd.set_option('display.width', 200); print(O.to_string(index=False))
