"""Step 1: run ResFungi's 7 profiles over the 15 case-study proteomes and compare to Table 1.

Proteins are renamed to their locus tags (from the GFF), and C. albicans tags are converted to the
CGD style used in Table 1 (CAALFM_C503390CA -> C5_03390C_A).
"""
import os
import re, csv, glob, os
import pandas as pd
import pyhmmer

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
SPECIES = {  # accession: (Table 1 name, order)
    'GCF_000182965.3': ('Candida albicans SC5314', 'Saccharomycetales'),
    'GCA_002759435.2': ('Candida auris B8441', 'Saccharomycetales'),
    'GCF_000149245.1': ('Cryptococcus neoformans H99', 'Tremellales'),
    'GCF_000002655.1': ('Aspergillus fumigatus AF293', 'Eurotiales'),
    'GCF_000149615.1': ('Aspergillus terreus NIH2624', 'Eurotiales'),
    'GCF_000820605.1': ('Sporothrix brasiliensis 5110', 'Ophiostomatales'),
    'GCA_000474925.1': ('Sporothrix schenckii ATCC58251', 'Ophiostomatales'),
    'GCF_000150115.1': ('Histoplasma capsulatum G186AR', 'Onygenales'),
    'GCA_000149815.1': ('Coccidioides immitis H538.4', 'Onygenales'),
    'GCA_000150475.2': ('Paracoccidioides brasiliensis Pb03', 'Onygenales'),
    'GCF_000151425.1': ('Trichophyton rubrum CBS 118892', 'Onygenales'),
    'GCF_000151145.1': ('Microsporum canis CBS 113480', 'Onygenales'),
    'GCF_000240135.3': ('Fusarium graminearum PH-1', 'Hypocreales'),
    'GCF_000836275.1': ('Exophiala mesophila CBS 40295', 'Chaetothyriales'),
    'GCF_000836435.1': ('Fonsecaea multimorphosa CBS 102226', 'Chaetothyriales'),
}
PROFILE_TO_DRUG = {'5-fluorocytosine': 'flucytosine', 'Azoles': 'azoles', 'Caspofungin': 'caspofungin',
                   'Fluconazole': 'fluconazole', 'Itraconazole': 'itraconazole',
                   'Micafungin': 'micafungin', 'Voriconazole': 'voriconazole'}

def norm_tag(t):
    m = re.match(r'CAALFM_(C[1-7R])(\d{5})([WC])A$', t)
    return f'{m.group(1)}_{m.group(2)}{m.group(3)}_A' if m else t

def build_fasta():
    out = open(f'{W}/run/case15.faa', 'w'); meta = []
    for acc, (sp, order) in SPECIES.items():
        d = f'{W}/dl/proteomes/{acc}'
        tag = dict(l.rstrip('\r\n').split('\t') for l in open(f'{d}/protein_to_locus.tsv') if '\t' in l)
        name = None
        for l in open(f'{d}/protein.faa'):
            if l.startswith('>'):
                pid = l[1:].split()[0]; desc = l[1:].strip()[len(pid):].strip()
                lt = norm_tag(tag.get(pid, pid))
                name = f'{acc}|{lt}'
                out.write(f'>{name}\n'); meta.append(dict(accession=acc, species=sp, order=order,
                                                         locus_tag=lt, protein_id=pid, ncbi_desc=desc))
            else:
                out.write(l)
    out.close()
    pd.DataFrame(meta).to_csv(f'{W}/run/case15_meta.csv', index=False)

def scan():
    alpha = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(f'{W}/resfungi/ResFungi.hmm') as hf: hmms = list(hf)
    with pyhmmer.easel.SequenceFile(f'{W}/run/case15.faa', digital=True, alphabet=alpha) as sf:
        seqs = sf.read_block()
    rows = []
    for hits in pyhmmer.hmmer.hmmscan(seqs, hmms, E=10, domE=1e6, cpus=0):
        q = hits.query.name; q = q.decode() if isinstance(q, bytes) else q
        for h in hits:
            n = h.name.decode() if isinstance(h.name, bytes) else h.name
            rows.append(dict(query=q, profile=n, seq_score=round(h.score, 1),
                             best_dom_score=round(max((x.score for x in h.domains), default=float('nan')), 1),
                             evalue=h.evalue))
    pd.DataFrame(rows).to_csv(f'{W}/run/case15_hits_raw.csv', index=False)
    print(len(seqs), 'proteins;', len(rows), 'raw profile-protein pairs (E<=10)')

if __name__ == '__main__':
    if not os.path.exists(f'{W}/run/case15.faa'): build_fasta()
    scan()
