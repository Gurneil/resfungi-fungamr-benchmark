"""Run ResFungi's 7 HMM profiles against a protein FASTA with pyhmmer (hmmscan-equivalent
bit scores) and write every hit with its full-sequence score and best-domain score."""
import sys, csv
import pyhmmer

hmm_path, fasta_path, out_path = sys.argv[1:4]
alpha = pyhmmer.easel.Alphabet.amino()
with pyhmmer.plan7.HMMFile(hmm_path) as hf:
    hmms = list(hf)
with pyhmmer.easel.SequenceFile(fasta_path, digital=True, alphabet=alpha) as sf:
    seqs = sf.read_block()

rows = []
# hmmscan(queries=sequences, profiles=hmms); report everything, filter later
for hits in pyhmmer.hmmer.hmmscan(seqs, hmms, E=1e6, domE=1e6):
    q = hits.query.name.decode() if isinstance(hits.query.name, bytes) else hits.query.name
    for h in hits:
        prof = h.name.decode() if isinstance(h.name, bytes) else h.name
        best_dom = max((d.score for d in h.domains), default=float('nan'))
        rows.append(dict(query=q, profile=prof, seq_score=round(h.score, 1),
                         best_dom_score=round(best_dom, 1), evalue=h.evalue,
                         n_dom=len(h.domains)))
with open(out_path, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(f'{len(seqs)} sequences, {len(rows)} raw profile-sequence pairs -> {out_path}')
