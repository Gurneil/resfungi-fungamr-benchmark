"""Compare real ChroQueTas v1.0.1 (proteome mode, run by the user) with the Python reimplementation."""
import os
import glob, os, pandas as pd
W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
R = []
for f in sorted(glob.glob(f'{W}/chroquetas_real/results/*/protein.ChroQueTaS.*.1.tsv')):
    sp = f.split('/')[-2]; g = os.path.basename(f).split('ChroQueTaS.')[1].rsplit('.', 2)[0]
    if open(f).readline().startswith('WARNING'):
        R.append(dict(cqt_species=sp, gene=g, real_positions=None, real_mutations=None, real_skipped_insertion=True)); continue
    t = pd.read_csv(f, sep='\t')
    R.append(dict(cqt_species=sp, gene=g, real_positions=len(t), real_mutations=int((t.Result != 'No mutation').sum()), real_skipped_insertion=False))
R = pd.DataFrame(R)
M = pd.read_csv(f'{W}/run/chroquetas_py_summary.csv'); M = M[M.located.notna()][['cqt_species', 'gene', 'n_positions', 'located', 'best_id']].rename(columns={'n_positions': 'reimpl_positions'})
X = R.merge(M, on=['cqt_species', 'gene'], how='outer', indicator=True)
X.to_csv(f'{W}/run/chroquetas_real_vs_reimplementation.csv', index=False)
ok = X[(X._merge == 'both') & ~X.real_skipped_insertion.astype(bool)]
print(X._merge.value_counts().to_dict(), 'positions agree', (ok.real_positions == ok.reimpl_positions).sum(), 'of', len(ok), 'mutations', R.real_mutations.sum())
