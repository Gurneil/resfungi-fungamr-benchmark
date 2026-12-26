"""Gap 7: manuscript figures (PNG 300 dpi + PDF). Palette: validated slots 1-3 (blue, orange, aqua),
plus a single-hue blue ramp for the heatmap. Marker shape doubles colour for identity."""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from Bio import Phylo

W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work'))); O = f'{W}/deliver/figures'
import os; os.makedirs(O, exist_ok=True)
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
SEQ = LinearSegmentedColormap.from_list('blue', ['#f4f8fd', '#cce3fd', '#84b9f3', '#338ced', '#2370cd', '#0f4a96'])
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.linewidth': 0.8, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})

def save(fig, name):
    fig.savefig(f'{O}/{name}.png', dpi=300, bbox_inches='tight'); fig.savefig(f'{O}/{name}.pdf', bbox_inches='tight'); plt.close(fig)

P = pd.read_csv(f'{W}/run/precision_with_ci.csv')
LABEL = {'azoles': '"Azoles" (ABC pumps)', 'caspofungin': 'Caspofungin', 'fluconazole': 'Fluconazole',
         'flucytosine': 'Flucytosine', 'itraconazole': 'Itraconazole', 'micafungin': 'Micafungin', 'voriconazole': 'Voriconazole'}

def dotplot(grouping, name, title, order=None):
    s = P[(P.grouping == grouping) & (P.metric == 'strict') & (P.group != 'ALL')].set_index('group')
    l = P[(P.grouping == grouping) & (P.metric == 'lineage') & (P.group != 'ALL')].set_index('group')
    groups = order or list(s.sort_values('precision').index)
    fig, ax = plt.subplots(figsize=(6.2, 0.42 * len(groups) + 1.1))
    y = np.arange(len(groups))
    for df, off, col, mk, lab in [(s, 0.13, BLUE, 'o', 'Strict ortholog'), (l, -0.13, ORANGE, 's', 'Copy-aware (Cyp51A/B)')]:
        d = df.loc[groups]
        ax.errorbar(d.precision, y + off, xerr=[d.precision - d.ci_low, d.ci_high - d.precision], fmt=mk, color=col,
                    ms=6, elinewidth=1.4, capsize=0, label=lab, markeredgecolor='white', markeredgewidth=0.8)
    allp = P[(P.grouping == grouping) & (P.metric == 'strict') & (P.group == 'ALL')].precision.iloc[0]
    ax.axvline(allp, color=INK2, lw=0.8, ls=(0, (3, 3)))
    ax.text(allp, len(groups) - 0.35, f' overall {allp:.2f}', color=INK2, fontsize=8, va='bottom')
    labels = [f'{LABEL.get(g, g)}  (n={int(s.loc[g, "n"])})' for g in groups]
    ax.set_yticks(y, labels); ax.set_xlim(0, 1.02); ax.set_ylim(-0.6, len(groups) - 0.1)
    ax.set_xlabel('Precision: share of ResFungi rows supported by FungAMR (95% Wilson CI)')
    ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True); ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.legend(loc='lower right', frameon=False, fontsize=8)
    ax.set_title(title, loc='left', fontsize=10, fontweight='bold')
    save(fig, name)

dotplot('drug', 'Fig1_precision_by_drug', 'Precision by ResFungi profile')
dotplot('order', 'Fig2_precision_by_order', 'Precision by fungal order')

# ---- Fig 3: precision-recall trade-off across thresholds
SW = pd.read_csv(f'{W}/run/threshold_sweep_case15.csv')
RC = pd.read_csv(f'{W}/run/recall_vs_threshold.csv')
pts = SW[SW.dom_min == SW.apply(lambda r: 25 if r.seq_min == 50 else 50, axis=1)].merge(RC, on=['seq_min', 'dom_min'])
fig, ax = plt.subplots(figsize=(5.2, 3.8))
ax.plot(pts.recall_high_conf, pts.precision, color=BLUE, lw=2, zorder=1)
ax.scatter(pts.recall_high_conf, pts.precision, s=48, color=BLUE, edgecolor='white', linewidth=1.5, zorder=2)
pub = pts[pts.seq_min == 100]
ax.scatter(pub.recall_high_conf, pub.precision, s=110, facecolor='none', edgecolor=ORANGE, linewidth=2, zorder=3)
for r in pts.itertuples():
    lab = f'≥{r.seq_min}/{r.dom_min}' + ('  (published)' if r.seq_min == 100 else '')
    ax.annotate(lab, (r.recall_high_conf, r.precision), xytext=(7, -3), textcoords='offset points', fontsize=8, color=INK2)
ax.set_xlabel('Recall of high-confidence FungAMR genes'); ax.set_ylabel('Precision (strict)')
ax.set_xlim(0.08, 0.27); ax.set_ylim(0.38, 0.86); ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.set_title('Score thresholds trade precision for recall\n(sequence score / domain score)', loc='left', fontsize=10, fontweight='bold')
save(fig, 'Fig3_threshold_tradeoff')

# ---- Fig 4: species x profile heatmap (strict)
D = pd.read_csv(f'{W}/run/rows_scored_lineage.csv'); D['m'] = D.ortho_exact_tier != 'none'
sp_order = D[['species', 'order']].drop_duplicates().sort_values(['order', 'species'])
drugs = ['flucytosine', 'itraconazole', 'voriconazole', 'fluconazole', 'micafungin', 'caspofungin', 'azoles']
k = D.pivot_table(index='species', columns='drug', values='m', aggfunc='sum').reindex(index=sp_order.species, columns=drugs)
n = D.pivot_table(index='species', columns='drug', values='m', aggfunc='size').reindex(index=sp_order.species, columns=drugs)
frac = k / n
fig, ax = plt.subplots(figsize=(7.4, 6.4))
im = ax.imshow(frac.values, cmap=SEQ, vmin=0, vmax=1, aspect='auto')
for i in range(frac.shape[0]):
    for j in range(frac.shape[1]):
        if not np.isnan(n.values[i, j]):
            v = frac.values[i, j]
            ax.text(j, i, f'{int(k.values[i, j])}/{int(n.values[i, j])}', ha='center', va='center', fontsize=7.5,
                    color='white' if v > 0.6 else INK)
ax.set_xticks(range(len(drugs)), [LABEL[d] for d in drugs], rotation=35, ha='right')
ax.set_yticks(range(len(frac)), [f'{s}' for s in frac.index], fontsize=8)
prev = None
for i, o in enumerate(sp_order.order):
    if o != prev:
        if prev is not None: ax.axhline(i - 0.5, color='white', lw=2.5)
        ax.text(len(drugs) - 0.4, i - 0.45, o, fontsize=7.5, color=INK2, va='top', ha='left')
    prev = o
ax.set_xticks(np.arange(-.5, len(drugs)), minor=True); ax.tick_params(which='minor', length=0)
for sp in ax.spines.values(): sp.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.22); cb.set_label('Share of rows supported'); cb.outline.set_visible(False)
ax.set_title('Supported / total ResFungi rows by species and profile (strict)', loc='left', fontsize=10, fontweight='bold')
save(fig, 'Fig4_species_by_profile_heatmap')

# ---- Fig 5: recall of core FungAMR genes
T = pd.read_csv(f'{W}/run/recall_truth_table.csv')
core = T[(T.tier == 'high') & (T.n_pubs >= 2)]
fam = core.groupby(['drug_class', 'family']).retrieved.agg(['sum', 'size']).reset_index()
fam['miss'] = fam['size'] - fam['sum']
fam = fam.sort_values(['drug_class', 'sum', 'size'], ascending=[False, True, True])
fig, ax = plt.subplots(figsize=(6.2, 0.36 * len(fam) + 1.1))
y = np.arange(len(fam))
ax.barh(y, fam['sum'], color=BLUE, height=0.62, label='Retrieved by ResFungi')
ax.barh(y, fam['miss'], left=fam['sum'] + 0.25, color='#d9d9d9', height=0.62, label='Present but missed')
for yi, r in zip(y, fam.itertuples()):
    ax.text(r.size + 0.6, yi, f'{r.sum}/{r.size}', va='center', fontsize=8, color=INK2)
ax.set_yticks(y, [f'{r.family}  · {r.drug_class}' for r in fam.itertuples()])
ax.set_xlabel('Genes located in the 15 proteomes'); ax.set_xlim(0, fam['size'].max() + 4)
ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True); ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
ax.legend(loc='lower right', frameon=False, fontsize=8)
ax.set_title('Recall of core FungAMR resistance genes\n(high confidence in ≥2 independent papers)', loc='left', fontsize=10, fontweight='bold')
save(fig, 'Fig5_recall_core_genes')

# ---- Fig 6: ResFungi vs ChroQueTas gene coverage
OV = pd.read_csv(f'{W}/run/chroquetas_overlap.csv')
OV['rf_only'] = OV.resfungi_genes - OV.shared; OV['cq_only'] = OV.chroquetas_genes - OV.shared
OV = OV.sort_values('resfungi_genes')
fig, ax = plt.subplots(figsize=(6.4, 3.6))
y = np.arange(len(OV)); g = 0.3
ax.barh(y, OV.rf_only, color=BLUE, height=0.62, label='ResFungi only')
ax.barh(y, OV.shared, left=OV.rf_only + g, color=AQUA, height=0.62, label='Both')
ax.barh(y, OV.cq_only, left=OV.rf_only + OV.shared + 2 * g, color=ORANGE, height=0.62, label='ChroQueTas panel only')
for yi, r in zip(y, OV.itertuples()):
    ax.text(r.rf_only + r.shared + r.cq_only + 1.0, yi, f'{r.rf_only} · {r.shared} · {r.cq_only}', va='center', fontsize=7.5, color=INK2)
ax.set_yticks(y, OV.species, fontsize=8); ax.set_xlabel('Genes')
ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True); ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
ax.legend(loc='lower right', frameon=False, fontsize=8); ax.set_xlim(0, (OV.resfungi_genes + OV.cq_only).max() + 8)
ax.set_title('Genes covered by ResFungi vs the ChroQueTas panel (8 supported species)', loc='left', fontsize=10, fontweight='bold')
save(fig, 'Fig6_resfungi_vs_chroquetas')

# ---- Fig S1/S2: trees
L = pd.read_csv(f'{W}/run/paralog_lineages.csv')
COL = {'Cyp51A': BLUE, 'Cyp51B': ORANGE, 'Erg11 (yeast single copy)': INK2, 'unassigned': AQUA,
       'Fks1/2 (FKS1 lineage)': BLUE, 'Fks3 lineage': ORANGE}
for fam, name, title in [('Cyp51', 'FigS1_Cyp51_tree', 'Cyp51 gene tree (NJ, BLOSUM62; rooted on yeast ERG5)'),
                         ('Fks', 'FigS2_FKS_tree', 'FKS gene tree (NJ, BLOSUM62; midpoint-rooted)')]:
    tr = Phylo.read(f'{W}/run/tree_{fam}.nwk', 'newick'); tr.ladderize()
    lin = {}
    for r in L[L.family == fam].itertuples():
        for t in tr.get_terminals():
            if t.name.endswith(r.gene_id): lin[t.name] = r.lineage
    for c in tr.find_clades():
        if not c.is_terminal() and c.confidence is not None: c.confidence = int(round(c.confidence))
    fig, ax = plt.subplots(figsize=(7.5, 0.24 * len(tr.get_terminals()) + 1.2))
    def lab(c):
        if not c.is_terminal(): return None
        return c.name + ('' if c.name in lin else '  [reference]')
    Phylo.draw(tr, axes=ax, do_show=False, label_func=lab,
               label_colors=lambda s: COL.get(lin.get(s.split('  [')[0], ''), INK2),
               branch_labels=lambda c: (str(c.confidence) if (not c.is_terminal() and c.confidence and c.confidence >= 50) else None))
    for t in ax.texts: t.set_fontsize(7)
    ax.set_ylabel(''); ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_xlabel('Substitutions per site (approx.)')
    un = 'Cyp51C-like (unresolved)' if fam == 'Cyp51' else 'Candida GSL-type paralogs (outside FKS1 and FKS3)'
    handles = [plt.Line2D([], [], color=COL[k], marker='s', ls='', label=k.replace('unassigned', un))
               for k in COL if k in set(lin.values())]
    ax.legend(handles=handles, loc='lower left', frameon=False, fontsize=7.5)
    ax.set_title(title + '\nbootstrap ≥50 of 100 shown at nodes', loc='left', fontsize=10, fontweight='bold')
    save(fig, name)
print('figures written to', O)
