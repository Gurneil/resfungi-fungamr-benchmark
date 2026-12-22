"""Regenerates the three figures affected by the review, from the repo tables (S1, S3, S6, S7).
Style copied from the repo's figures.py. Usage: python redo_figures.py <tables dir> <out dir>
Changes vs the original figures:
  * profile label: 'Azoles profile' (variant A) or 'Azoles profile (efflux-pump families)' (variant B) instead of '"Azoles" (ABC pumps)'
  * threshold figure: the '(published)' point at >=100/50 uses the paper's 261 Table-1 rows (160/261 = 0.613), not the sweep's 262 rows (161/262 = 0.615)"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
T, O = sys.argv[1], sys.argv[2]
BLUE, ORANGE = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
SEQ = LinearSegmentedColormap.from_list('blue', ['#f4f8fd', '#cce3fd', '#84b9f3', '#338ced', '#2370cd', '#0f4a96'])
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.8,
                     'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
def save(fig, name):
    fig.savefig(f'{O}/{name}.png', dpi=300, bbox_inches='tight'); fig.savefig(f'{O}/{name}.pdf', bbox_inches='tight'); plt.close(fig)
P = pd.read_csv(f'{T}/S3_precision_by_drug_and_order_CI.csv')
S1 = pd.read_csv(f'{T}/S1_261_rows_scored.csv')
BASE = {'caspofungin': 'Caspofungin', 'fluconazole': 'Fluconazole', 'flucytosine': 'Flucytosine', 'itraconazole': 'Itraconazole',
        'micafungin': 'Micafungin', 'voriconazole': 'Voriconazole'}
VARIANTS = {'A_azoles_profile': 'Azoles profile', 'B_azoles_efflux_pumps': 'Azoles profile (efflux-pump families)'}

def dotplot(label, tag):
    LABEL = dict(BASE, azoles=label)
    g = 'drug'
    s = P[(P.grouping == g) & (P.metric == 'strict') & (P.group != 'ALL')].set_index('group')
    l = P[(P.grouping == g) & (P.metric == 'lineage') & (P.group != 'ALL')].set_index('group')
    groups = list(s.sort_values('precision').index)
    fig, ax = plt.subplots(figsize=(6.2, 0.42 * len(groups) + 1.1)); y = np.arange(len(groups))
    for df, off, col, mk, lab in [(s, 0.13, BLUE, 'o', 'Strict ortholog'), (l, -0.13, ORANGE, 's', 'Copy-aware (Cyp51A/B)')]:
        d = df.loc[groups]
        ax.errorbar(d.precision, y + off, xerr=[d.precision - d.ci_low, d.ci_high - d.precision], fmt=mk, color=col, ms=6,
                    elinewidth=1.4, capsize=0, label=lab, markeredgecolor='white', markeredgewidth=0.8)
    allp = P[(P.grouping == g) & (P.metric == 'strict')].query('n==261').precision.iloc[0]
    ax.axvline(allp, color=INK2, lw=0.8, ls=(0, (3, 3))); ax.text(allp, len(groups) - 0.35, f' overall {allp:.2f}', color=INK2, fontsize=8, va='bottom')
    ax.set_yticks(y, [f'{LABEL[x]}  (n={int(s.loc[x, "n"])})' for x in groups]); ax.set_xlim(0, 1.02); ax.set_ylim(-0.6, len(groups) - 0.1)
    ax.set_xlabel('Precision: share of ResFungi rows supported by FungAMR (95% Wilson CI)')
    ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True); ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
    ax.legend(loc='lower right', frameon=False, fontsize=8)
    ax.set_title('Precision by ResFungi profile', loc='left', fontsize=10, fontweight='bold')
    save(fig, f'Precision_by_drug_{tag}')

def heatmap(label, tag):
    LABEL = dict(BASE, azoles=label)
    D = S1.copy(); D['m'] = D.tier_strict != 'none'
    sp_order = D[['species', 'order']].drop_duplicates().sort_values(['order', 'species'])
    drugs = ['flucytosine', 'itraconazole', 'voriconazole', 'fluconazole', 'micafungin', 'caspofungin', 'azoles']
    k = D.pivot_table(index='species', columns='drug', values='m', aggfunc='sum').reindex(index=sp_order.species, columns=drugs)
    n = D.pivot_table(index='species', columns='drug', values='m', aggfunc='size').reindex(index=sp_order.species, columns=drugs)
    frac = k / n
    fig, ax = plt.subplots(figsize=(7.4, 6.4)); im = ax.imshow(frac.values, cmap=SEQ, vmin=0, vmax=1, aspect='auto')
    for i in range(frac.shape[0]):
        for j in range(frac.shape[1]):
            if not np.isnan(n.values[i, j]):
                ax.text(j, i, f'{int(k.values[i, j])}/{int(n.values[i, j])}', ha='center', va='center', fontsize=7.5,
                        color='white' if frac.values[i, j] > 0.6 else INK)
    ax.set_xticks(range(len(drugs)), [LABEL[d] for d in drugs], rotation=35, ha='right')
    ax.set_yticks(range(len(frac)), list(frac.index), fontsize=8)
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
    save(fig, f'Species_by_profile_heatmap_{tag}')

def threshold():
    SW = pd.read_csv(f'{T}/S6_threshold_sweep_precision.csv'); RC = pd.read_csv(f'{T}/S7_threshold_sweep_recall.csv')
    pts = SW[SW.dom_min == SW.seq_min.map(lambda s: 25 if s == 50 else 50)].merge(RC, on=['seq_min', 'dom_min']).sort_values('seq_min')
    pts.loc[pts.seq_min == 100, 'precision'] = round(160 / 261, 3)   # the paper's 261 Table-1 rows
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    ax.plot(pts.recall_high_conf, pts.precision, color=BLUE, lw=2, zorder=1)
    ax.scatter(pts.recall_high_conf, pts.precision, s=48, color=BLUE, edgecolor='white', linewidth=1.5, zorder=2)
    pub = pts[pts.seq_min == 100]
    ax.scatter(pub.recall_high_conf, pub.precision, s=110, facecolor='none', edgecolor=ORANGE, linewidth=2, zorder=3)
    for r in pts.itertuples():
        ax.annotate(f'≥{r.seq_min}/{r.dom_min}' + ('  (published)' if r.seq_min == 100 else ''), (r.recall_high_conf, r.precision),
                    xytext=(7, -3), textcoords='offset points', fontsize=8, color=INK2)
    ax.set_xlabel('Recall of high-confidence FungAMR genes'); ax.set_ylabel('Precision (strict)')
    ax.set_xlim(0.08, 0.27); ax.set_ylim(0.38, 0.86); ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_title('Score thresholds trade precision for recall\n(sequence score / domain score)', loc='left', fontsize=10, fontweight='bold')
    save(fig, 'Threshold_tradeoff_corrected')
    print(pts[['seq_min', 'dom_min', 'precision', 'recall_high_conf']].to_string(index=False))

for tag, lab in VARIANTS.items():
    dotplot(lab, tag); heatmap(lab, tag)
threshold()
