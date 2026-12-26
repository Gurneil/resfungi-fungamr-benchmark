"""Family-level literature classification of the 101 rows unsupported under the strict rule.
Classes are assigned per family (or per named gene), NOT verified gene by gene. Evidence: see deliver/unsupported_hits_family_check.md."""
import os
import pandas as pd
W = os.environ.get('RESFUNGI_WORK', os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'work')))
D = pd.read_csv(f'{W}/run/rows_scored_lineage.csv'); U = D[D.ortho_exact_tier == 'none'].copy()
def cls(r):
    f, g = r.family, r.gene_id
    if g == 'CIHG_05826': return ('D', 'gene-model artefact', 'split fragment of CIHG_05825 (Fks1)')
    if g == 'FGSG_11024': return ('C', 'literature: not a sterol demethylase; limited effect on DMI sensitivity', 'Cyp51C (FgCYP51C): not a sterol 14-alpha-demethylase (Fan et al. 2013, New Phytologist 198:821-835, doi 10.1111/nph.12193); deletion changes sensitivity to some but not all DMIs (Liu et al. 2011, Fungal Genetics and Biology 48:113-123, doi 10.1016/j.fgb.2010.10.004)')
    if f in ('Mdr1', 'Cdr1'): return ('A', 'family-level literature support (overexpression/deletion, not a FungAMR mutation)', 'ABC/MFS transporter azole-resistance evidence in several species (PMC8467326, PMC6811443); species-specific support not verified')
    if f == 'Rta2': return ('A', 'family-level literature support (overexpression/deletion, not a FungAMR mutation)', 'C. albicans Rta2p, calcineurin-dependent fluconazole tolerance (PMC3484117)')
    if f == 'Cox10': return ('A2', 'role documented in A. fumigatus only', 'cox10 deletion and D234A/R243Q mutants: azole multidrug and caspofungin resistance (PMC6983421, PMC9211413); other species inferred')
    if g in ('ATEG_10302', 'CIHG_09980'): return ('B', 'paralog, role uncertain', 'Cyp51B-type: contribution to azole response less clear than Cyp51A (PMC7508596)')
    if f == 'Fks': return ('B', 'paralog, role uncertain', 'non-FKS1 glucan synthase paralogs: no tested link to echinocandin resistance (PMC8244764)')
    return ('E', 'not resolved / not checked', 'no relevant literature found or checked')
c = U.apply(cls, axis=1, result_type='expand'); U[['class', 'class_label', 'basis']] = c
U[['species', 'order', 'drug', 'gene_id', 'family', 'annotation', 'class', 'class_label', 'basis']].to_csv(f'{W}/run/unsupported_rows_classified.csv', index=False)
print(U.groupby(['class', 'class_label']).size()); print(len(U))
