# Literature check of the 101 unsupported rows (family level, complete)
FungAMR catalogues amino-acid changes, not expression changes or gene deletions, so "unsupported" means "no FungAMR mutation entry
for this drug", not "no role in resistance". Classes are assigned per family or named gene, not verified gene by gene (Table S23).

| Class | Rows | Basis |
|---|---|---|
| A. Family-level literature support, not a FungAMR mutation (Mdr1 39, Cdr1 24, Rta2 1) | 64 | ABC/MFS transporters: C. lusitaniae CDR1 deletion lowers itraconazole/posaconazole MIC 8-fold (PMC8467326); T. rubrum TruMDR3 deletion abolishes voriconazole resistance (PMC6811443); C. albicans Rta2p, calcineurin-dependent fluconazole tolerance (PMC3484117). Support in each individual species not verified |
| A2. Cox10 (all under caspofungin) | 4 | A. fumigatus cox10 deletion and D234A/R243Q mutants are azole multidrug and caspofungin resistant (PMC6983421); other species inferred |
| B. Paralog, role uncertain | 12 | Cyp51B-type ATEG_10302 and CIHG_09980 (6 rows): contribution less clear than Cyp51A (PMC7508596). Non-FKS1 glucan synthases in Candida (6 rows): no tested link to echinocandin resistance (PMC8244764) |
| C. Literature: not a sterol demethylase; limited effect on DMI sensitivity | 3 | F. graminearum FGSG_11024 (one gene, three drugs). Cyp51C (FgCYP51C): not a sterol 14-alpha-demethylase (Fan et al. 2013, New Phytologist 198:821-835, doi 10.1111/nph.12193); deletion changes sensitivity to some but not all DMIs (Liu et al. 2011, Fungal Genetics and Biology 48:113-123, doi 10.1016/j.fgb.2010.10.004) |
| D. Gene-model artefact | 2 | CIHG_05826 is a split fragment of CIHG_05825 (Fks1) |
| E. Not resolved or not checked | 16 | Exophiala/Fonsecaea Cyp51-like (6), Pdr15 (2), Cap1 (1), HapE (1), no family (6): no relevant literature found |

Reading: 160 rows (0.613) are supported by a FungAMR mutation entry. A further 68 (classes A and A2) fall in families with documented
resistance roles that FungAMR does not record; counting them would give at most 228/261 = 0.874, but that extrapolates family-level evidence
to every species and is not a precision estimate. 3 rows (C) are one Cyp51C gene, which is not a sterol demethylase but affects sensitivity to some DMIs, and 2 rows (D) are a gene-model artefact. 28 rows (B, E) are unresolved.
Headline remains 0.613 with precision defined as support by a FungAMR mutation entry.
