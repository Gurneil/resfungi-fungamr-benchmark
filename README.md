# ResFungi vs FungAMR benchmark: data, code and figures

## Inputs
- ResFungi.hmm, 7 profiles (github.com/deCarvalho90/ResFungi)
- FungAMR_070425.tsv, 35,792 entries, plus drugs_class.csv (github.com/Landrylab/FungAMR);
  ChroQueTas v1.0.1 bundled FungAMR db v20250811
- 15 proteomes + GFF from NCBI Datasets CLI 18.41.1 (accessions in scripts/reproduce.py). NCBI equivalents
  used where the paper cites other sources: C. auris GCA_002759435.2 (CGD), C. neoformans GCF_000149245.1
  (Ensembl), A. fumigatus GCF_000002655.1 (taxonomy page). All Table 1 gene IDs matched.
- S. cerevisiae S288C proteome (SGD), used only for named reference proteins and tree anchors

## Setup
Install the packages with `pip install -r requirements.txt`. The scripts read and write inside a working directory, by default `work/` next to `scripts/`; set the environment variable `RESFUNGI_WORK` to use another location. Expected layout (inputs are listed under Inputs):

```
work/
  resfungi/ResFungi.hmm
  fungamr_repo/FungAMR_070425.tsv, drugs_class.csv     github.com/Landrylab/FungAMR
  fungamr/db-v0.6.0/<species>/<gene>.faa               ChroQueTas reference proteins (extract FungAMR_db/db-v20250811.tgz from ChroQueTas)
  dl/proteomes/<accession>/protein.faa                 one folder per accession listed in scripts/reproduce.py
  dl/proteomes/<accession>/protein_to_locus.tsv        protein ID <tab> locus tag, built from each genome's GFF
  dl/sgd/sgd_sandbox/orf_trans_all.fasta               S. cerevisiae S288C proteome (SGD)
  chroquetas_real/results/                             raw ChroQueTas output
  run/                                                 intermediate files written by the scripts
  deliver/figures/                                     figure output
```

Run the scripts in the order below; paths are resolved relative to the scripts, so they can be started from any directory. `clustered_stats.py` and `redo_figures.py` take file and folder arguments and run from `tables/` alone. `analyze.py`, `scan.py` and `xref.py` are exploratory scripts outside the pipeline and use paths relative to the working directory.

## Pipeline (scripts/, run in this order)
1. reproduce.py: hmmscan-equivalent search (pyhmmer 0.12.3 / HMMER 3.4); keep sequence score >=100 AND
   best-domain score >=50. Reproduces all 261 Table 1 rows (187 genes) + 1 extra row (ATEG_05362, itraconazole).
2. xref2.py: family assignment by phmmer reciprocal best hit (RBH) to 325 reference proteins.
3. score.py, finalize.py: FungAMR support = single-gene entries with a POSITIVE confidence score for the exact
   drug (single drugs only; "azoles" profile = FungAMR class "Clinical azoles"). Tier by best score:
   high 1-2, medium 3-6, low 7-8 (our grouping, not a FungAMR standard).
4. trees.py, lineage_rescore.py: FAMSA alignment, NJ/BLOSUM62 trees, 100 bootstraps; Cyp51A/B lineage-specific
   evidence ("copy-aware"); CIHG_05826 treated as a split fragment of CIHG_05825.
5. stats2.py: Wilson 95% CIs; chi-square and drug/order-stratified permutation tests (10,000); Holm correction.
6. sweep.py: precision across thresholds. recall.py, recall_score.py: FungAMR genes located in the
   proteomes by RBH (70 of 95 in-scope families have reference sequences) and ResFungi recall.
7. chroquetas_py.py: Python reimplementation of ChroQueTas proteome mode (identity >90%, coverage >75%).
8. figures.py: Fig1-6, FigS1-S2 (PNG 300 dpi + PDF). redo_figures.py then regenerates the profile precision plot, the species-by-profile heatmap and the threshold plot (labels corrected; threshold point at 100/50 uses the paper's 261 rows) from tables S1, S3, S6, S7.
9. clustered_stats.py: gene- and species-clustered bootstrap CIs and cluster-aware permutation tests (10,000 resamples, seed 20261219). Run as: python clustered_stats.py tables/S1_261_rows_scored.csv tables/

## Tables (tables/)
S1 all 261 rows with every matching rule; S2 precision by matching rule; S3 by drug and order with CIs;
S4-S5 tests (Holm); S6-S7 threshold sweeps; S8-S13 recall; S14 Cyp51/FKS lineages (+ .nwk trees);
S15-S17 ChroQueTas comparator; S18 Table 1 as parsed from the paper; S19 raw hmmscan hits; S20 family assignment;
S_clustered_tests.csv and S_clustered_precision_CIs.csv: clustered sensitivity analyses (clustered_stats.py).

## Sensitivity notes
- Including agricultural azoles in the azole class changes no row.
- Strain labels use NIH2624 (*A. terreus*) and PH-1 (*F. graminearum*) in all tables; the ResFungi Table 1 prints "NIH264".
- S6 at the 100/50 cut-off has 262 rows (the extra ATEG_05362 itraconazole hit; 161 supported, precision 0.615); the paper and Fig. 4 use the 261 rows of Table 1 (precision 0.613).
- Unit of analysis: gene-drug row as in Table 1; gene-level results are in S1 (group by species+gene_id).

## Real ChroQueTas run (added)
ChroQueTas v1.0.1 (FungAMR db v20250811) was run in proteome mode (-p, default 90% identity / 75% coverage) on the 8
proteomes in scripts/chroquetas_py.py. Raw output: the per-species folders in the repository root (Aspergillus_fumigatus/, Aspergillus_terreus/, Candida_albicans/, Candidozyma_auris/, Fusarium_graminearum/, Histoplasma_capsulatum/, Trichophyton_rubrum/; Cryptococcus_neoformans/ is inside test_Calb/). Install check: the tool's own C. albicans
test dataset returned Cyp51 A114S and Y257H as documented. Result: 0 mutations in all 8 species; 43 protein-species
screened, 3 skipped by the tool for insertions (Cryptococcus Bck1 and Ran1, Histoplasma Cyp51).
The Python reimplementation (scripts/chroquetas_py.py) matches it exactly: same 43 proteins, identical position counts
for the 40 screened proteins, same 3 skipped (Table S22; scripts/compare_chroquetas_real.py).
Gene-level sensitivity analysis: Table S21 (scripts/gene_level.py).

## Unsupported-row literature check (added)
Family-level classification of the 101 strict-rule unsupported rows: unsupported_hits_family_check.md and Table S23 (scripts/unsupported_classify.py).

## Figure numbering: repository files vs the paper
| Paper | Repository file |
|---|---|
| Figure 1 (precision by profile) | figures/Fig1_precision_by_drug |
| Figure 2 (precision by order) | figures/Fig2_precision_by_order |
| Figure 3 (species by profile heatmap) | figures/Fig4_species_by_profile_heatmap |
| Figure 4 (precision-recall trade-off) | figures/Fig3_threshold_tradeoff |
| Supplementary Fig. S1 (Cyp51 tree) | figures/FigS1_Cyp51_tree |
| Supplementary Fig. S2 (FKS tree) | figures/FigS2_FKS_tree |
| Supplementary Fig. S3 (ResFungi vs ChroQueTas) | figures/Fig6_resfungi_vs_chroquetas |
| Supplementary Fig. S4 (core-gene recall) | figures/Fig5_recall_core_genes |
