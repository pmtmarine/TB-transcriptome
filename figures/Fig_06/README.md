# Fig_06: Signature comparison

## Figure
- [Fig 6.tif](./Fig%206.tif): figure file for this panel.
- [ROC and 95% CI](./supplied_20261209/roc_with_ci/): six-gene TB/Control and TB/LTBI, plus KLF2 and ANKRD22 individual TB/Control and TB/LTBI comparisons — six sets of PDF/PNG files in total.

## Code
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/RISK6Gene_ScoreTable/Risk6_score_roc.py`: six-gene scoring, ROC/CI, and density plots.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/3gene/3gene_plot_roc_auc.py`: single-gene (KLF2/ANKRD22) scoring and ROC/CI.

## Inputs and outputs
- Gene lists: `selected_genes_top10.txt` and `3gene.txt` in [figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/)
- Expression matrices and phenotypes: [data/extracted/core](../../data/extracted/core/)
- Result text: `6genes_TB_Control_auc_ci.txt` in [figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/): AUC 0.88, 95% CI [0.85–0.91], n=416; `6genes_TB_LTBI_auc_ci.txt`: AUC 0.78, 95% CI [0.74–0.82], n=581

Shared data directory: [data/extracted](../../data/extracted/); signature definitions: [fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv).

Back to the [Figure-to-code map](../../FIGURE_CODE_MAP.md).
