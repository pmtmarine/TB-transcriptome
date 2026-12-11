# Fig_05: External cohort figure

## Figure
- [Fig 5.tif](./Fig%205.tif): figure file for this panel.
- [ROC and 95% CI](./supplied_20261209/roc_with_ci/): `TB_Control_BCG_roc_with_ci.pdf`, `TB_Control_BCG_roc_with_ci.png`.
- [Box plots](./supplied_20261209/boxplots/): `DUSP3.pdf`, `GBP5.pdf`.

## Code
- `code/historical/original_ml_code/FFS.py`: random forest modeling and ROC plotting with confidence intervals.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_2group_gene.py`: two-group gene expression box plots.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_expression.sh`: commands to generate the box plots.

## Inputs and outputs
- Gene lists: `TB_Control_BCG.figure5.genes`, `BCG.import`, and `BCG.import2` in [figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/)
- Expression matrix and phenotypes: [data/extracted/external/TB_revision_external_files_20260707](../../data/extracted/external/TB_revision_external_files_20260707/)
- Result text: `TB_Control_BCG_summary.txt` in [figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/): test AUC 0.8315, 95% CI [0.6767–0.9667]

Shared data directory: [data/extracted](../../data/extracted/); signature definitions: [fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv).

Back to the [Figure-to-code map](../../FIGURE_CODE_MAP.md).
