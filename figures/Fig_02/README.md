# Fig_02: TB / Control

## Figure
- [Fig 2.tif](./Fig%202.tif): figure file for this panel.
- [ROC and 95% CI](./supplied_20261209/roc_with_ci/): `TB_Control_roc_with_ci.pdf`, `TB_Control_roc_with_ci.png`.
- [Box plots](./supplied_20261209/boxplots/): `ANKRD22.pdf`, `BATF2.pdf`.

## Code
- `code/historical/original_ml_code/FFS.py`: random forest modeling and ROC plotting with confidence intervals.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_2group_gene.py`: two-group gene expression box plots.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_expression.sh`: commands to generate the box plots.

## Inputs and outputs
- Gene lists: `TB_Control.figure2.genes` and `Control_TB_plot_import.txt` in [figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/)
- Expression matrix and phenotypes: [data/extracted/core/COCONUT_1.TB.vs.Control](../../data/extracted/core/COCONUT_1.TB.vs.Control/)
- Result text: `TB_Control_summary.txt` in [figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/): test AUC 0.9100, 95% CI [0.8596–0.9505]

Shared data directory: [data/extracted](../../data/extracted/); signature definitions: [fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv).

Back to the [Figure-to-code map](../../FIGURE_CODE_MAP.md).
