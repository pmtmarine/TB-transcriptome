# Fig_03: TB / LTBI

## Figure
- [Fig 3.tif](./Fig%203.tif): figure file for this panel.
- [ROC and 95% CI](./supplied_20261209/roc_with_ci/): `TB_LTBI_roc_with_ci.pdf`, `TB_LTBI_roc_with_ci.png`.
- [Box plots](./supplied_20261209/boxplots/): `ANKRD22.pdf`, `CXCR5.pdf`.

## Code
- `code/historical/original_ml_code/FFS.py`: random forest modeling and ROC plotting with confidence intervals.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_2group_gene.py`: two-group gene expression box plots.
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_expression.sh`: commands to generate the box plots.

## Inputs and outputs
- Gene lists: `TB_LTBI.figure3.genes` and `LTBI_TB_plot_import.txt` in [figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/)
- Expression matrix and phenotypes: [data/extracted/core/COCONUT_2.TB.vs.LTBI](../../data/extracted/core/COCONUT_2.TB.vs.LTBI/)
- Result text: `TB_LTBI_summary.txt` in [figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/): test AUC 0.9490, 95% CI [0.9124–0.9765]

Shared data directory: [data/extracted](../../data/extracted/); signature definitions: [fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv).

Back to the [Figure-to-code map](../../FIGURE_CODE_MAP.md).
