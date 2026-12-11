# Code, inputs, and outputs

## Fixed-scoring and PCA scripts
In the `checked/` directory:
- `fixed_scores_normal_approx.py`: fixed scoring, ROC analysis, and paired tests.
- `fixed_scores_exact.py`: exact paired tests.
- `pca_before_after.py`: PCA plots of matrices before and after correction.

Dependencies are listed in `requirements-checked.txt`.

## Figure-related scripts
`historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/` and its subdirectories:
- `FFS.py` (in two locations: `FFS/` and `historical/original_ml_code/`): random forest modeling and ROC plotting with confidence intervals.
- `plot_2group_gene.py`, `plot_expression.sh`: two-group gene expression box plots and the commands to run them.
- `3gene/3gene_plot_roc_auc.py`: single-gene (KLF2/ANKRD22) scoring and ROC/CI.
- `RISK6Gene_ScoreTable/Risk6_score_roc.py`: six-gene scoring, ROC/CI, and density plots.
- `figure_inputs/`: signature lists for four groups (`.figureN.genes`), `selected_genes_top10.txt`, box-plot grouping and gene lists.
- `figure_outputs/`: summary text files for four groups and two six-gene AUC–CI text files.

## Other code
- `historical/reference_subset/figures/`: figure assembly scripts.
- `historical/screening/`: differential screening scripts.
- `historical/original_ml_code/`: modeling scripts, gene lists, and result text files.

For the correspondence by figure number, see the root-level [Figure-to-code map](../FIGURE_CODE_MAP.md).
