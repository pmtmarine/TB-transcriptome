# Figure-to-code map

Figure files, code files, and input/output files are listed by figure number. The README in each figure directory provides the specific paths.

| Figure | Figure file | Code | Inputs and outputs |
|---|---|---|---|
| Fig 1 | `figures/Fig_01/Fig 1.tif` | `code/historical/reference_subset/figures/build_combined_figure1.py` | `data/extracted/`, `metadata/fixed_signature_genes.csv` |
| Fig 2 | `figures/Fig_02/Fig 2.tif`; `supplied_20261209/roc_with_ci/`, `supplied_20261209/boxplots/` | `code/historical/original_ml_code/FFS.py`; `plot_2group_gene.py` | `figure_inputs/TB_Control.figure2.genes`; `figure_outputs/TB_Control_summary.txt` |
| Fig 3 | `figures/Fig_03/Fig 3.tif`; `supplied_20261209/roc_with_ci/`, `supplied_20261209/boxplots/` | `code/historical/original_ml_code/FFS.py`; `plot_2group_gene.py` | `figure_inputs/TB_LTBI.figure3.genes`; `figure_outputs/TB_LTBI_summary.txt` |
| Fig 4 | `figures/Fig_04/Fig 4.tif`; `supplied_20261209/roc_with_ci/`, `supplied_20261209/boxplots/` | `code/historical/original_ml_code/FFS.py`; `plot_2group_gene.py` | `figure_inputs/LTBI_Control.figure4.genes`; `figure_outputs/LTBI_Control_summary.txt` |
| Fig 5 | `figures/Fig_05/Fig 5.tif`; `supplied_20261209/roc_with_ci/`, `supplied_20261209/boxplots/` | `code/historical/original_ml_code/FFS.py`; `plot_2group_gene.py` | `figure_inputs/TB_Control_BCG.figure5.genes`; `figure_outputs/TB_Control_BCG_summary.txt` |
| Fig 6 | `figures/Fig_06/Fig 6.tif`; `supplied_20261209/roc_with_ci/` | `Risk6_score_roc.py`; `3gene_plot_roc_auc.py` | `figure_outputs/6genes_TB_Control_auc_ci.txt`, `6genes_TB_LTBI_auc_ci.txt` |
| Fig 7 | `figures/Fig_07/Fig 7.tif` | `code/checked/fixed_scores_normal_approx.py` | `data/extracted/`, `results/reference/` treatment follow-up result tables |
| Fig 8 | `figures/Fig_08/Fig 8.tiff` | `plot_2group_gene.py` | `figure_inputs/Control_TB_plot_import.txt`; `data/extracted/external/` |
| S1 | `figures/S1/S1 Fig.tiff`; `supplied_20261209/pca_before_after/` | `code/checked/pca_before_after.py` | `data/extracted/core/`; `verification/fixed_scores_20261207/outputs/pca/` |
| S2 | `figures/S2/S2 Fig.tif` | `code/checked/fixed_scores_normal_approx.py` | `results/reference/` fixed-score ROC coordinates and AUC/CI tables |

`figure_inputs/` and `figure_outputs/` are located under `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/`. The scripts `plot_2group_gene.py`, `plot_expression.sh`, `Risk6_score_roc.py`, and `3gene_plot_roc_auc.py` are located in the same FFS directory and its `RISK6Gene_ScoreTable/` and `3gene/` subdirectories.
