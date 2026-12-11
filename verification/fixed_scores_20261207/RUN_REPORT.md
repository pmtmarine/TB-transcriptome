# Fixed-scoring and PCA run outputs

Run date: 2026-12-07.

## Scripts
- `fixed_scores_normal_approx.py`: fixed scoring, ROC analysis, and paired tests.
- `fixed_scores_exact.py`: exact paired tests.
- `pca_before_after.py`: PCA plots of matrices before and after correction.

## Environment
Python 3.10.12, NumPy 1.26.4, pandas 2.2.3, Matplotlib 3.8.4.

## Outputs
- `outputs/normal_approx/`, `outputs/exact/`: scoring tables, ROC coordinates, and paired-test result CSVs.
- `outputs/pca/`: PCA figure `Supplementary_Figure_S1_PCA_before_after_COCONUT.png`.

## Fixed-scoring results

| Comparison | Samples | AUC | 95% CI |
|---|---:|---:|---|
| TB_vs_Control_10gene_fixed_score | 456 | 0.8713167 | 0.8359977–0.9045576 |
| TB_vs_LTBI_10gene_fixed_score | 582 | 0.9138402 | 0.8862790–0.9382976 |
| LTBI_vs_Control_10gene_fixed_score | 277 | 0.7607381 | 0.7035013–0.8151850 |
| TB_vs_Control_3gene_fixed_score | 456 | 0.8495851 | 0.8112768–0.8845781 |
| TB_vs_LTBI_3gene_fixed_score | 582 | 0.8961135 | 0.8631649–0.9251149 |

## Attachments
- `input_checks.json`: input file manifest and hashes.
- `environment.json`: runtime environment and versions.
- `run_status.json`: commands, runtimes, and output file hashes.
- `comparison_report.json`: result comparisons.
- `newline_comparison.json`: newline-character comparison.
