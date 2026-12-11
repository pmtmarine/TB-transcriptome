# Numerical outputs for Fig 6 and Fig 8

Date: 2026-12-07.

## Fig 8: CD274

- `server_run/fig8_CD274_samples.csv`: CD274 expression data aligned by sample ID.
- `server_run/fig8_test_comparison.csv`: sample sizes, statistics, P values, and confidence intervals for the four comparisons.

| Comparison | P value in figure | Recomputed P |
|---|---:|---:|
| GSE107995, TB / Control | 3.345e-08 | 3.344772807e-08 |
| GSE37250, TB_HIV / HIV | 1.400e-05 | 1.399941742e-05 |
| GSE37250, TB / HIV | 7.362e-06 | 7.361714982e-06 |
| GSE144127, TB / Other_Disease | 4.915e-12 | 4.914622457e-12 |

## Fig 6: RISK6

- `fig6_risk6_auc_comparison.csv`: AUC comparison results.
- `server_run/risk6_TB_Control_scores.csv`, `risk6_TB_LTBI_scores.csv`: per-sample scores.
- `server_run/risk6_function_details.json`: scoring function and gene list.

| Comparison | Input samples | Samples with valid scores | AUC |
|---|---:|---:|---:|
| TB / Control | 456 | 416 | 0.8792634933 |
| TB / LTBI | 582 | 581 | 0.7796740806 |

## Other files
- `collect_fig_audit.py`, `server_run/audit_fig6_fig8.py`: numerical summary scripts.
- `package_manifest.json`, `server_source_manifest.json`, `transfer_and_source_checks.json`, `collection_status.json`: file manifests.
- `supplied_figure_previews/`: figure previews for Figs 6 and 8.
- `source_evidence/`: scoring scripts and box-plot scripts.
