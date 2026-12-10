# Fig 6 与 Fig 8 数值输出

日期：2026-12-07。

## Fig 8：CD274

- `server_run/fig8_CD274_samples.csv`：按样本 ID 对齐后的 CD274 表达数据。
- `server_run/fig8_test_comparison.csv`：四组比较的样本数、统计量、P 值与置信区间。

| 比较 | 图中 P | 重算 P |
|---|---:|---:|
| GSE107995，TB / Control | 3.345e-08 | 3.344772807e-08 |
| GSE37250，TB_HIV / HIV | 1.400e-05 | 1.399941742e-05 |
| GSE37250，TB / HIV | 7.362e-06 | 7.361714982e-06 |
| GSE144127，TB / Other_Disease | 4.915e-12 | 4.914622457e-12 |

## Fig 6：RISK6

- `fig6_risk6_auc_comparison.csv`：AUC 比较结果。
- `server_run/risk6_TB_Control_scores.csv`、`risk6_TB_LTBI_scores.csv`：逐样本评分。
- `server_run/risk6_function_details.json`：评分函数与基因列表。

| 比较 | 输入人数 | 有效评分人数 | AUC |
|---|---:|---:|---:|
| TB / Control | 456 | 416 | 0.8792634933 |
| TB / LTBI | 582 | 581 | 0.7796740806 |

## 其他文件
- `collect_fig_audit.py`、`server_run/audit_fig6_fig8.py`：数值汇总脚本。
- `package_manifest.json`、`server_source_manifest.json`、`transfer_and_source_checks.json`、`collection_status.json`：文件清单。
- `supplied_figure_previews/`：图 6、图 8 图像预览。
- `source_evidence/`：评分脚本与箱线图脚本。
