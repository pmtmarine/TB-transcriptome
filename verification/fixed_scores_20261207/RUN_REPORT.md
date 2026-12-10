# 固定评分与 PCA 运行输出

运行日期：2026-12-07。

## 脚本
- `fixed_scores_normal_approx.py`：固定评分、ROC 与配对检验。
- `fixed_scores_exact.py`：精确配对检验。
- `pca_before_after.py`：处理前后矩阵的 PCA 绘图。

## 环境
Python 3.10.12、NumPy 1.26.4、pandas 2.2.3、Matplotlib 3.8.4。

## 输出
- `outputs/normal_approx/`、`outputs/exact/`：评分表、ROC 坐标与配对检验结果 CSV。
- `outputs/pca/`：PCA 图 `Supplementary_Figure_S1_PCA_before_after_COCONUT.png`。

## 固定评分结果

| 比较 | 人数 | AUC | 95% CI |
|---|---:|---:|---|
| TB_vs_Control_10gene_fixed_score | 456 | 0.8713167 | 0.8359977–0.9045576 |
| TB_vs_LTBI_10gene_fixed_score | 582 | 0.9138402 | 0.8862790–0.9382976 |
| LTBI_vs_Control_10gene_fixed_score | 277 | 0.7607381 | 0.7035013–0.8151850 |
| TB_vs_Control_3gene_fixed_score | 456 | 0.8495851 | 0.8112768–0.8845781 |
| TB_vs_LTBI_3gene_fixed_score | 582 | 0.8961135 | 0.8631649–0.9251149 |

## 附件
- `input_checks.json`：输入文件清单与哈希
- `environment.json`：运行环境与版本
- `run_status.json`：命令、耗时与输出文件哈希
- `comparison_report.json`：结果比较
- `newline_comparison.json`：换行符比较
- `logs/`、`console.log`：运行日志
- `scripts/`：运行脚本；`server_run.py`、`launch_server.sh`：运行入口
