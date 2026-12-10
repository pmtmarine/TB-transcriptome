# Fig_06：签名比较

## 图像
- [Fig 6.tif](./Fig%206.tif)：本图图像文件。
- [ROC 与 95% CI](./supplied_20261209/roc_with_ci/)：6 基因 TB/Control 与 TB/LTBI，KLF2 与 ANKRD22 各自 TB/Control 与 TB/LTBI，共 6 组 PDF/PNG。

## 代码
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/RISK6Gene_ScoreTable/Risk6_score_roc.py`：6 基因评分、ROC/CI 与密度图。
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/3gene/3gene_plot_roc_auc.py`：KLF2/ANKRD22 单基因评分与 ROC/CI。

## 输入与输出
- 基因列表：[figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/) 中 `selected_genes_top10.txt`、`3gene.txt`
- 表达矩阵与表型：[data/extracted/core](../../data/extracted/core/)
- 结果文本：[figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/) 中 `6genes_TB_Control_auc_ci.txt`：AUC 0.88，95% CI [0.85–0.91]，n=416；`6genes_TB_LTBI_auc_ci.txt`：AUC 0.78，95% CI [0.74–0.82]，n=581

共用数据目录：[data/extracted](../../data/extracted/)；签名定义：[fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv)。

返回 [图—代码总表](../../FIGURE_CODE_MAP.md)。
