# Fig_04：LTBI / Control

## 图像
- [Fig 4.tif](./Fig%204.tif)：本图图像文件。
- [ROC 与 95% CI](./supplied_20261209/roc_with_ci/)：`LTBI_Control_roc_with_ci.pdf`、`LTBI_Control_roc_with_ci.png`。
- [箱线图](./supplied_20261209/boxplots/)：`CNOT4.pdf`、`ITPA.pdf`。

## 代码
- `code/historical/original_ml_code/FFS.py`：随机森林建模与带置信区间的 ROC 绘制。
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_2group_gene.py`：两分组基因表达箱线图。
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_expression.sh`：箱线图运行命令。

## 输入与输出
- 基因列表：[figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/) 中 `LTBI_Control.figure4.genes`、`Control_LTBI_plot_import.txt`
- 表达矩阵与表型：[data/extracted/core/COCONUT_3.LTBI.vs.Control](../../data/extracted/core/COCONUT_3.LTBI.vs.Control/)
- 结果文本：[figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/) 中 `LTBI_Control_summary.txt`：Test AUC 0.8365，95% CI [0.7384–0.9170]

共用数据目录：[data/extracted](../../data/extracted/)；签名定义：[fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv)。

返回 [图—代码总表](../../FIGURE_CODE_MAP.md)。
