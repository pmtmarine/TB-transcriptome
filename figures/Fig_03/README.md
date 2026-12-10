# Fig_03：TB / LTBI

## 图像
- [Fig 3.tif](./Fig%203.tif)：本图图像文件。
- [ROC 与 95% CI](./supplied_20261209/roc_with_ci/)：`TB_LTBI_roc_with_ci.pdf`、`TB_LTBI_roc_with_ci.png`。
- [箱线图](./supplied_20261209/boxplots/)：`ANKRD22.pdf`、`CXCR5.pdf`。

## 代码
- `code/historical/original_ml_code/FFS.py`：随机森林建模与带置信区间的 ROC 绘制。
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_2group_gene.py`：两分组基因表达箱线图。
- `code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/plot_expression.sh`：箱线图运行命令。

## 输入与输出
- 基因列表：[figure_inputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_inputs/) 中 `TB_LTBI.figure3.genes`、`LTBI_TB_plot_import.txt`
- 表达矩阵与表型：[data/extracted/core/COCONUT_2.TB.vs.LTBI](../../data/extracted/core/COCONUT_2.TB.vs.LTBI/)
- 结果文本：[figure_outputs](../../code/historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/figure_outputs/) 中 `TB_LTBI_summary.txt`：Test AUC 0.9490，95% CI [0.9124–0.9765]

共用数据目录：[data/extracted](../../data/extracted/)；签名定义：[fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv)。

返回 [图—代码总表](../../FIGURE_CODE_MAP.md)。
