# 代码与输入输出

## 固定评分与 PCA 脚本
`checked/` 目录：
- `fixed_scores_normal_approx.py`：固定评分、ROC 与配对检验。
- `fixed_scores_exact.py`：精确配对检验。
- `pca_before_after.py`：处理前后矩阵的 PCA 绘图。

依赖见 `requirements-checked.txt`。

## Figure 相关脚本
`historical/extracted_scripts/analysis/vep/2.geo-data/data/COCONUT/FFS/` 及其子目录：
- `FFS.py`（两处：`FFS/` 与 `historical/original_ml_code/`）：随机森林建模与带置信区间的 ROC 绘制。
- `plot_2group_gene.py`、`plot_expression.sh`：两分组基因表达箱线图及运行命令。
- `3gene/3gene_plot_roc_auc.py`：KLF2/ANKRD22 单基因评分与 ROC/CI。
- `RISK6Gene_ScoreTable/Risk6_score_roc.py`：6 基因评分、ROC/CI 与密度图。
- `figure_inputs/`：四组 `.figureN.genes` 签名列表、`selected_genes_top10.txt`、箱线图分组与基因列表。
- `figure_outputs/`：四组摘要文本与两份 6 基因 AUC-CI 文本。

## 其他代码
- `historical/reference_subset/figures/`：图像组装程序。
- `historical/screening/`：差异筛选脚本。
- `historical/original_ml_code/`：模型程序、基因清单与结果文本。

按图号对应见根目录 [图—代码对应表](../FIGURE_CODE_MAP.md)。
