# S1：校正前后 PCA

## 图像
- [S1 Fig.tiff](./S1%20Fig.tiff)：本图图像文件。
- [PCA 校正前后参考图](./supplied_20261209/pca_before_after/)：TB/Control、TB/LTBI、LTBI/Control 三对分组，各含 before_coconut 与 after_coconut 两张 PNG。

## 代码
- `code/checked/pca_before_after.py`：对处理前后矩阵做 PCA 并绘图。

## 输入与输出
- 数据：[data/extracted/core](../../data/extracted/core/)
- 输出：[verification/fixed_scores_20261207/outputs/pca](../../verification/fixed_scores_20261207/outputs/pca/)

共用数据目录：[data/extracted](../../data/extracted/)；签名定义：[fixed_signature_genes.csv](../../metadata/fixed_signature_genes.csv)。

返回 [图—代码总表](../../FIGURE_CODE_MAP.md)。
