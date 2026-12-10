# 结核转录组论文：投稿图与代码归档

论文编号：PONE-D-26-07594  
整理日期：2026-12-09（北京时间）

## 内容
本目录按图号组织投稿图、代码、输入与输出文件，共 10 张图（Fig 1–8、S1、S2）。每张图有独立目录和说明。

## 查找方式
1. [图—代码对应表](FIGURE_CODE_MAP.md)：按图号列出图像、代码、输入与输出文件。
2. [代码说明](code/README.md)：脚本与输入输出目录。
3. 各图目录 README：该图的文件清单。

## 目录
```text
figures/Fig_01 ... Fig_08, S1, S2/  图像文件、逐图说明与 supplied_20261209/ 参考图
data/extracted/                     表达矩阵、表型与数据列表
code/checked/                       固定评分与 PCA 脚本
code/historical/                    FFS、箱线图、3gene、RISK6 等脚本及 figure_inputs/、figure_outputs/
results/reference/                  评分表、ROC 坐标与配对检验结果表
tables/historical/                  补充表
metadata/                           签名基因、SHA-256 与文件清单
verification/                       运行结果与输出
tools/verify_archive.py             文件完整性检查
```

## 完整性检查
在归档根目录执行：
```bash
python tools/verify_archive.py
```
文件清单见 `metadata/SHA256SUMS.txt`。
