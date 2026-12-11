# Tuberculosis transcriptomics study: archive of figures, code, and data

Manuscript ID: PONE-D-26-07594  
Compiled: 2026-12-09 (Beijing time)

## Contents
This archive organizes the submission figures, code, inputs, and outputs by figure number. It includes 10 figures (Figs 1–8, S1, and S2). Each figure has its own directory and README.

## How to navigate
1. [Figure–code map](FIGURE_CODE_MAP.md): lists figures, code, inputs, and outputs by figure number.
2. [Code README](code/README.md): scripts and their input/output directories.
3. Per-figure README files: the file list for each figure.

## Directory structure
```text
figures/Fig_01 ... Fig_08, S1, S2/  Figure files, per-figure notes, and reference figures in supplied_20261209/
data/extracted/                     Expression matrices, phenotypes, and data lists
code/checked/                       Fixed-scoring and PCA scripts
code/historical/                    FFS, box-plot, 3gene, RISK6 and other scripts, with figure_inputs/ and figure_outputs/
results/reference/                  Scoring tables, ROC coordinates, and paired-test result tables
tables/historical/                  Supplementary tables
metadata/                           Signature genes, SHA-256 checksums, and file manifests
verification/                       Run outputs and results
tools/verify_archive.py             Archive integrity check
```

## Compressed data files
To keep each file below GitHub's size limit, the large expression matrices are stored as ZIP archives with a `.txt.zip` suffix (e.g. `all_merge_expr.txt.zip`). To use them, unzip each file first:

```bash
# Unzip all compressed matrices in place (Linux/macOS/WSL)
find data -name '*.zip' -exec sh -c 'unzip -o "$1" -d "$(dirname "$1")"' _ {} \;
```

On Windows, extract the `.zip` files with File Explorer or 7-Zip. After extraction, the files recover their original `.txt` names.

## Integrity check
From the archive root, run:
```bash
python tools/verify_archive.py
```
The file manifest is provided in `metadata/SHA256SUMS.txt`. Note that the checksums were computed on the original (uncompressed) files; run the check after extracting the ZIP archives.
