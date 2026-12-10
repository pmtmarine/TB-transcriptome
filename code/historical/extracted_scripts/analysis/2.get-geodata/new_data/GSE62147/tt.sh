#!/bin/bash
#********************************************************************
# Author: LiJunjie
# Date: 2024-11-14
# FileName: tt.sh
# Mail: 2972370617@qq.com
# Description: 
#********************************************************************
set -eo pipefail
# 提取表达矩阵  
awk '/!series_matrix_table_begin/ {flag=1; print; next}  
     /!series_matrix_table_end/ {flag=0}  
     flag' GSE62147_series_matrix.txt > GSE62147_expression_matrix.txt  

echo "表达矩阵已保存到 expression_matrix.txt 文件中。" 
