#!/bin/bash
#********************************************************************
# Author: SongZhirui
# Date: 2024-10-17
# FileName: run.sh
# Mail: songzhiruifly@gmail.com
# Description:
#********************************************************************
set -eo pipefail

root=/home/public/tb/2.get-geodata/new_data/
dirname=$(basename $PWD)
group1=$(echo $dirname | awk -F"." '{print $2}')
group2=$(echo $dirname | awk -F"." '{print $4}')
echo $group1 $group2

tail -n +2 data.list | while read geo tb control group;do
    pheno=$root/$geo/pheno.txt
    # 提取相关表型子集
    awk -v group1=$group1 -v group2=$group2 'BEGIN{print "SampleID\tPhenotype"}{if($2==group1||$2==group2)print}' $pheno > $geo.pheno.txt
    # 提取相关样本的基因表达矩阵
    python3 extract_expr.py $geo.pheno.txt $root/$geo/${geo}_corrected_gene_matrix.txt $geo.expr.txt
done
echo CMD: bash $0 $*
