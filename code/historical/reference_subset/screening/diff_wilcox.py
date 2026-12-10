#!/home/software/miniconda3/bin/python3
#********************************************************************
#Author: LiJunjie
#Date: 2024-08-27
#FileName: diff_wilcox.py
import click  
from scipy import stats  
import numpy as np  
from sklearn.metrics import roc_auc_score  
from sklearn.utils import resample  
import numpy as np  
import pandas as pd  

def get_auc(y_true, y_pred_proba):
    auc = roc_auc_score(y_true, y_pred_proba)
    n_bootstraps = 1000
    rng_seed = 2024
    rng = np.random.RandomState(rng_seed)

    auc_scores = list()
    #for i in range(n_bootstraps):
    #    X_boot, y_boot = resample(y_pred_proba, y_true, random_state=rng)
    #    auc_scores.append(roc_auc_score(y_boot, X_boot))
    #auc_scores = np.array(auc_scores)
    #low = np.percentile(auc_scores, 2.5)
    #high = np.percentile(auc_scores, 97.5)
    # 对于预测方向相反的，直接取反
    if auc < 1 - auc:
        auc = 1 - auc
        #low = 1 - high
        #high = 1 - low
    return f"{auc:.3f}"
    #return f"{auc:.3f}({low:.3f}-{high:.3f})"

def parse_pheno(phenotype_file, controls, cases):
    with open(phenotype_file, 'r') as f:
        lines = f.readlines()
    phenotype_dict = {
        'control':list(),
        'case':list()
    }
    for line in lines:
        line = line.strip('\n').split('\t')
        sample = line[0]
        phenotype = line[1]
        if phenotype in controls:
            phenotype_dict['control'].append(sample)
        elif phenotype in cases:
            phenotype_dict['case'].append(sample)

    return phenotype_dict

def str2value(str_value):
    try:
        value = float(str_value)
    except ValueError:
        value = None
    return value

@click.command()  
@click.option('-i', '--input_file', help='输入甲基化矩阵文件路径', type=click.Path(exists=True), required=True)  
@click.option('-o', '--output_file', help='输出差异分析文件路径', type=click.Path(), required=True)  
@click.option('-c', '--control_group', help='对照组样本名称，如果有多个分组使用+连接', type=str, required=True)  
@click.option('-t', '--test_group', help='测试组样本名称，如果有多个分组使用+连接', type=str, required=True)  
@click.option('-m', '--min_count', help='每个分组中纳入的最小样本计数阈值，default=10', type=int, default=10)  
@click.option('-p', '--phenotype', help='样本表型文件路径', type=click.Path(exists=True), required=True)  
def main(input_file, output_file, control_group, test_group, min_count, phenotype):  
    test_group_list = test_group.split('+')  
    control_group_list = control_group.split('+')  
    # 读取表型文件  
    phenotype_df = parse_pheno(phenotype, controls=control_group_list, cases=test_group_list)  
    # 读取甲基化矩阵文件  
    results = []  
    with open(input_file, 'r') as f:  
        header = f.readline().strip('\n').split('\t')  
        idx_case = [i for i, x in enumerate(header) if x in phenotype_df['case']]  
        idx_control = [i for i, x in enumerate(header) if x in phenotype_df['control']]  
        
        for line in f:  
            line = line.strip('\n').split('\t')  
            probe_id = line[0]  
            # 提取甲基化值  
            control_values = [str2value(line[i]) for i in idx_control]  
            control_values = [x for x in control_values if x is not None]  

            test_values = [str2value(line[i]) for i in idx_case]  
            test_values = [x for x in test_values if x is not None]  

            # 判断数值非None的样本个数  
            ncontrol = len(control_values)  
            ntest = len(test_values)  
            # 判断是否满足最小计数要求  
            if ncontrol >= min_count and ntest >= min_count:  
                # 进行wilcoxon秩和检验,相当于R中的wilcox.test(x, y, exact=F)  
                statistic, pvalue = stats.mannwhitneyu(control_values, test_values)  
                # 其他指标统计  
                mean_control = np.mean(control_values)  
                mean_test = np.mean(test_values)  
                median_control = np.median(control_values)  
                median_test = np.median(test_values)  
                var_control = np.var(control_values)  
                var_test = np.var(test_values)  
                std_control = np.std(control_values)  
                std_test = np.std(test_values)  
                # 计算AUC  
                y_true = [0] * len(control_values) + [1] * len(test_values)  
                y_pred_proba = np.concatenate([control_values, test_values])  
                if pvalue < .05:  
                    auc = get_auc(y_true, y_pred_proba)  
                else:  
                    auc = "NA"  
                info = [probe_id, control_group, test_group, pvalue, statistic, mean_control, mean_test, median_control, median_test, var_control, var_test, std_control, std_test, ncontrol, ntest, auc]  
            else:  
                info = [probe_id, control_group, test_group, "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", ncontrol, ntest, "NA"]  
            results.append(info)  

    # 将结果转换为DataFrame  
    columns = ["probe_id", "control_group", "test_group", "pvalue", "statistic", "control_mean", "test_mean", "control_median", "test_median", "control_var", "test_var", "control_std", "test_std", "control_n", "test_n", "AUC(95%CI)"]  
    df = pd.DataFrame(results, columns=columns)  

    # 按pvalue降序排列，将"NA"值放在最后  
    df['pvalue'] = pd.to_numeric(df['pvalue'], errors='coerce')  
    df_sorted = df.sort_values(by='pvalue', ascending=True, na_position='last')  

    # 将结果保存到文件  
    df_sorted.to_csv(output_file, sep='\t', index=False)  

if __name__ == '__main__':  
    main()
