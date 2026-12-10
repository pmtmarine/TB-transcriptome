#!/home/software/miniconda3/bin/python3
#********************************************************************
#Author: LiJunjie
#Date: 2024-11-07
#FileName: plot_roc_auc.py
import numpy as np  
import pandas as pd  
import matplotlib.pyplot as plt  
from sklearn.metrics import roc_curve, roc_auc_score  

def plot_roc_curve(gene_exp_path, sample_info_path, output_path):  
    """  
    绘制 ROC 曲线并保存输出图像。  
    
    参数:  
    gene_exp_path (str): 基因表达矩阵文件路径  
    sample_info_path (str): 样本分组信息文件路径  
    output_path (str): 输出图像的保存路径  
    """  
    # 读取输入数据  
    gene_exp = pd.read_csv(gene_exp_path, sep='\t', index_col=0)  
    sample_info = pd.read_csv(sample_info_path, sep='\t')  

    # 计算样本得分  
    sample_scores = (gene_exp['GBP5'] + gene_exp['DUSP3']) / 2 - gene_exp['KLF2']  

    # 获取真实标签  
    true_labels = sample_info['group'].values  

    # 计算 ROC 曲线和 AUC 值  
    fpr, tpr, thresholds = roc_curve(true_labels, sample_scores)  
    auc = roc_auc_score(true_labels, sample_scores)  

    # 绘制 ROC 曲线  
    plt.figure(figsize=(8, 8))  
    plt.plot(fpr, tpr, color='blue', lw=2, label='ROC curve (AUC = %.2f)' % auc)  
    plt.plot([0, 1], [0, 1], color='gray', lw=2, linestyle='--')  
    plt.xlabel('False Positive Rate (FPR)')  
    plt.ylabel('True Positive Rate (TPR)')  
    plt.title('ROC Curve')  
    plt.legend(loc="lower right")  
    plt.savefig(output_path)  
    plt.close()  

# 示例用法  
plot_roc_curve('gene_exp.txt', 'sample_info.txt', 'roc_curve.png')
