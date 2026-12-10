import numpy as np  
import pandas as pd  
import matplotlib.pyplot as plt  
from sklearn.metrics import roc_curve, roc_auc_score  
import seaborn as sns  
from itertools import combinations  
import os  

# 创建输出目录  
output_dir = 'gene_combination_results'  
if not os.path.exists(output_dir):  
    os.makedirs(output_dir)  

# 读取数据  
gene_expr_df = pd.read_csv('/home/public/tb/2.get-geodata/new_data/GSE37250/GSE37250_split_gene_matrix.txt', sep='\t', index_col=0)  
sample_group_df = pd.read_csv('/home/public/tb/2.get-geodata/new_data/GSE37250/pheno_TB_OD.txt', sep='\t')  

# 打印初始信息  
print("原始表达矩阵形状:", gene_expr_df.shape)  
print("原始分组数据形状:", sample_group_df.shape)  

# 样本对齐  
common_samples = list(set(gene_expr_df.columns) & set(sample_group_df.iloc[:, 0]))  
gene_expr_df = gene_expr_df[common_samples]  
sample_group_df = sample_group_df[sample_group_df.iloc[:, 0].isin(common_samples)]  
sample_group_df = sample_group_df.set_index(sample_group_df.columns[0]).reindex(common_samples).reset_index()  

print("对齐后表达矩阵形状:", gene_expr_df.shape)  
print("对齐后分组数据形状:", sample_group_df.shape)  

# 将字符串组别转换为二进制标签  
group_mapping = {'Other_Disease': 0, 'TB': 1}  
true_labels = sample_group_df.iloc[:, 1].map(group_mapping)  

# 处理缺失的标签  
valid_samples = ~true_labels.isna()  
true_labels = true_labels[valid_samples]  
gene_expr_df = gene_expr_df[gene_expr_df.columns[valid_samples]]  

print("处理缺失标签后的表达矩阵形状:", gene_expr_df.shape)  
print("处理缺失标签后的标签数量:", len(true_labels))  

# 定义基因及其系数  
gene_coefficients = {  
    'ANKRD22': 1, 'BATF2': 1, 'C2': 1, 'CD274': 1, 'DUSP3': 1,  
    'GBP5': 1, 'GBP6': 1, 'LHFPL2': 1, 'MYOF': 1, 'SERPING1': 1,  
    'CXCR5': -1, 'GBP1': 1, 'ID3': -1, 'SMARCD3': 1, 'VAMP5': 1   

}  

# 检查所有需要的基因是否都在数据中  
available_genes = set(gene_expr_df.index)  
required_genes = set(gene_coefficients.keys())  
missing_genes = required_genes - available_genes  

if missing_genes:  
    print("警告：以下基因在数据集中缺失：", missing_genes)  
    # 从gene_coefficients中移除缺失的基因  
    for gene in missing_genes:  
        del gene_coefficients[gene]  

print("可用的基因数量:", len(gene_coefficients))  

# 获取所有3基因组合  
gene_combinations = list(combinations(gene_coefficients.keys(), 3))  
results = []  

for genes in gene_combinations:  
    try:  
        # 计算加权得分  
        scores = sum(gene_expr_df.loc[gene] * gene_coefficients[gene] for gene in genes)  
        
        # 计算AUC  
        auc = roc_auc_score(true_labels, scores)  
        results.append({'genes': genes, 'auc': auc})  
        
        # 生成文件名前缀  
        filename_prefix = '_'.join(genes)  
        
      #  # 绘制单个基因的密度图  
      #  plt.figure(figsize=(15, 5))  
      #  for i, gene in enumerate(genes, 1):  
      #      plt.subplot(1, 3, i)  
      #      sns.kdeplot(gene_expr_df.loc[gene][true_labels == 0], label='Other_Disease')  
      #      sns.kdeplot(gene_expr_df.loc[gene][true_labels == 1], label='TB')  
      #      plt.title(f'{gene} (coef={gene_coefficients[gene]})')  
      #  plt.tight_layout()  
      #  plt.savefig(os.path.join(output_dir, f'TB_OD_{filename_prefix}_density.png'))  
      #  plt.close()  
      #  
      #  # 绘制得分密度图  
      #  plt.figure(figsize=(8, 6))  
      #  sns.kdeplot(scores[true_labels == 0], label='Other_Disease')  
      #  sns.kdeplot(scores[true_labels == 1], label='TB')  
      #  plt.xlabel('Score')  
      #  plt.ylabel('Density')  
      #  plt.title('Score Density Plot')  
      #  plt.legend()  
      #  plt.savefig(os.path.join(output_dir, f'TB_OD_{filename_prefix}_score_density.png'))  
      #  plt.close()  
        
        # 绘制ROC曲线  
        fpr, tpr, _ = roc_curve(true_labels, scores, pos_label=1)  
        plt.figure(figsize=(8, 6))  
        plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'ROC curve (AUC = {auc:.2f})')  
        plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')  
        plt.xlim([0.0, 1.0])  
        plt.ylim([0.0, 1.05])  
        plt.xlabel('False Positive Rate (FPR)')  
        plt.ylabel('True Positive Rate (TPR)')  
        plt.title('TB vs OD ROC Curve')  
        plt.legend(loc="lower right")  
        plt.savefig(os.path.join(output_dir, f'TB_OD_{filename_prefix}_roc.png'))  
        plt.close()  
        
    except Exception as e:  
        print(f"处理基因组合 {genes} 时出错：{str(e)}")  
        continue  

# 将结果排序并保存  
if results:  
    results_df = pd.DataFrame(results)  
    results_df = results_df.sort_values('auc', ascending=False)  
    results_df.to_csv(os.path.join(output_dir, 'TB_OD_combination_results.csv'), index=False)  
    
    # 打印前10个最佳组合  
    print("\nTop 10 gene combinations:")  
    print(results_df.head(10))  
else:  
    print("没有有效的结果生成")