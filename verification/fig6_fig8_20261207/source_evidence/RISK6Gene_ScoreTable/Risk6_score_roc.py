import numpy as np  
import pandas as pd  
import matplotlib.pyplot as plt  
from sklearn.metrics import roc_curve, roc_auc_score  
import seaborn as sns  
import argparse  

# 全局变量定义  
GROUP_MAPPING = {  
    'Control': 0,  # 可根据需要修改分组名称  
    'TB': 1  
}  

# 定义RISK6使用的基因  
UP_GENES = ['GBP2', 'FCGR1B', 'SERPING1']  
DOWN_GENES = ['TUBGCP6', 'TRMT2A', 'SDR39U1']  

def parse_args():  
    parser = argparse.ArgumentParser(description='Calculate RISK6 score')  
    parser.add_argument('--expr', required=True, help='Path to gene expression matrix')  
    parser.add_argument('--pheno', required=True, help='Path to phenotype file')  
    parser.add_argument('--output', required=True, help='Output directory')  
    return parser.parse_args()  

def calculate_risk6_score(expr_data):  
    """  
    处理可能缺失基因的RISK6计算  
    """  
    # 定义所需基因  
    up_genes = ['GBP2', 'FCGR1B', 'SERPING1']  
    down_genes = ['TUBGCP6', 'TRMT2A', 'SDR39U1']  
    
    # 检查可用基因  
    available_up_genes = [gene for gene in up_genes if gene in expr_data.index]  
    available_down_genes = [gene for gene in down_genes if gene in expr_data.index]  
    
    # 如果某一类别完全缺失，则报警告  
    if not available_up_genes or not available_down_genes:  
        raise ValueError("缺失过多基因，无法计算RISK6得分")  
    
    # 对数据进行log2转换(如果数据未转换)  
    expr_data = np.log2(expr_data + 1)  
    
    # 使用可用基因计算平均值  
    up_expr = expr_data.loc[available_up_genes].mean()  
    down_expr = expr_data.loc[available_down_genes].mean()  
    
    # 计算RISK6得分  
    risk6_score = up_expr - down_expr  
    
    # 添加警告信息  
    if len(available_up_genes) < len(up_genes) or len(available_down_genes) < len(down_genes):  
        print(f"警告：使用了部分基因计算RISK6得分")  
        print(f"可用的上调基因: {available_up_genes}")  
        print(f"可用的下调基因: {available_down_genes}")  
    
    return risk6_score,available_up_genes,available_down_genes

def main():  
    args = parse_args()  
    
    # 读取数据  
    gene_expr_df = pd.read_csv(args.expr, sep='\t', index_col=0)  
    sample_group_df = pd.read_csv(args.pheno, sep='\t')  
            
    # 打印原始数据的样本统计  
    print("\n=== 原始数据样本统计 ===")  
    print(f"表达矩阵样本数: {len(gene_expr_df.columns)}")  
    print(f"表型文件样本数: {len(sample_group_df)}")  
    
    print("\n表型数据分组统计:")  
    group_counts = sample_group_df.iloc[:, 1].value_counts()  
    for group, count in group_counts.items():  
        print(f"{group}: {count}样本")  
    # 确保样本一致性  
    common_samples = list(set(gene_expr_df.columns) & set(sample_group_df.iloc[:, 0]))  
    gene_expr_df = gene_expr_df[common_samples]  
    sample_group_df = sample_group_df[sample_group_df.iloc[:, 0].isin(common_samples)]  
    sample_group_df = sample_group_df.set_index(sample_group_df.columns[0]).reindex(common_samples).reset_index()  
    
    # 计算得分  
    scores,available_up_genes,available_down_genes = calculate_risk6_score(gene_expr_df)  
    
    # 转换标签  
    true_labels = sample_group_df.iloc[:, 1].map(GROUP_MAPPING).values  
    
    # 绘制单个基因的表达量密度曲线  
    plt.figure(figsize=(15, 5))  
    for i, gene in enumerate(available_up_genes + available_down_genes):  
        plt.subplot(2, 3, i+1)  
        sns.kdeplot(gene_expr_df.loc[gene][true_labels == 0], label=list(GROUP_MAPPING.keys())[0])  
        sns.kdeplot(gene_expr_df.loc[gene][true_labels == 1], label=list(GROUP_MAPPING.keys())[1])  
        plt.title(gene)  
    plt.tight_layout()  
    plt.savefig(f'{args.output}_single_gene_density.png')  
    
    # 绘制得分的密度曲线  
    plt.figure(figsize=(8, 6))  
    sns.kdeplot(scores[true_labels == 0], label=list(GROUP_MAPPING.keys())[0])  
    sns.kdeplot(scores[true_labels == 1], label=list(GROUP_MAPPING.keys())[1])  
    plt.xlabel('RISK6 Score')  
    plt.ylabel('Density')  
    plt.title('RISK6 Score Density Plot')  
    plt.legend()  
    plt.savefig(f'{args.output}_score_density.png')  
    
    
    valid_mask = ~np.isnan(scores)  
    if np.sum(~valid_mask) > 0:  
        print(f"发现 {np.sum(~valid_mask)} 个NaN值，这些样本将被排除")  
        scores = scores[valid_mask]  
        true_labels = true_labels[valid_mask]  
    # 计算和绘制ROC曲线  
    fpr, tpr, thresholds = roc_curve(true_labels, scores, pos_label=1)  
    auc = roc_auc_score(true_labels, scores)  
    
    plt.figure(figsize=(8, 6))  
    plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'ROC curve (AUC = {auc:.2f})')  
    plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')  
    plt.xlim([0.0, 1.0])  
    plt.ylim([0.0, 1.05])  
    plt.xlabel('False Positive Rate (FPR)')  
    plt.ylabel('True Positive Rate (TPR)')  
    plt.title('TB Control ROC Curve')  
    plt.legend(loc="lower right")  
    plt.savefig(f'{args.output}_roc_curve.pdf',format="pdf")  

if __name__ == '__main__':  
    main()