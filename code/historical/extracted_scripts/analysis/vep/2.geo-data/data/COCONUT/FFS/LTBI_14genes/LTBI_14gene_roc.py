import numpy as np  
import pandas as pd  
import matplotlib.pyplot as plt  
from sklearn.metrics import roc_curve, roc_auc_score  
import seaborn as sns  
import argparse  

# 全局变量定义  
GROUP_MAPPING = {  
    'Control': 0,  # 可根据需要修改分组名称  
    'LTBI': 1  
}  

    

def parse_args():  
    parser = argparse.ArgumentParser(description='Calculate score')  
    parser.add_argument('--expr', required=True, help='Path to gene expression matrix')  
    parser.add_argument('--pheno', required=True, help='Path to phenotype file')  
    parser.add_argument('--output', required=True, help='Output directory')  
    return parser.parse_args()  

def calculate_risk6_score(expr_data):  
    """  
    处理可能缺失基因的RISK6计算  
    """  
    # 定义所需基因  
      
    #down_genes = ['GBP5','C1QB','KLF2','ZNF296','DUSP3','ASUN','NEMF','PTPRC','DHX29','GBP6','ARG1','GAS6','CD64 ','BATF2']  
    down_genes = ['HAGH','CNOT4','ING2','UCN','LRRFIP1','NDUFS3','ITPA','NDUFAB1','VDAC1','PRKAA1'] 
    #down_genes = ['ANKRD22', 'DUSP3' , 'GBP5']    
    direction = [1,1,-1,-1,1,-1,-1,-1,-1,1]  
    
    # 创建基因和方向的字典，方便后续使用  
    gene_direction = dict(zip(down_genes, direction))  
    
    # 检查可用基因  
    available_down_genes = [gene for gene in down_genes if gene in expr_data.index]  
    
    # 如果某一类别完全缺失，则报警告  
    if not available_down_genes:  
        raise ValueError("缺失过多基因，无法计算得分")  
    
    # 添加警告信息  
    if len(available_down_genes) < len(down_genes):  
        print(f"警告：使用了部分基因计算得分")  
        print(f"可用的下调基因: {available_down_genes}")  
    
    score = 0  
    for gene_i in available_down_genes:  
        # 根据方向决定加减  
        score = score + (expr_data.loc[gene_i] * gene_direction[gene_i])
        
    return score,available_down_genes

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
    scores,available_down_genes = calculate_risk6_score(gene_expr_df)  
    
    # 转换标签  
    true_labels = sample_group_df.iloc[:, 1].map(GROUP_MAPPING).values  
    
    # 绘制单个基因的表达量密度曲线  
   #plt.figure(figsize=(15, 5))  
   #for i, gene in enumerate(available_down_genes):  
   #    plt.subplot(3, 3, i+1)  
   #    sns.kdeplot(gene_expr_df.loc[gene][true_labels == 0], label=list(GROUP_MAPPING.keys())[0])  
   #    sns.kdeplot(gene_expr_df.loc[gene][true_labels == 1], label=list(GROUP_MAPPING.keys())[1])  
   #    plt.title(gene)  
   #plt.tight_layout()  
   #plt.savefig(f'{args.output}_single_gene_density.png')  
    
    # 绘制得分的密度曲线  
    plt.figure(figsize=(8, 6))  
    sns.kdeplot(scores[true_labels == 0], label=list(GROUP_MAPPING.keys())[0])  
    sns.kdeplot(scores[true_labels == 1], label=list(GROUP_MAPPING.keys())[1])  
    plt.xlabel('Score')  
    plt.ylabel('Density')  
    plt.title('Score Density Plot')  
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
    plt.title('ROC Curve')  
    plt.legend(loc="lower right")  
    plt.savefig(f'{args.output}_roc_curve.png')  

if __name__ == '__main__':  
    main()