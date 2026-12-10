import os  
import pandas as pd  
import seaborn as sns  
import matplotlib.pyplot as plt  
import argparse  
from scipy.stats import ttest_ind
from itertools import combinations

def main(summary_file, gene_list_file, output_dir):
    # 读取汇总文件，分隔符为制表符
    summary_df = pd.read_csv(summary_file, header=None, sep='\t')
    summary_df.columns = ['Group1', 'Group2', 'Group3', 'GSE', 'ExpressionMatrixPath', 'SampleGroupPath']
    
    # 读取基因列表
    with open(gene_list_file, 'r') as f:
        gene_list = [line.strip() for line in f.readlines()]

    # 创建保存图像的文件夹
    os.makedirs(output_dir, exist_ok=True)
    
    # 设置绘图风格
    sns.set(style="whitegrid")

    # 对于每个基因
    for gene in gene_list:
        # 创建一个新的图形
        plt.figure(figsize=(len(summary_df)*5, 5))
        for idx, row in summary_df.iterrows():
            group1 = row['Group1']
            group2 = row['Group2']
            group3 = row['Group3']
            expr_matrix_path = row['ExpressionMatrixPath']
            sample_group_path = row['SampleGroupPath']

            # 读取表达矩阵和样本分组信息，分隔符为制表符
            expr_df = pd.read_csv(expr_matrix_path, sep='\t', index_col=0)
            group_df = pd.read_csv(sample_group_path, sep='\t', header=None)
            group_df.columns = ['SampleID', 'Phenotype']

            # 只保留第一列和第二列的分组
            group_df = group_df[['SampleID', 'Phenotype']]

            # 过滤只包含 Group1、Group2 和 Group3 的样本
            group_df = group_df[group_df['Phenotype'].isin([group1, group2, group3])]

            # 检查基因是否在表达矩阵中
            if gene not in expr_df.index:
                print(f"基因 {gene} 在表达矩阵 {expr_matrix_path} 中不存在。")
                continue

            # 获取该基因的表达量
            gene_expr = expr_df.loc[gene].to_frame(name='Expression')
            gene_expr.reset_index(inplace=True)
            gene_expr.rename(columns={'index': 'SampleID'}, inplace=True)

            # 合并表达量和样本分组信息
            merged_df = pd.merge(gene_expr, group_df, on='SampleID')

            # 计算两两分组之间的 p 值
            group_labels = [group1, group2, group3]
            comparisons = list(combinations(group_labels, 2))
            p_values = {}
            for (grp1, grp2) in comparisons:
                grp1_expr = merged_df[merged_df['Phenotype'] == grp1]['Expression']
                grp2_expr = merged_df[merged_df['Phenotype'] == grp2]['Expression']
                stat, p_val = ttest_ind(grp1_expr, grp2_expr, equal_var=False)
                p_values[(grp1, grp2)] = p_val

            # 绘制子图
            plt.subplot(1, len(summary_df), idx+1)
            ax = sns.boxplot(x='Phenotype', y='Expression', data=merged_df, palette='Set2', showfliers=False)
            sns.stripplot(x='Phenotype', y='Expression', data=merged_df, color='red', alpha=0.5)

            plt.title(f"{gene} in Dataset{idx+1}", pad=20)  # 调整标题的 pad 参数，增加与图形的距离
            plt.xlabel('')
            plt.ylabel('Expression')

            # 添加两两比较的 p 值到图中
            y_max = merged_df['Expression'].max()
            y_min = merged_df['Expression'].min()
            h = (y_max - y_min) * 0.1  # 组间线段的高度差

            for i, ((grp1, grp2), p_val) in enumerate(p_values.items()):
                x1 = group_labels.index(grp1)
                x2 = group_labels.index(grp2)
                y = y_max + h * (i + 1)

                # 画组间的连线
                plt.plot([x1, x1, x2, x2], [y, y+0.01, y+0.01, y], lw=1.5, c='k')
                # 在连线中间添加 p 值
                plt.text((x1 + x2) * 0.5, y + 0.01, f"p = {p_val:.3e}", ha='center', va='bottom', fontsize=12)

            plt.ylim(y_min, y_max + h * (len(p_values) + 2))  # 调整 y 轴范围

        # 调整整体布局，增加顶部间距
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(os.path.join(output_dir, f"{gene}.png"))
        plt.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='绘制基因表达盒线图和散点图的组合（支持三分组，并添加两两 p 值）')
    parser.add_argument('--summary_file', required=True, help='汇总文件的路径')
    parser.add_argument('--gene_list_file', required=True, help='基因列表文件的路径')
    parser.add_argument('--output_dir', required=True, help='输出图片保存目录')
    args = parser.parse_args()

    main(args.summary_file, args.gene_list_file, args.output_dir)