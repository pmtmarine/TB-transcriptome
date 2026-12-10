import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.utils import resample
import seaborn as sns
import argparse
import warnings
warnings.filterwarnings('ignore')

# 全局变量定义
GROUP_MAPPING = {
    #'Control': 0,
    'LTBI': 0,
    'TB': 1
}

# 定义RISK6使用的基因
UP_GENES = ['GBP2', 'FCGR1B', 'SERPING1']
DOWN_GENES = ['TUBGCP6', 'TRMT2A', 'SDR39U1']

# 颜色常量（RGB元组，兼容所有matplotlib版本）
COLOR_BLUE = '#2B5F8A'      # 主蓝色
COLOR_ORANGE = '#D95F02'    # 主橙色
COLOR_DARKORANGE = 'darkorange'  # ROC曲线颜色
COLOR_GRAY50 = (0.5, 0.5, 0.5)   # 随机对角线
COLOR_GRAY70 = (0.7, 0.7, 0.7)   # 图例边框
COLOR_GRAY80 = (0.8, 0.8, 0.8)   # 图例背景边框


def parse_args():
    parser = argparse.ArgumentParser(description='Calculate RISK6 score with bootstrap CI')
    parser.add_argument('--expr', required=True, help='Path to gene expression matrix')
    parser.add_argument('--pheno', required=True, help='Path to phenotype file')
    parser.add_argument('--output', required=True, help='Output file prefix')
    parser.add_argument('--n_bootstrap', type=int, default=1000, help='Number of bootstrap iterations (default: 1000)')
    parser.add_argument('--ci_level', type=float, default=0.95, help='Confidence interval level (default: 0.95)')
    return parser.parse_args()


def bootstrap_auc_ci(y_true, y_pred, n_bootstrap=1000, ci_level=0.95):
    """
    计算AUC的Bootstrap置信区间
    """
    aucs = []
    n = len(y_true)
    
    for _ in range(n_bootstrap):
        indices = np.random.choice(n, n, replace=True)
        y_true_sample = y_true[indices]
        y_pred_sample = y_pred[indices]
        
        try:
            auc_sample = roc_auc_score(y_true_sample, y_pred_sample)
            aucs.append(auc_sample)
        except:
            continue
    
    if len(aucs) == 0:
        return np.nan, np.nan, np.nan, np.nan, []
    
    auc_mean = np.mean(aucs)
    auc_median = np.median(aucs)
    lower_percentile = (1 - ci_level) / 2 * 100
    upper_percentile = (1 + ci_level) / 2 * 100
    ci_lower = np.percentile(aucs, lower_percentile)
    ci_upper = np.percentile(aucs, upper_percentile)
    
    return auc_mean, auc_median, ci_lower, ci_upper, aucs


def calculate_risk6_score(expr_data):
    """
    处理可能缺失基因的RISK6计算
    """
    up_genes = ['GBP2', 'FCGR1B', 'SERPING1']
    down_genes = ['TUBGCP6', 'TRMT2A', 'SDR39U1']
    
    # 检查可用基因
    available_up_genes = [gene for gene in up_genes if gene in expr_data.index]
    available_down_genes = [gene for gene in down_genes if gene in expr_data.index]
    
    if not available_up_genes or not available_down_genes:
        raise ValueError("缺失过多基因，无法计算RISK6得分")
    
    # 对数据进行log2转换
    expr_data_log2 = np.log2(expr_data + 1)
    
    # 使用可用基因计算平均值
    up_expr = expr_data_log2.loc[available_up_genes].mean()
    down_expr = expr_data_log2.loc[available_down_genes].mean()
    
    # 计算RISK6得分
    risk6_score = up_expr - down_expr
    
    if len(available_up_genes) < len(up_genes) or len(available_down_genes) < len(down_genes):
        print(f"警告：使用了部分基因计算RISK6得分")
        print(f"可用的上调基因: {available_up_genes}")
        print(f"可用的下调基因: {available_down_genes}")
    
    return risk6_score, available_up_genes, available_down_genes, expr_data_log2


def plot_single_gene_density(expr_data_log2, true_labels, available_up_genes, available_down_genes, output_prefix):
    """绘制单个基因的表达量密度曲线"""
    all_genes = available_up_genes + available_down_genes
    n_genes = len(all_genes)
    
    if n_genes == 0:
        print("警告：无可用基因，跳过单基因密度图")
        return
    
    n_cols = min(3, n_genes)
    n_rows = (n_genes + n_cols - 1) // n_cols
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 5 * n_rows))
    
    # 处理axes为1维数组的情况
    if n_genes == 1:
        axes = [axes]
    else:
        axes = axes.flatten()
    
    group_names = list(GROUP_MAPPING.keys())
    colors = [COLOR_BLUE, COLOR_ORANGE]
    
    for i, gene in enumerate(all_genes):
        ax = axes[i]
        gene_values = expr_data_log2.loc[gene].values
        for j, label in enumerate([0, 1]):
            data = gene_values[true_labels == label]
            if len(data) > 1:
                sns.kdeplot(data, label=f'{group_names[j]} (n={len(data)})', 
                           ax=ax, color=colors[j], linewidth=2)
        ax.set_title(gene, fontsize=12, fontweight='bold')
        ax.set_xlabel('Log2 Expression', fontsize=10)
        ax.set_ylabel('Density', fontsize=10)
        ax.legend(fontsize=9)
    
    # 隐藏多余的子图
    for i in range(n_genes, len(axes)):
        axes[i].set_visible(False)
    
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_single_gene_density.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✓ 单基因密度图已保存: {output_prefix}_single_gene_density.png")


def plot_score_density(scores, true_labels, output_prefix, auc_mean, ci_lower, ci_upper):
    """绘制得分的密度曲线"""
    plt.figure(figsize=(8, 6))
    
    group_names = list(GROUP_MAPPING.keys())
    colors = [COLOR_BLUE, COLOR_ORANGE]
    
    for j, label in enumerate([0, 1]):
        data = scores[true_labels == label]
        if len(data) > 1:
            sns.kdeplot(data, label=f'{group_names[j]} (n={len(data)})', 
                       color=colors[j], linewidth=2.5)
    
    plt.xlabel('RISK6 Score', fontsize=14, fontweight='bold')
    plt.ylabel('Density', fontsize=14, fontweight='bold')
    
    if not np.isnan(auc_mean):
        plt.title(f'RISK6 Score Distribution (AUC = {auc_mean:.2f}, 95% CI: {ci_lower:.2f}–{ci_upper:.2f})', 
                  fontsize=12)
    else:
        plt.title('RISK6 Score Distribution', fontsize=12)
    
    # 使用RGB元组，兼容所有版本
    plt.legend(fontsize=12, frameon=True, edgecolor=COLOR_GRAY70)
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_score_density.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✓ 评分密度图已保存: {output_prefix}_score_density.png")


def plot_roc_curve_with_ci(y_true, y_pred, output_prefix, n_bootstrap=1000, ci_level=0.95):
    """
    绘制带置信区间的ROC曲线（优化版）
    """
    # 计算AUC和置信区间
    auc_mean, auc_median, ci_lower, ci_upper, all_aucs = bootstrap_auc_ci(
        y_true, y_pred, n_bootstrap, ci_level
    )
    tmp_name, group1_name, group2_name = output_prefix.split('_')
    if np.isnan(auc_mean):
        print("警告：无法计算AUC置信区间")
        auc_mean = roc_auc_score(y_true, y_pred)
        ci_lower = np.nan
        ci_upper = np.nan
    
    # 计算ROC曲线
    fpr, tpr, thresholds = roc_curve(y_true, y_pred, pos_label=1)
    
    # 创建图形
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    
    # ----- 1. 绘制置信区间（阴影带） -----
    if len(all_aucs) > 0:
        n = len(y_true)
        fpr_grid = np.linspace(0, 1, 100)
        all_tpr_interp = []
        
        n_bootstrap_plot = min(100, len(all_aucs))
        np.random.seed(42)
        bootstrap_indices = np.random.choice(len(all_aucs), n_bootstrap_plot, replace=False)
        
        for idx in bootstrap_indices:
            indices = np.random.choice(n, n, replace=True)
            y_true_sample = y_true[indices]
            y_pred_sample = y_pred[indices]
            try:
                fpr_sample, tpr_sample, _ = roc_curve(y_true_sample, y_pred_sample, pos_label=1)
                tpr_interp = np.interp(fpr_grid, fpr_sample, tpr_sample)
                all_tpr_interp.append(tpr_interp)
            except:
                continue
        
        if all_tpr_interp:
            tpr_matrix = np.array(all_tpr_interp)
            tpr_lower = np.percentile(tpr_matrix, (1 - ci_level) / 2 * 100, axis=0)
            tpr_upper = np.percentile(tpr_matrix, (1 + ci_level) / 2 * 100, axis=0)
            
            ax.fill_between(fpr_grid, tpr_lower, tpr_upper, 
                            color=COLOR_DARKORANGE, alpha=0.25, 
                            label='95% CI (Bootstrap)')
    
    # ----- 2. 绘制主ROC曲线 -----
    ax.plot(fpr, tpr, color=COLOR_DARKORANGE, lw=2.5, 
            label=f'ROC curve (AUC = {auc_mean:.2f})')
    
    # ----- 3. 绘制随机对角线 -----
    ax.plot([0, 1], [0, 1], color=COLOR_GRAY50, lw=1.5, linestyle='--', alpha=0.7)
            #label='Random (AUC = 0.5)', alpha=0.7)
    
    # ----- 4. 设置坐标轴 -----
    ax.set_xlim([-0.02, 1.02])
    ax.set_ylim([-0.02, 1.02])
    ax.set_xlabel('False Positive Rate (FPR)', fontsize=14, fontweight='bold')
    ax.set_ylabel('True Positive Rate (TPR)', fontsize=14, fontweight='bold')
    ax.tick_params(labelsize=12)
    
    # ----- 5. 添加网格线 -----
    ax.grid(True, linestyle=':', alpha=0.4)
    
    # ----- 6. 图例 -----
    ax.legend(loc='lower right', fontsize=12, frameon=True, edgecolor=COLOR_GRAY70)
    
    # ----- 7. 添加AUC信息到图内 -----
    if not np.isnan(ci_lower) and not np.isnan(ci_upper):
        textstr = f'AUC = {auc_mean:.2f}\n95% CI: {ci_lower:.2f}–{ci_upper:.2f}'
    else:
        textstr = f'AUC = {auc_mean:.2f}'
    
    props = dict(boxstyle='round', facecolor='white', alpha=0.9, edgecolor=COLOR_GRAY70)
    ax.text(0.02, 0.88, textstr, transform=ax.transAxes, fontsize=12,
            verticalalignment='top', bbox=props)
    
    ax.set_title(f'{group1_name} vs {group2_name} ROC Curve', fontsize=13, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_roc_curve_with_ci.pdf', format='pdf', dpi=300, bbox_inches='tight')
    plt.savefig(f'{output_prefix}_roc_curve_with_ci.png', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"\n========== RISK6 签名性能 ==========")
    print(f"AUC (点估计): {auc_mean:.2f}")
    if not np.isnan(ci_lower):
        print(f"95% CI: [{ci_lower:.2f} – {ci_upper:.2f}]")
    else:
        print("95% CI: 无法计算")
    print(f"Bootstrap重抽样次数: {n_bootstrap}")
    print(f"样本数: {len(y_true)}")
    print(f"✓ ROC曲线图已保存: {output_prefix}_roc_curve_with_ci.pdf")
    
    return auc_mean, ci_lower, ci_upper


def plot_roc_comparison(y_true, y_pred, output_prefix, n_bootstrap=1000):
    """
    生成简洁版ROC图（不带置信带）
    """
    auc_mean, _, ci_lower, ci_upper, _ = bootstrap_auc_ci(y_true, y_pred, n_bootstrap)
    
    if np.isnan(auc_mean):
        auc_mean = roc_auc_score(y_true, y_pred)
    
    fpr, tpr, _ = roc_curve(y_true, y_pred, pos_label=1)
    
    fig, ax = plt.subplots(figsize=(8, 7))
    
    if not np.isnan(ci_lower):
        ax.plot(fpr, tpr, color=COLOR_ORANGE, lw=2.5, 
                label=f'RISK6 (AUC = {auc_mean:.2f}, 95% CI: {ci_lower:.2f}–{ci_upper:.2f})')
    else:
        ax.plot(fpr, tpr, color=COLOR_ORANGE, lw=2.5, 
                label=f'RISK6 (AUC = {auc_mean:.2f})')
    
    ax.plot([0, 1], [0, 1], color=COLOR_GRAY50, lw=1.5, linestyle='--', alpha=0.7)
    
    ax.set_xlim([-0.02, 1.02])
    ax.set_ylim([-0.02, 1.02])
    ax.set_xlabel('False Positive Rate (1 - Specificity)', fontsize=14, fontweight='bold')
    ax.set_ylabel('True Positive Rate (Sensitivity)', fontsize=14, fontweight='bold')
    ax.tick_params(labelsize=12)
    ax.grid(True, linestyle=':', alpha=0.4)
    ax.legend(loc='lower right', fontsize=12, frameon=True, edgecolor=COLOR_GRAY70)
    
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_roc_curve.pdf', format='pdf', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"✓ 简洁版ROC曲线已保存: {output_prefix}_roc_curve.pdf")


def main():
    args = parse_args()
    
    # 读取数据
    gene_expr_df = pd.read_csv(args.expr, sep='\t', index_col=0)
    sample_group_df = pd.read_csv(args.pheno, sep='\t')
    
    print("\n=== 原始数据样本统计 ===")
    print(f"表达矩阵样本数: {len(gene_expr_df.columns)}")
    print(f"表型文件样本数: {len(sample_group_df)}")
    
    print("\n表型数据分组统计:")
    group_counts = sample_group_df.iloc[:, 1].value_counts()
    for group, count in group_counts.items():
        print(f"  {group}: {count} 样本")
    
    # 确保样本一致性
    sample_ids = sample_group_df.iloc[:, 0].values
    common_samples = list(set(gene_expr_df.columns) & set(sample_ids))
    
    print(f"\n共同样本数: {len(common_samples)}")
    
    # 筛选共同样本
    gene_expr_df = gene_expr_df[common_samples]
    sample_group_df = sample_group_df[sample_group_df.iloc[:, 0].isin(common_samples)]
    sample_group_df = sample_group_df.set_index(sample_group_df.columns[0]).reindex(common_samples).reset_index()
    
    # 计算RISK6得分
    scores, available_up_genes, available_down_genes, expr_data_log2 = calculate_risk6_score(gene_expr_df)
    scores = scores.values
    
    # 转换标签
    true_labels = sample_group_df.iloc[:, 1].map(GROUP_MAPPING).values
    
    # 去除NaN值
    valid_mask = ~np.isnan(scores)
    n_nan = np.sum(~valid_mask)
    if n_nan > 0:
        print(f"发现 {n_nan} 个NaN值，这些样本将被排除")
        scores = scores[valid_mask]
        true_labels = true_labels[valid_mask]
        expr_data_log2 = expr_data_log2.loc[:, valid_mask]
    
    print(f"最终样本数: {len(scores)}")
    
    # 检查是否有足够的样本
    if len(np.unique(true_labels)) < 2:
        print("错误：每组至少需要2个样本才能计算AUC")
        return
    
    # 计算AUC置信区间
    n_bootstrap = args.n_bootstrap
    ci_level = args.ci_level
    auc_mean, auc_median, ci_lower, ci_upper, all_aucs = bootstrap_auc_ci(
        true_labels, scores, n_bootstrap, ci_level
    )
    
    print(f"\n========== RISK6 签名性能 ==========")
    print(f"AUC (点估计): {auc_mean:.2f}")
    if not np.isnan(ci_lower):
        print(f"95% CI: [{ci_lower:.2f} – {ci_upper:.2f}]")
    else:
        print("95% CI: 无法计算")
    print(f"====================================\n")
    
    # 图1：单基因密度图
    plot_single_gene_density(expr_data_log2, true_labels, available_up_genes, available_down_genes, args.output)
    
    # 图2：评分密度图
    plot_score_density(scores, true_labels, args.output, auc_mean, ci_lower, ci_upper)
    
    # 图3：带置信区间的ROC曲线
    plot_roc_curve_with_ci(true_labels, scores, args.output, n_bootstrap, ci_level)
    
    # 图4：简洁版ROC曲线
    plot_roc_comparison(true_labels, scores, args.output, n_bootstrap)
    
    # 保存AUC CI到文件
    with open(f'{args.output}_auc_ci.txt', 'w') as f:
        f.write(f"RISK6 Signature Performance Summary\n")
        f.write(f"====================================\n")
        f.write(f"AUC (mean): {auc_mean:.2f}\n")
        f.write(f"AUC (median): {auc_median:.2f}\n")
        if not np.isnan(ci_lower):
            f.write(f"95% CI: [{ci_lower:.2f} - {ci_upper:.2f}]\n")
        else:
            f.write("95% CI: 无法计算\n")
        f.write(f"Bootstrap iterations: {n_bootstrap}\n")
        f.write(f"Sample size: {len(true_labels)}\n")
        f.write(f"Available up genes: {available_up_genes}\n")
        f.write(f"Available down genes: {available_down_genes}\n")
    
    print(f"✓ AUC CI结果已保存: {args.output}_auc_ci.txt")
    print("\n=== 全部完成 ===")


if __name__ == '__main__':
    main()