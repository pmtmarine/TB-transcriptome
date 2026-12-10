import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.utils import resample
#import seaborn as sns
import warnings
import sys
warnings.filterwarnings('ignore')
import random
np.random.seed(142)
random.seed(142)

# 颜色常量（RGB元组，兼容所有matplotlib版本）
COLOR_ORANGE = '#D95F02'      # 主橙色
#COLOR_GRAY50 = (0.5, 0.5, 0.5)   # 随机对角线
COLOR_GRAY70 = (0.7, 0.7, 0.7)   # 图例边框
gene_expr_file = sys.argv[1]
sample_group_file = sys.argv[2]
group_vs_name = sys.argv[3]
tmp_name, group1_name, group2_name = group_vs_name.split('_')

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


def plot_roc_curve_with_ci(y_true, y_pred, output_path, title, n_bootstrap=1000):
    """
    绘制带置信区间的ROC曲线（优化版）
    """
    # 计算AUC和置信区间
    auc_mean, auc_median, ci_lower, ci_upper, all_aucs = bootstrap_auc_ci(
        y_true, y_pred, n_bootstrap
    )
    
    if np.isnan(auc_mean):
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
            tpr_lower = np.percentile(tpr_matrix, 2.5, axis=0)
            tpr_upper = np.percentile(tpr_matrix, 97.5, axis=0)
            
            ax.fill_between(fpr_grid, tpr_lower, tpr_upper, 
                            color='darkorange', alpha=0.25, 
                            label='95% CI (Bootstrap)')
    
    # ----- 2. 绘制主ROC曲线 -----
    if not np.isnan(ci_lower):
        label_text = f'ROC curve (AUC = {auc_mean:.2f})'
    else:
        label_text = f'ROC curve (AUC = {auc_mean:.2f})'
    ax.plot(fpr, tpr, color='darkorange', lw=2.5, label=label_text)
    
    # ----- 3. 绘制随机对角线 -----
    ax.plot([0, 1], [0, 1], color=COLOR_GRAY70, lw=1.5, linestyle='--', alpha=0.7)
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
    
    # ----- 8. 标题 -----
    ax.set_title(title, fontsize=13, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(f'{output_path}.pdf', format='pdf', dpi=300, bbox_inches='tight')
    plt.savefig(f'{output_path}.png', format='png', dpi=300, bbox_inches='tight')
    plt.close()
    
    return auc_mean, ci_lower, ci_upper


def main():
    # 读取基因表达矩阵
    gene_expr_df = pd.read_csv(gene_expr_file,
#        '/home/public/tb/vep/2.geo-data/data/COCONUT/2.TB.vs.LTBI/all_merge_expr.txt', 
        sep='\t', index_col=0
    )
    
    # 读取样本分组信息
    sample_group_df = pd.read_csv(sample_group_file,
#        '/home/public/tb/vep/2.geo-data/data/COCONUT/2.TB.vs.LTBI/TB_LTBI.pheno', 
        sep='\t'
    )
    
    print("表达矩阵形状:", gene_expr_df.shape)
    print("分组数据形状:", sample_group_df.shape)
    
    # 确保样本一致
    common_samples = list(set(gene_expr_df.columns) & set(sample_group_df.iloc[:, 0]))
    gene_expr_df = gene_expr_df[common_samples]
    sample_group_df = sample_group_df[sample_group_df.iloc[:, 0].isin(common_samples)]
    sample_group_df = sample_group_df.set_index(sample_group_df.columns[0]).reindex(common_samples).reset_index()
    
    print("对齐后表达矩阵形状:", gene_expr_df.shape)
    print("对齐后分组数据形状:", sample_group_df.shape)
    
    # 将字符串组别转换为二进制标签
    #group_mapping = {'LTBI': 0, 'TB': 1}
    group_mapping = {group2_name: 0, group1_name: 1}
    true_labels = sample_group_df.iloc[:, 1].map(group_mapping).values
    
    # 提取需要的基因表达值
    gbp5 = gene_expr_df.loc['GBP5'].values
    dusp3 = gene_expr_df.loc['DUSP3'].values
    klf2 = gene_expr_df.loc['KLF2'].values
    ANKRD22 = gene_expr_df.loc['ANKRD22'].values
    
    # 计算Sweeney得分: (GBP5 + DUSP3)/2 - KLF2
    scores = (gbp5 + dusp3) / 2 - klf2
    #scores = ANKRD22 + dusp3 + gbp5    


    # 检查NaN值
    valid_mask = ~np.isnan(scores)
    n_nan = np.sum(~valid_mask)
    if n_nan > 0:
        print(f"发现 {n_nan} 个NaN值，这些样本将被排除")
        scores = scores[valid_mask]
        true_labels = true_labels[valid_mask]
    
    print(f"最终样本数: {len(scores)}")
    
    # 检查是否有足够的样本
    if len(np.unique(true_labels)) < 2:
        print("错误：每组至少需要2个样本才能计算AUC")
        return
    
    # 计算AUC和置信区间
    auc_mean, auc_median, ci_lower, ci_upper, all_aucs = bootstrap_auc_ci(
        true_labels, scores, n_bootstrap=1000, ci_level=0.95
    )
    
    print(f"\n========== Sweeney 3-gene 签名性能 ==========")
    #print(f"AUC (点估计): {auc_mean:.4f}")
    print(f"AUC (点估计): {auc_mean}")
    if not np.isnan(ci_lower):
        print(f"95% CI: [{ci_lower:.2f} – {ci_upper:.2f}]")
    else:
        print("95% CI: 无法计算")
    print(f"============================================\n")
    
    # 绘制带置信区间的ROC曲线
    
    plot_roc_curve_with_ci(
        true_labels, 
        scores, 
        f"{group_vs_name}_roc_with_ci",
        f'{group1_name} vs {group2_name} ROC Curve'
    )
    
    # 同时生成简洁版（不带置信带）
    fpr, tpr, _ = roc_curve(true_labels, scores, pos_label=1)
    fig, ax = plt.subplots(figsize=(8, 7))
    
    if not np.isnan(ci_lower):
        label_text = f'Sweeney 3-gene (AUC = {auc_mean:.2f}, 95% CI: {ci_lower:.2f}–{ci_upper:.2f})'
    else:
        label_text = f'Sweeney 3-gene (AUC = {auc_mean:.2f})'
    
    ax.plot(fpr, tpr, color='darkorange', lw=2.5, label=label_text)
    ax.plot([0, 1], [0, 1], color='navy', lw=1.5, linestyle='--', alpha=0.7)
    ax.set_xlim([-0.02, 1.02])
    ax.set_ylim([-0.02, 1.02])
    ax.set_xlabel('False Positive Rate (1 - Specificity)', fontsize=14, fontweight='bold')
    ax.set_ylabel('True Positive Rate (Sensitivity)', fontsize=14, fontweight='bold')
    ax.tick_params(labelsize=12)
    ax.grid(True, linestyle=':', alpha=0.4)
    ax.legend(loc='lower right', fontsize=12, frameon=True, edgecolor=COLOR_GRAY70)
    ax.set_title(f'{group1_name} vs {group2_name} ROC Curve', fontsize=13, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(f"{group_vs_name}_roc.pdf", format='pdf', dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"✓ ROC曲线图已保存: {group_vs_name}_roc_with_ci.pdf")
    print(f"✓ 简洁版ROC曲线已保存: {group_vs_name}_roc.pdf")


if __name__ == '__main__':
    main()
