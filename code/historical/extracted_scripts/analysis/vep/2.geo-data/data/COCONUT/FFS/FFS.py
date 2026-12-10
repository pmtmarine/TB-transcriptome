#!/home/software/miniconda3/bin/python3
#********************************************************************
# Author: LiJunjie
# Date: 2024-10-21
# FileName: FFS.py
# Modified: 2026-07-16 - Added bootstrap CI for AUC, improved ROC plotting
#********************************************************************

import pandas as pd
import numpy as np
import argparse
import random
import os
import joblib
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, confusion_matrix, accuracy_score, roc_curve
import matplotlib.pyplot as plt
import warnings
from collections import Counter
warnings.filterwarnings('ignore')

# ============================================================
# 1. 固定所有随机种子（确保可复现）
# ============================================================
random_state = 42
np.random.seed(random_state)
random.seed(random_state)

# ============================================================
# 2. Bootstrap AUC 置信区间计算函数
# ============================================================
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


# ============================================================
# 3. 带置信区间的ROC曲线绘图函数（Training曲线不带CI，Test曲线带CI）
# ============================================================
def plot_roc_curve_with_ci_train_test(y_train, y_train_probs, y_test, y_test_probs,
                                       output_path, title, signature_name="Random Forest",
                                       n_bootstrap=1000, ci_level=0.95):
    """
    绘制带置信区间的ROC曲线
    - Training曲线：只显示主曲线，不带置信带
    - Test曲线：显示主曲线 + 95%置信带
    风格与 LTBI_Control_roc_curve 保持一致
    """
    # ===== 计算Training AUC =====
    train_auc = roc_auc_score(y_train, y_train_probs)
    
    # ===== 计算Test AUC和置信区间 =====
    test_auc_mean, test_auc_median, test_ci_lower, test_ci_upper, test_all_aucs = bootstrap_auc_ci(
        y_test, y_test_probs, n_bootstrap, ci_level
    )
    
    if np.isnan(test_auc_mean):
        test_auc_mean = roc_auc_score(y_test, y_test_probs)
        test_ci_lower = np.nan
        test_ci_upper = np.nan
    
    # ===== 计算ROC曲线 =====
    train_fpr, train_tpr, _ = roc_curve(y_train, y_train_probs, pos_label=1)
    test_fpr, test_tpr, _ = roc_curve(y_test, y_test_probs, pos_label=1)
    
    # ===== 创建图形 =====
    fig, ax = plt.subplots(figsize=(8.5, 7.5))
    
    # ----- 1. 绘制Test置信区间（阴影带） -----
    if len(test_all_aucs) > 0:
        n = len(y_test)
        fpr_grid = np.linspace(0, 1, 100)
        all_tpr_interp = []
        
        n_bootstrap_plot = min(100, len(test_all_aucs))
        np.random.seed(42)
        bootstrap_indices = np.random.choice(len(test_all_aucs), n_bootstrap_plot, replace=False)
        
        for idx in bootstrap_indices:
            indices = np.random.choice(n, n, replace=True)
            y_true_sample = y_test[indices]
            y_pred_sample = y_test_probs[indices]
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
            
            # Test置信带：橙色半透明
            ax.fill_between(fpr_grid, tpr_lower, tpr_upper, 
                            color='darkorange', alpha=0.25, 
                            label='95% CI (Test)')
    
    # ----- 2. 绘制主ROC曲线 -----
    # Training曲线（灰色）
    ax.plot(train_fpr, train_tpr, color='#2B5F8A', lw=2.5, 
            label=f'Training (AUC = {train_auc:.2f})')
    
    # Test曲线（橙色）
    if not np.isnan(test_ci_lower):
        ax.plot(test_fpr, test_tpr, color='darkorange', lw=2.5, 
                label=f'Test (AUC = {test_auc_mean:.2f})')
    else:
        ax.plot(test_fpr, test_tpr, color='darkorange', lw=2.5, 
                label=f'Test (AUC = {test_auc_mean:.2f})')
    
    # ----- 3. 绘制随机对角线 -----
    ax.plot([0, 1], [0, 1], color=(0.7, 0.7, 0.7), lw=1.5, linestyle='--', alpha=0.7)
            # label='Random (AUC = 0.5)', alpha=0.7)
    
    # ----- 4. 设置坐标轴 -----
    ax.set_xlim([-0.02, 1.02])
    ax.set_ylim([-0.02, 1.02])
    ax.set_xlabel('False Positive Rate (FPR)', fontsize=14, fontweight='bold')
    ax.set_ylabel('True Positive Rate (TPR)', fontsize=14, fontweight='bold')
    ax.tick_params(labelsize=12)
    
    # ----- 5. 添加网格线 -----
    ax.grid(True, linestyle=':', alpha=0.4)
    
    # ----- 6. 图例（右下角） -----
    ax.legend(loc='lower right', fontsize=12, frameon=True, edgecolor=(0.7, 0.7, 0.7))
    
    # ----- 7. 添加AUC信息到图内 -----
    if not np.isnan(test_ci_lower) and not np.isnan(test_ci_upper):
        textstr = f'AUC = {test_auc_mean:.2f}\n95% CI: {test_ci_lower:.2f}–{test_ci_upper:.2f}'
    else:
        textstr = f'AUC = {test_auc_mean:.2f}'
    
    props = dict(boxstyle='round', facecolor='white', alpha=0.9, edgecolor=(0.7, 0.7, 0.7))
    ax.text(0.02, 0.88, textstr, transform=ax.transAxes, fontsize=12,
            verticalalignment='top', bbox=props)
    
    # ----- 8. 标题 -----
    ax.set_title(title, fontsize=13, fontweight='bold')
    
    plt.tight_layout()
    plt.savefig(f'{output_path}.pdf', format='pdf', dpi=300, bbox_inches='tight')
    plt.savefig(f'{output_path}.png', format='png', dpi=300, bbox_inches='tight')
    plt.close()
    
    # ===== 打印结果 =====
    print(f"\n========== {signature_name} 签名性能 ==========")
    print(f"Training AUC: {train_auc:.4f}")
    print(f"Test AUC (Bootstrap均值): {test_auc_mean:.4f}")
    if not np.isnan(test_ci_lower):
        print(f"Test 95% CI: [{test_ci_lower:.4f} – {test_ci_upper:.4f}]")
    print(f"Bootstrap重抽样次数: {n_bootstrap}")
    print(f"样本数 (Test): {len(y_test)}")
    print(f"============================================\n")
    
    return train_auc, test_auc_mean, test_ci_lower, test_ci_upper


# ============================================================
# 4. 命令行参数解析
# ============================================================
parser = argparse.ArgumentParser(description='Feature Selection with Random Forest')
parser.add_argument('-e','--expression_file', type=str, required=True, help='Path to the expression data file')
parser.add_argument('-g','--gene_list_file', type=str, required=True, help='Path to the gene list file')
parser.add_argument('-s','--sample_info_file', type=str, required=True, help='Path to the sample information file')
parser.add_argument('-or','--output_roc_curve', type=str, default='roc_curve.pdf', help='Path to save the ROC curve image')
parser.add_argument('-or_ci','--output_roc_curve_ci', type=str, default='roc_curve_with_ci.pdf', help='Path to save the ROC curve with CI')
parser.add_argument('-og','--output_selected_genes', type=str, default='selected_genes_top10.txt', help='Path to save the selected top genes')
parser.add_argument('-o','--output_results_file', type=str, default='results.txt', help='Path to save the printed results')
parser.add_argument('--save_model', type=str, default='trained_rf_model.pkl', help='Path to save the trained model')
parser.add_argument('--save_predictions', type=str, default='test_predictions.npz', help='Path to save test predictions')
parser.add_argument('--load_model', type=str, default=None, help='Path to load a pre-trained model (skip training)')
parser.add_argument('--n_bootstrap', type=int, default=1000, help='Number of bootstrap iterations for CI (default: 1000)')
parser.add_argument('--signature_name', type=str, default='Random Forest', help='Signature name for plot labels')
args = parser.parse_args()

# ============================================================
# 5. 读取输入文件
# ============================================================
print("=" * 60)
print("随机种子:", random_state)
print("=" * 60)

output_file = open(args.output_results_file, 'w')

print("读取表达矩阵...")
expression_data = pd.read_csv(args.expression_file, sep="\t", index_col=0)

# 转置表达矩阵
expression_data = expression_data.transpose()

# 读取基因列表
gene_list = pd.read_csv(args.gene_list_file, header=None)[0].tolist()

# 读取样本信息
sample_info = pd.read_csv(args.sample_info_file, sep="\t", header=None, names=["SampleID", "Phenotype"])

# ============================================================
# 6. 数据预处理
# ============================================================
print("数据预处理...")

common_genes = list(set(expression_data.columns) & set(gene_list))
expression_data = expression_data[common_genes]
print(f"保留基因数: {len(common_genes)}")

common_samples = list(set(expression_data.index) & set(sample_info['SampleID']))
expression_data = expression_data.loc[common_samples]
sample_info = sample_info[sample_info['SampleID'].isin(common_samples)]

expression_data = expression_data.sort_index()
sample_info = sample_info.set_index('SampleID').loc[expression_data.index]

output_file.write("Phenotype 列的唯一值: {}\n".format(sample_info['Phenotype'].unique()))

sample_info['Phenotype'] = sample_info['Phenotype'].astype('category')
sample_info['Label'] = sample_info['Phenotype'].cat.codes

# ============================================================
# 7. 数据划分
# ============================================================
X = expression_data.values
y = sample_info['Label'].values

output_file.write("整体数据集中每个类别的样本数量: {}\n".format(Counter(y)))

# ============================================================
# 8. 检查是否加载已有模型
# ============================================================
if args.load_model and os.path.exists(args.load_model):
    print(f"加载已有模型: {args.load_model}")
    clf_selected = joblib.load(args.load_model)
    
    # 重新划分数据
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.3, random_state=random_state, stratify=y)
    
else:
    # ============================================================
    # 9. 划分训练集和测试集
    # ============================================================
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.3, random_state=random_state, stratify=y)
    
    output_file.write("训练集中每个类别的样本数量: {}\n".format(Counter(y_train)))
    
    # ============================================================
    # 10. 特征选择 - 随机森林重要性评估
    # ============================================================
    print("训练随机森林进行特征选择...")
    clf = RandomForestClassifier(n_estimators=100, random_state=random_state)
    clf.fit(X_train, y_train)
    
    feature_importances = clf.feature_importances_
    features = np.array(common_genes)
    
    # 选择特征重要性最高的前3个基因
    top_n = 3
    indices = np.argsort(feature_importances)[::-1]
    top_features = features[indices][:top_n]
    top_importances = feature_importances[indices][:top_n]
    
    output_file.write(f"最重要的前{top_n}个基因及其重要性:\n")
    for i, (gene, importance) in enumerate(zip(top_features, top_importances), 1):
        output_file.write(f"{i}. {gene}: {importance:.4f}\n")
    
    # ============================================================
    # 11. 使用选定的特征重新训练模型
    # ============================================================
    X_train_selected = X_train[:, indices[:top_n]]
    X_test_selected = X_test[:, indices[:top_n]]
    
    clf_selected = RandomForestClassifier(n_estimators=100, random_state=random_state)
    clf_selected.fit(X_train_selected, y_train)
    
    # ============================================================
    # 12. 保存训练好的模型
    # ============================================================
    joblib.dump(clf_selected, args.save_model)
    print(f"模型已保存: {args.save_model}")
    
    # 保存特征选择信息
    feature_info = {
        'top_features': top_features.tolist(),
        'top_importances': top_importances.tolist(),
        'indices': indices[:top_n].tolist(),
        'random_state': random_state
    }
    joblib.dump(feature_info, args.save_model.replace('.pkl', '_feature_info.pkl'))
    print(f"特征信息已保存: {args.save_model.replace('.pkl', '_feature_info.pkl')}")

# ============================================================
# 13. 模型评估
# ============================================================
def evaluate_model(clf, X, y, dataset_name):
    y_pred = clf.predict(X)
    y_prob = clf.predict_proba(X)[:, 1]
    auc = roc_auc_score(y, y_prob)
    acc = accuracy_score(y, y_pred)
    cm = confusion_matrix(y, y_pred)
    output_file.write(f"\n{dataset_name} 集结果:\n")
    output_file.write(f"AUC: {auc:.4f}\n")
    output_file.write(f"准确率: {acc:.4f}\n")
    output_file.write("混淆矩阵:\n")
    output_file.write(f"{cm}\n")
    return auc, acc, cm, y_prob

# 评估训练集
train_auc, train_acc, train_cm, train_probs = evaluate_model(
    clf_selected, X_train_selected, y_train, "训练")

# 评估测试集
test_auc, test_acc, test_cm, test_probs = evaluate_model(
    clf_selected, X_test_selected, y_test, "测试")

# ============================================================
# 14. 计算训练集和测试集AUC的Bootstrap置信区间
# ============================================================
print("\n计算测试集AUC的Bootstrap置信区间...")
test_auc_mean, test_auc_median, test_ci_lower, test_ci_upper, all_aucs = bootstrap_auc_ci(
    y_test, test_probs, n_bootstrap=args.n_bootstrap, ci_level=0.95
)

output_file.write(f"\n测试集AUC Bootstrap置信区间:\n")
output_file.write(f"AUC (Bootstrap均值): {test_auc_mean:.4f}\n")
if not np.isnan(test_ci_lower):
    output_file.write(f"95% CI: [{test_ci_lower:.4f} - {test_ci_upper:.4f}]\n")
output_file.write(f"Bootstrap迭代次数: {args.n_bootstrap}\n")

print(f"测试集AUC (Bootstrap均值): {test_auc_mean:.4f}")
if not np.isnan(test_ci_lower):
    print(f"95% CI: [{test_ci_lower:.4f} - {test_ci_upper:.4f}]")

# ============================================================
# 15. 保存预测结果
# ============================================================
np.savez(args.save_predictions,
         y_test=y_test,
         y_test_probs=test_probs,
         y_train=y_train,
         y_train_probs=train_probs,
         train_auc=train_auc,
         test_auc=test_auc,
         test_auc_bootstrap_mean=test_auc_mean,
         test_ci_lower=test_ci_lower,
         test_ci_upper=test_ci_upper,
         random_state=random_state)
print(f"预测结果已保存: {args.save_predictions}")

# ============================================================
# 16. 绘制原版ROC曲线（不带CI）
# ============================================================
def plot_roc_curve_from_probs(y_true, y_prob, label, color=None):
    fpr, tpr, _ = roc_curve(y_true, y_prob)
    auc = roc_auc_score(y_true, y_prob)
    if color:
        plt.plot(fpr, tpr, label=f'{label} (AUC = {auc:.3f})', color=color, lw=2)
    else:
        plt.plot(fpr, tpr, label=f'{label} (AUC = {auc:.3f})', lw=2)
    return fpr, tpr

plt.figure(figsize=(8, 6))
plot_roc_curve_from_probs(y_train, train_probs, 'Training', '#2B5F8A')
plot_roc_curve_from_probs(y_test, test_probs, 'Test', '#D95F02')
plt.plot([0, 1], [0, 1], 'k--', label='Random (AUC = 0.5)', alpha=0.7)
plt.title('ROC Curve')
plt.xlabel('False Positive Rate (FPR)')
plt.ylabel('True Positive Rate (TPR)')
plt.legend(loc='lower right')
plt.grid(True, linestyle=':', alpha=0.4)
plt.savefig(args.output_roc_curve, format='pdf', dpi=300, bbox_inches='tight')
plt.close()
print(f"ROC曲线已保存: {args.output_roc_curve}")

# ============================================================
# 17. 绘制带置信区间的ROC曲线（Training不带CI，Test带CI）
# ============================================================
plot_roc_curve_with_ci_train_test(
    y_train, train_probs,
    y_test, test_probs,
    args.output_roc_curve_ci.replace('.pdf', ''),
    #f'ROC Curve with 95% CI ({args.signature_name})',
    f'ROC Curve',
    signature_name=args.signature_name,
    n_bootstrap=args.n_bootstrap,
    ci_level=0.95
)

# ============================================================
# 18. 保存选定的基因列表
# ============================================================
pd.Series(top_features).to_csv(args.output_selected_genes, index=False, header=False)
print(f"选定基因已保存: {args.output_selected_genes}")

# ============================================================
# 19. 关闭结果输出文件
# ============================================================
output_file.close()
print("\n" + "=" * 60)
print("全部完成！结果已保存。")
print("=" * 60)