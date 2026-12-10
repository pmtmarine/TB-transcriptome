#!/home/software/miniconda3/bin/python3  
#********************************************************************  
# Author: LiJunjie  
# Date: 2024-10-21  
# FileName: FFS.py  

# 导入必要的库  
import pandas as pd  
import numpy as np  
import argparse  
import random  
from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold  
from sklearn.ensemble import RandomForestClassifier  
from sklearn.metrics import roc_auc_score, confusion_matrix, accuracy_score, roc_curve  
import matplotlib.pyplot as plt  
import warnings  
from collections import Counter  
warnings.filterwarnings('ignore')  

# 设置随机种子  
random_state = 42  
np.random.seed(random_state)  
random.seed(random_state)  

# 命令行参数解析  
parser = argparse.ArgumentParser(description='Feature Selection with Random Forest')  
parser.add_argument('-e','--expression_file', type=str, required=True, help='Path to the expression data file')  
parser.add_argument('-g','--gene_list_file', type=str, required=True, help='Path to the gene list file')  
parser.add_argument('-s','--sample_info_file', type=str, required=True, help='Path to the sample information file')  
parser.add_argument('-or','--output_roc_curve', type=str, default='roc_curve.png', help='Path to save the ROC curve image')  
parser.add_argument('-og','--output_selected_genes', type=str, default='selected_genes_top10.txt', help='Path to save the selected top genes')  
parser.add_argument('-o','--output_results_file', type=str, default='results.txt', help='Path to save the printed results')  
args = parser.parse_args()  

# 打开结果输出文件  
output_file = open(args.output_results_file, 'w')  

# 1. 读取输入文件  
expression_file = args.expression_file  
gene_list_file = args.gene_list_file  
sample_info_file = args.sample_info_file  

# 读取基因表达数据  
expression_data = pd.read_csv(expression_file, sep="\t", index_col=0)  

# 转置表达矩阵，使行是样本，列是基因  
expression_data = expression_data.transpose()  

# 读取基因列表  
gene_list = pd.read_csv(gene_list_file, header=None)[0].tolist()  

# 读取样本信息  
sample_info = pd.read_csv(sample_info_file, sep="\t", header=None, names=["SampleID", "Phenotype"])  

# 2. 数据预处理  

# 过滤基因，只保留基因列表中的基因  
common_genes = list(set(expression_data.columns) & set(gene_list))  
expression_data = expression_data[common_genes]  

# 过滤样本，只保留在样本信息中的样本  
common_samples = list(set(expression_data.index) & set(sample_info['SampleID']))  
expression_data = expression_data.loc[common_samples]  
sample_info = sample_info[sample_info['SampleID'].isin(common_samples)]  

# 确保样本顺序一致  
expression_data = expression_data.sort_index()  
sample_info = sample_info.set_index('SampleID').loc[expression_data.index]  
output_file.write("Phenotype 列的唯一值: {}\n".format(sample_info['Phenotype'].unique()))  

# 编码表型标签  
sample_info['Phenotype'] = sample_info['Phenotype'].astype('category')  
sample_info['Label'] = sample_info['Phenotype'].cat.codes  

# 3. 数据划分  

# 提取特征和标签  
X = expression_data.values  
y = sample_info['Label'].values  
output_file.write("整体数据集中每个类别的样本数量: {}\n".format(Counter(y)))  

# 5折交叉验证  
skf = StratifiedKFold(n_splits=5, random_state=random_state, shuffle=True)  
train_auc_scores = []  
test_auc_scores = []  
train_acc_scores = []  
test_acc_scores = []  

# 初始化 FPR 和 TPR 列表  
all_fpr = []  
all_tpr = []  
all_y_true = []  
all_y_score = []  
for train_index, test_index in skf.split(X, y):  
    X_train, X_test = X[train_index], X[test_index]  
    y_train, y_test = y[train_index], y[test_index]  

    # 4. 特征选择  

    # 使用随机森林进行特征重要性评估  
    clf = RandomForestClassifier(n_estimators=100, random_state=random_state)  
    output_file.write("训练集中每个类别的样本数量: {}\n".format(Counter(y_train)))  
    clf.fit(X_train, y_train)  

    # 获取特征重要性  
    feature_importances = clf.feature_importances_  

    # 获取特征名  
    features = np.array(common_genes)  

    # 选择特征重要性最高的前10个基因  
    top_n = 10  
    indices = np.argsort(feature_importances)[::-1]  
    top_features = features[indices][:top_n]  
    top_importances = feature_importances[indices][:top_n]  # 获取对应的重要性值  

    output_file.write(f"最重要的前{top_n}个基因及其重要性:\n")  
    for i, (gene, importance) in enumerate(zip(top_features, top_importances), 1):  
        output_file.write(f"{i}. {gene}: {importance:.4f}\n")  

    # 5. 使用选定的特征重新训练模型  

    # 提取训练集和测试集中的前10个基因的特征  
    X_train_selected = X_train[:, indices[:top_n]]  
    X_test_selected = X_test[:, indices[:top_n]]  

    # 使用选定的特征重新训练模型  
    clf_selected = RandomForestClassifier(n_estimators=100, random_state=random_state)  
    clf_selected.fit(X_train_selected, y_train)  

    # 6. 模型评估  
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
        return auc, acc, cm, y, y_prob  


    # 评估训练集  
    train_auc, train_acc, train_cm, y_train_true, y_train_score = evaluate_model(clf_selected, X_train_selected, y_train, "训练")  
    train_auc_scores.append(train_auc)  
    train_acc_scores.append(train_acc)  

    # 评估测试集  
    test_auc, test_acc, test_cm, y_test_true, y_test_score = evaluate_model(clf_selected, X_test_selected, y_test, "测试")  
    test_auc_scores.append(test_auc)  
    test_acc_scores.append(test_acc)  

    # 记录每个折的 FPR 和 TPR 值  
    fpr, tpr, _ = roc_curve(y_test_true, y_test_score)  
    all_fpr.append(fpr)  
    all_tpr.append(tpr)  
    all_y_true.append(y_test_true)  
    all_y_score.append(y_test_score)  

# 计算交叉验证的平均结果  
mean_train_auc = np.mean(train_auc_scores)  
mean_test_auc = np.mean(test_auc_scores)  
mean_train_acc = np.mean(train_acc_scores)  
mean_test_acc = np.mean(test_acc_scores)  

output_file.write(f"\n5折交叉验证结果:\n")  
output_file.write(f"平均训练集 AUC: {mean_train_auc:.4f}\n")  
output_file.write(f"平均测试集 AUC: {mean_test_auc:.4f}\n")  
output_file.write(f"平均训练集准确率: {mean_train_acc:.4f}\n")  
output_file.write(f"平均测试集准确率: {mean_test_acc:.4f}\n")

# 绘制平均 ROC 曲线  
mean_fpr = np.linspace(0, 1, 100)  
mean_tpr = np.zeros_like(mean_fpr)  
for fpr, tpr in zip(all_fpr, all_tpr):  
    mean_tpr += np.interp(mean_fpr, fpr, tpr)  
mean_tpr /= len(all_tpr)  
mean_tpr[0] = 0.0  
all_y_true = np.concatenate(all_y_true)  
all_y_score = np.concatenate(all_y_score)  
mean_auc = roc_auc_score(all_y_true, all_y_score)  

plt.figure()  
plt.plot([0, 1], [0, 1], 'k--')  
plt.plot(mean_fpr, mean_tpr, label=f'Mean ROC (AUC = {mean_auc:.2f})')  
plt.xlabel('False Positive Rate')  
plt.ylabel('True Positive Rate')  
plt.title('ROC Curve')  
plt.legend(loc='lower right')  
plt.savefig(args.output_roc_curve)   

# 7. 结果分析  

output_file.write("\n最终选定的前10个最重要基因:\n")  
for gene in top_features:  
    output_file.write(f"{gene}\n")  

# 保存选定的基因列表  
pd.Series(top_features).to_csv(args.output_selected_genes, index=False, header=False)  

# 关闭结果输出文件  
output_file.close()