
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
from sklearn.model_selection import train_test_split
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
parser.add_argument('-or','--output_roc_curve', type=str, default='roc_curve.pdf', help='Path to save the ROC curve image')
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

# 划分训练集和测试集，保持类别分布一致
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.3, random_state=random_state, stratify=y)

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
top_n = 3  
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
    return auc, acc, cm

# 评估训练集
train_auc, train_acc, train_cm = evaluate_model(clf_selected, X_train_selected, y_train, "训练")

# 评估测试集
test_auc, test_acc, test_cm = evaluate_model(clf_selected, X_test_selected, y_test, "测试")

# 绘制ROC曲线
def plot_roc_curve(clf, X, y, dataset_name):
    y_prob = clf.predict_proba(X)[:, 1]
    fpr, tpr, thresholds = roc_curve(y, y_prob)
    plt.plot(fpr, tpr, label=f'{dataset_name} (AUC = {roc_auc_score(y, y_prob):.2f})')

plt.figure()
plot_roc_curve(clf_selected, X_train_selected, y_train, 'Training')
plot_roc_curve(clf_selected, X_test_selected, y_test, 'Test')
plt.plot([0, 1], [0, 1], 'k--')
plt.title('ROC Curve')
plt.xlabel('False Positive Rate (FPR)')
plt.ylabel('True Positive Rate (TPR)')
plt.legend(loc='lower right')
plt.savefig(args.output_roc_curve, format='pdf', dpi=300, bbox_inches='tight')  
#plt.show()  
#plt.show()

# 7. 结果分析

#output_file.write("\n最终选定的前10个最重要基因:\n")
#for gene in top_features:
#    output_file.write(f"{gene}\n")
#
## 保存选定的基因列表
#pd.Series(top_features).to_csv(args.output_selected_genes, index=False, header=False)
#
## 关闭结果输出文件
#output_file.close()


