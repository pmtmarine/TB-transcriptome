import pandas as pd  
import numpy as np  

# 读取三个结果文件  
tb_control_df = pd.read_csv('gene_combination_results/TB_Control_combination_results.csv')  
tb_ltbi_df = pd.read_csv('gene_combination_results/TB_LTBI_combination_results.csv')  
tb_od_df = pd.read_csv('gene_combination_results/TB_OD_combination_results.csv')  

# 将基因组合转换为字符串以便合并  
def convert_genes_to_string(df):  
    if isinstance(df['genes'].iloc[0], str):  
        # 如果已经是字符串，确保格式统一  
        df['genes'] = df['genes'].apply(lambda x: tuple(eval(x)))  
    return df  

# 转换所有数据框  
tb_control_df = convert_genes_to_string(tb_control_df)  
tb_ltbi_df = convert_genes_to_string(tb_ltbi_df)  
tb_od_df = convert_genes_to_string(tb_od_df)  

# 创建基因组合到AUC的映射  
tb_control_dict = dict(zip(tb_control_df['genes'], tb_control_df['auc']))  
tb_ltbi_dict = dict(zip(tb_ltbi_df['genes'], tb_ltbi_df['auc']))  
tb_od_dict = dict(zip(tb_od_df['genes'], tb_od_df['auc']))  

# 获取所有唯一的基因组合  
all_combinations = set(tb_control_dict.keys()) & set(tb_ltbi_dict.keys()) & set(tb_od_dict.keys())  

# 计算平均AUC  
results = []  
for combo in all_combinations:  
    mean_auc = np.mean([tb_control_dict[combo], tb_ltbi_dict[combo], tb_od_dict[combo]])  
    results.append({  
        'genes': combo,  
        'mean_auc': mean_auc,  
        'tb_control_auc': tb_control_dict[combo],  
        'tb_ltbi_auc': tb_ltbi_dict[combo],  
        'tb_od_auc': tb_od_dict[combo]  
    })  

# 创建结果数据框并排序  
results_df = pd.DataFrame(results)  
results_df = results_df.sort_values('mean_auc', ascending=False)  

# 保存结果  
results_df.to_csv('combined_results.csv', index=False)  

# 打印前10个最佳组合  
print("\nTop 10 gene combinations by mean AUC:")  
print(results_df.head(10))  

# 打印详细统计信息  
print("\nDetailed statistics for top 5 combinations:")  
for _, row in results_df.head(5).iterrows():  
    print(f"\nGenes: {row['genes']}")  
    print(f"Mean AUC: {row['mean_auc']:.4f}")  
    print(f"TB vs Control AUC: {row['tb_control_auc']:.4f}")  
    print(f"TB vs LTBI AUC: {row['tb_ltbi_auc']:.4f}")  
    print(f"TB vs OD AUC: {row['tb_od_auc']:.4f}")  

# 计算额外的统计信息  
print("\nAdditional Statistics:")  
print(f"Total number of common combinations: {len(results_df)}")  
print("\nAUC Score Ranges:")  
print(f"Mean AUC: {results_df['mean_auc'].min():.4f} - {results_df['mean_auc'].max():.4f}")  
print(f"TB vs Control AUC: {results_df['tb_control_auc'].min():.4f} - {results_df['tb_control_auc'].max():.4f}")  
print(f"TB vs LTBI AUC: {results_df['tb_ltbi_auc'].min():.4f} - {results_df['tb_ltbi_auc'].max():.4f}")  
print(f"TB vs OD AUC: {results_df['tb_od_auc'].min():.4f} - {results_df['tb_od_auc'].max():.4f}")