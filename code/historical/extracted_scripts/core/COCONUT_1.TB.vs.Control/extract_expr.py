import sys
import pandas as pd

def process_files(phenotype_file, expression_file, output_file):
    # 读取表型文件
    phenotype_df = pd.read_csv(phenotype_file, sep='\t', header=None, names=['Sample', 'Phenotype'])
    
    # 读取基因表达矩阵
    expression_df = pd.read_csv(expression_file, sep='\t', index_col=0)
    
    # 获取表型文件中的样本列表
    phenotype_samples = set(phenotype_df['Sample'])
    
    # 选择在表型文件中的样本
    common_samples = [col for col in expression_df.columns if col in phenotype_samples]
    
    # 创建新的基因表达子集
    subset_df = expression_df[common_samples]
    
    # 保存子集到输出文件
    subset_df.to_csv(output_file, sep='\t')
    
    print(f"处理完成。输出文件: {output_file}")
    print(f"原始样本数: {len(expression_df.columns)}")
    print(f"筛选后样本数: {len(common_samples)}")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python script.py <phenotype_file> <expression_file> <output_file>")
        sys.exit(1)
    
    phenotype_file = sys.argv[1]
    expression_file = sys.argv[2]
    output_file = sys.argv[3]
    
    process_files(phenotype_file, expression_file, output_file)

