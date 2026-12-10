#! /home/software/miniconda3/envs/R4.4.0/bin/Rscript
library(COCONUT)
library(ggplot2)

# 获取表达矩阵文件列表
expr_files <- list.files(pattern = "GSE.*\\.expr\\.txt$")

# 提取数据集名称（例如 GSEXXX）
dataset_names <- sub("\\.expr\\.txt$", "", expr_files)

# 初始化存储数据集的列表
GSEs <- list()

# 收集所有数据集中独特的表型标签
all_phenotypes <- vector()

# 初始化合并前的样本数量列表
pre_merge_counts <- list()

# 第一次遍历，收集表型标签和样本数量
for (dataset in dataset_names) {
  pheno_file <- paste0(dataset, ".pheno.txt")
  
  # 读取表型数据
  pheno_data <- read.table(pheno_file, header = TRUE, sep = "\t")
  
  all_phenotypes <- unique(c(all_phenotypes, unique(pheno_data$Phenotype)))
  
  # 统计每个表型的样本数量
  counts <- table(pheno_data$Phenotype)
  pre_merge_counts[[dataset]] <- counts
}

# 创建表型映射，将表型标签映射为数值（例如，"Healthy" -> 0，"Sepsis" -> 1）
all_phenotypes <- sort(all_phenotypes)
phenotype_mapping <- setNames(0:(length(all_phenotypes)-1), all_phenotypes)

# 打印表型映射关系  
cat("Phenotype mapping:\n")  
print(phenotype_mapping) 

# 第二次遍历，读取数据并映射表型
for (dataset in dataset_names) {
  expr_file <- paste0(dataset, ".expr.txt")
  pheno_file <- paste0(dataset, ".pheno.txt")
  
  # 读取表达矩阵数据（行：基因，列：样本）
  expr_data <- read.table(expr_file, header = TRUE, row.names = 1, sep = "\t")
  
  # 读取表型数据
  pheno_data <- read.table(pheno_file, header = TRUE, sep = "\t")
  
  # 确保表达矩阵和表型数据的样本 ID 一致
  common_samples <- intersect(colnames(expr_data), pheno_data$SampleID)
  
  expr_data <- expr_data[, common_samples, drop = FALSE]
  
  pheno_data <- pheno_data[match(common_samples, pheno_data$SampleID), ]
  
  # 将表型数据的行名设置为样本 ID
  rownames(pheno_data) <- pheno_data$SampleID
  
  # 将表型映射为数值
  pheno_data$PhenotypeNum <- phenotype_mapping[pheno_data$Phenotype]
  
  # 组织成 COCONUT 需要的格式
  GSEs[[dataset]] <- list(
    genes = expr_data,
    pheno = pheno_data
  )
}

# 应用 COCONUT
GSEs.COCONUT <- COCONUT(GSEs = GSEs,
                        control.0.col = "PhenotypeNum",
                        byPlatform = FALSE)

#===============================================================
# 从COCONUT的输出中获取基因列表（已经对齐）
common_genes <- rownames(GSEs.COCONUT$COCONUTList[[1]]$genes)

# 然后从原始GSEs中提取这些基因
GSEs_aligned <- lapply(GSEs, function(x) {
  x$genes <- x$genes[common_genes, ]
  return(x)
})

# 合并数据
pre_correct_genes <- Reduce(cbind, lapply(GSEs_aligned, function(x) x$genes))

# PCA绘图
pca_before <- prcomp(t(pre_correct_genes), scale. = TRUE)

plot_data_before <- data.frame(
  PC1 = pca_before$x[,1],
  PC2 = pca_before$x[,2],
  Dataset = rep(names(GSEs_aligned), sapply(GSEs_aligned, function(x) ncol(x$genes))),
  SampleType = unlist(lapply(GSEs_aligned, function(x) x$pheno$Phenotype))
)

p_before <- ggplot(plot_data_before, aes(x = PC1, y = PC2, 
                                          color = Dataset, 
                                          shape = SampleType)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA Before COCONUT Correction",
       x = paste0("PC1 (", round(summary(pca_before)$importance[2,1]*100, 2), "%)"),
       y = paste0("PC2 (", round(summary(pca_before)$importance[2,2]*100, 2), "%)"))
ggsave("pca_before_coconut.png", p_before, width = 10, height = 8)


#绘制校正后的PCA图（全部样本，疾病+对照合并）

all_corrected_genes <- cbind(
  Reduce(cbind, lapply(GSEs.COCONUT$COCONUTList, function(x) x$genes)),
  Reduce(cbind, lapply(GSEs.COCONUT$controlList$GSEs, function(x) x$genes))
)
pca_after <- prcomp(t(all_corrected_genes), scale. = TRUE)

plot_data_after <- data.frame(
  PC1 = pca_after$x[,1],
  PC2 = pca_after$x[,2],
  Dataset = c(
    rep(names(GSEs.COCONUT$COCONUTList), sapply(GSEs.COCONUT$COCONUTList, function(x) ncol(x$genes))),
    rep(names(GSEs.COCONUT$controlList$GSEs), sapply(GSEs.COCONUT$controlList$GSEs, function(x) ncol(x$genes)))
  ),
  SampleType = c(
    unlist(lapply(GSEs.COCONUT$COCONUTList, function(x) x$pheno$Phenotype)),
    unlist(lapply(GSEs.COCONUT$controlList$GSEs, function(x) x$pheno$Phenotype))
  )
)

p_after <- ggplot(plot_data_after, aes(x = PC1, y = PC2, color = Dataset, shape = SampleType)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA After COCONUT Correction",
       x = paste0("PC1 (", round(summary(pca_after)$importance[2,1]*100, 2), "%)"),
       y = paste0("PC2 (", round(summary(pca_after)$importance[2,2]*100, 2), "%)"))
ggsave("pca_after_coconut.png", p_after, width = 10, height = 8)

#===============================================================


# 合并基因矩阵
COCONUTgenes <- Reduce(cbind, lapply(GSEs.COCONUT$COCONUTList, function(x) x$genes))
Controlgenes <- Reduce(cbind, lapply(GSEs.COCONUT$controlList$GSEs, function(x) x$genes))
all_genes <- cbind(COCONUTgenes,Controlgenes)

# 保存合并后的表达矩阵
write.table(COCONUTgenes, file = "merged_expr.txt", sep = "\t", quote = FALSE)
write.table(Controlgenes, file = "merged_control_expr.txt", sep = "\t", quote = FALSE)
write.table(all_genes, file = "all_merge_expr.txt", sep = "\t", quote = FALSE)
# 可选择：进行 PCA 分析并绘图
# 合并数据并进行 PCA
merged_data <- COCONUTgenes
pca_result <- prcomp(t(merged_data), scale. = TRUE)

# 准备绘图数据
plot_data <- data.frame(PC1 = pca_result$x[,1],
                        PC2 = pca_result$x[,2])
plot_data$Dataset <- rep(names(GSEs.COCONUT$COCONUTList), sapply(GSEs.COCONUT$COCONUTList, function(x) ncol(x$genes)))
plot_data$SampleType <- unlist(lapply(GSEs.COCONUT$COCONUTList, function(x) x$pheno$Phenotype))

# 绘制 PCA 图
p <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Dataset, shape = SampleType)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA of Merged Datasets",
       x = "PC1", y = "PC2")

# 保存图片
ggsave("merged_datasets_pca.png", p, width = 10, height = 8)

# 显示图片
print(p)

# 打印合并前各类别的样本数量
cat("\n样本合并前各类别的样本数量:\n")
for (dataset in dataset_names) {
  cat(paste("\n数据集:", dataset, "\n"))
  print(pre_merge_counts[[dataset]])
}

# 统计合并后各类别的样本数量
post_merge_counts <- table(plot_data$SampleType)

# 打印合并后各类别的样本数量
cat("\n样本合并后各类别的样本数量:\n")
print(post_merge_counts)

