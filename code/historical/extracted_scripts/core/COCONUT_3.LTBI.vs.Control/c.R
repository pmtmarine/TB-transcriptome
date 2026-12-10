library(COCONUT)
library(ggplot2)

data(GSEs.test)

## apply COCONUT to a very small test case
## (3 datasets with 10 patients and 2000 genes)
GSEs.COCONUT <- COCONUT(GSEs=GSEs.test,
                        control.0.col="Healthy0.Sepsis1",
                        byPlatform=FALSE)

## make gene matrices
COCONUTgenes <- Reduce(cbind, lapply(GSEs.COCONUT$COCONUTList, function(x) x$genes))
rawgenes <- Reduce(cbind, lapply(GSEs.COCONUT$rawDiseaseList, function(x) x$genes))

# 保存合并后的大矩阵
write.table(COCONUTgenes, file = "expr.txt", sep = "\t", quote = FALSE)

# 打印每个数据集的基因数和样本数
for (dataset in names(GSEs.COCONUT$COCONUTList)) {
  gene_count <- nrow(GSEs.COCONUT$COCONUTList[[dataset]]$genes)
  sample_count <- ncol(GSEs.COCONUT$COCONUTList[[dataset]]$genes)
  cat(sprintf("%s: %d genes, %d samples\n", dataset, gene_count, sample_count))
}

# 计算基因交集
gene_lists <- lapply(GSEs.COCONUT$COCONUTList, function(x) rownames(x$genes))
all_intersect <- Reduce(intersect, gene_lists)
cat(sprintf("\nNumber of genes in the intersection of all datasets: %d\n", length(all_intersect)))

# 计算每个数据集特有的基因数
for (dataset in names(gene_lists)) {
  unique_genes <- setdiff(gene_lists[[dataset]], unlist(gene_lists[names(gene_lists) != dataset]))
  cat(sprintf("Unique genes in %s: %d\n", dataset, length(unique_genes)))
}

# 计算两两数据集的基因交集
datasets <- names(gene_lists)
for (i in 1:(length(datasets)-1)) {
  for (j in (i+1):length(datasets)) {
    intersect_genes <- intersect(gene_lists[[datasets[i]]], gene_lists[[datasets[j]]])
    cat(sprintf("Intersection between %s and %s: %d genes\n", datasets[i], datasets[j], length(intersect_genes)))
  }
}

# 合并数据并进行PCA
merged_data <- COCONUTgenes
pca_result <- prcomp(t(merged_data), scale. = TRUE)

# 准备绘图数据
plot_data <- data.frame(PC1 = pca_result$x[,1],
                        PC2 = pca_result$x[,2])
plot_data$Dataset <- rep(names(GSEs.COCONUT$COCONUTList), sapply(GSEs.COCONUT$COCONUTList, function(x) ncol(x$genes)))
plot_data$SampleType <- factor(unlist(lapply(GSEs.COCONUT$COCONUTList, function(x) x$pheno$Healthy0.Sepsis1)))

# 绘制PCA图
p <- ggplot(plot_data, aes(x = PC1, y = PC2, color = Dataset, shape = SampleType)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA of Merged Datasets",
       x = "PC1", y = "PC2") +
  scale_shape_manual(values = c(16, 17), labels = c("Healthy", "Sepsis"))

# 保存图片
ggsave("merged_datasets_pca.png", p, width = 10, height = 8)

# 显示图片
print(p)

