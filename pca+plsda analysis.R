# ============================================================
# 代谢组学数据分析：PCoA, PCA, PLS-DA
# 包含归一化、PERMANOVA、PLS-DA交叉验证及置换检验
# ============================================================

# 0. 安装并加载包 -------------------------------------------------
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!require("ropls", quietly = TRUE)) BiocManager::install("ropls")

pkgs <- c("readxl", "vegan", "ggplot2", "dplyr", "ape")
for (p in pkgs) {
  if (!require(p, character.only = TRUE)) install.packages(p)
}

library(readxl)
library(vegan)
library(ropls)
library(ggplot2)
library(dplyr)
library(ape)

# 1. 读取数据 -----------------------------------------------------
file_path <- "pca.xlsx"   # 请修改为您的文件路径
data_raw <- read_excel(file_path, sheet = 1)

metabolites <- data_raw[[1]]
data_mat <- as.data.frame(data_raw[, -1])
rownames(data_mat) <- metabolites
data_t <- as.data.frame(t(data_mat))          # 样本为行，代谢物为列
samples <- rownames(data_t)

# 2. 分组（根据样本名前缀 D2 和 CK2）--------------------------------
group <- factor(ifelse(grepl("^D2", samples), "D2", "CK2"))
cat("分组计数:\n"); print(table(group))

# 3. 数据预处理 ---------------------------------------------------
# 缺失值用最小值的一半填充
if (any(is.na(data_t))) {
  min_val <- min(data_t, na.rm = TRUE)
  data_t[is.na(data_t)] <- min_val / 2
  message("缺失值已用最小值的一半填充")
}
# 总和归一化（相对丰度）
data_norm <- data_t / rowSums(data_t)
# 对数变换 + 自标度化（用于 PCA 和 PLS-DA）
data_log <- log2(data_norm + 1)
data_scaled <- scale(data_log, center = TRUE, scale = TRUE)

# 4. PCoA (Bray-Curtis) + PERMANOVA ---------------------------------
dist_bc <- vegdist(data_norm, method = "bray")
set.seed(123)
permanova_bc <- adonis2(dist_bc ~ group, permutations = 999)
r2_bc <- permanova_bc$R2[1]
p_bc <- permanova_bc$`Pr(>F)`[1]

pcoa <- pcoa(dist_bc, correction = "none")
pcoa_scores <- data.frame(pcoa$vectors[, 1:2], Group = group)
colnames(pcoa_scores)[1:2] <- c("Axis1", "Axis2")
var_pcoa <- round(pcoa$values$Eigenvalues / sum(pcoa$values$Eigenvalues) * 100, 2)

pcoa_plot <- ggplot(pcoa_scores, aes(x = Axis1, y = Axis2, color = Group)) +
  geom_point(size = 3) + stat_ellipse(level = 0.95) +
  labs(x = paste0("PCo1 (", var_pcoa[1], "%)"), y = paste0("PCo2 (", var_pcoa[2], "%)"),
       caption = paste0("PERMANOVA: R² = ", round(r2_bc, 3), ", p = ", format(p_bc, scientific = TRUE, digits = 3))) +
  theme_bw()
ggsave("PCoA_BrayCurtis.png", pcoa_plot, width = 7, height = 5)

# 聚类树
hc <- hclust(dist_bc, method = "average")
png("Clustering_tree_BrayCurtis.png", width = 800, height = 600)
plot(hc, main = "Sample Clustering (Bray-Curtis, UPGMA)", cex = 0.8)
rect.hclust(hc, k = 2, border = 2:3)
dev.off()

# 5. PCA + 欧氏距离 PERMANOVA ---------------------------------------
pca_res <- prcomp(data_scaled, center = FALSE, scale. = FALSE)
pca_scores <- data.frame(pca_res$x[, 1:2], Group = group)
var_pca <- round(summary(pca_res)$importance[2, 1:2] * 100, 2)

dist_eucl <- dist(data_scaled, method = "euclidean")
set.seed(123)
permanova_eucl <- adonis2(dist_eucl ~ group, permutations = 999)
r2_eucl <- permanova_eucl$R2[1]
p_eucl <- permanova_eucl$`Pr(>F)`[1]

pca_plot <- ggplot(pca_scores, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) + stat_ellipse(level = 0.95) +
  labs(x = paste0("PC1 (", var_pca[1], "%)"), y = paste0("PC2 (", var_pca[2], "%)"),
       caption = paste0("PERMANOVA (Euclidean): R² = ", round(r2_eucl, 3), ", p = ", format(p_eucl, scientific = TRUE, digits = 3))) +
  theme_bw()
ggsave("PCA_score_plot.png", pca_plot, width = 6, height = 5)

# 6. PLS-DA 建模（交叉验证）-----------------------------------------
set.seed(123)
cat("\n正在拟合 PLS-DA 模型...\n")
capture.output({
  plsda <- opls(data_scaled, group, predI = 2, orthoI = 0, crossvalI = 7, scaleC = "none")
}, type = "message")

# 提取交叉验证指标
r2x <- round(plsda@summaryDF$`R2X(cum)`[1], 3)
r2y <- round(plsda@summaryDF$`R2Y(cum)`[1], 3)
q2  <- round(plsda@summaryDF$`Q2(cum)`[1], 3)

cat("\n=== PLS-DA 交叉验证结果 ===\n")
cat(paste0("R²X(cum) = ", r2x, "\n"))
cat(paste0("R²Y(cum) = ", r2y, "\n"))
cat(paste0("Q²(cum)  = ", q2, "\n"))

# 得分图
score_df <- data.frame(plsda@scoreMN, Group = group)
colnames(score_df)[1:2] <- c("t1", "t2")
plsda_plot <- ggplot(score_df, aes(x = t1, y = t2, color = Group)) +
  geom_point(size = 3) + stat_ellipse(level = 0.95) +
  labs(title = "PLS-DA Score Plot", x = "Component 1", y = "Component 2",
       caption = paste0("R²Y = ", r2y, ", Q² = ", q2)) + theme_bw()
ggsave("PLSDA_score_plot.png", plsda_plot, width = 6, height = 5)

# VIP 值
vip <- getVipVn(plsda)
vip_df <- data.frame(Metabolite = names(vip), VIP = vip) %>% arrange(desc(VIP))
write.csv(vip_df, "VIP_values_PLSDA.csv", row.names = FALSE)
vip_top <- head(vip_df, 20)
vip_plot <- ggplot(vip_top, aes(x = reorder(Metabolite, VIP), y = VIP)) +
  geom_bar(stat = "identity", fill = "steelblue") + coord_flip() +
  labs(title = "Top 20 VIP Scores - PLS-DA", x = "Metabolite", y = "VIP") + theme_bw()
ggsave("VIP_scores_PLSDA.png", vip_plot, width = 7, height = 5)

# 7. 置换检验（500次）----------------------------------------------
cat("\n开始 500 次置换检验，请稍候...\n")
set.seed(123)
n_perm <- 500
perm_r2y <- numeric(n_perm)
perm_q2  <- numeric(n_perm)

for (i in 1:n_perm) {
  group_perm <- sample(group)
  capture.output({
    plsda_perm <- opls(data_scaled, group_perm, predI = 2, orthoI = 0, crossvalI = 7, scaleC = "none")
  }, type = "message")
  perm_r2y[i] <- plsda_perm@summaryDF$`R2Y(cum)`[1]
  perm_q2[i]  <- plsda_perm@summaryDF$`Q2(cum)`[1]
  if (i %% 50 == 0) cat("已完成 ", i, " 次\n")
}
cat("置换检验完成！\n")

# 计算 p 值（原始值大于等于置换值的比例）
p_r2y <- mean(perm_r2y >= plsda@summaryDF$`R2Y(cum)`[1])
p_q2  <- mean(perm_q2  >= plsda@summaryDF$`Q2(cum)`[1])

cat("\n=== 置换检验 p 值 ===\n")
cat(paste0("p (R²Y) = ", p_r2y, "\n"))
cat(paste0("p (Q²)  = ", p_q2, "\n"))

# 保存置换检验结果
perm_res <- data.frame(Permutation = 1:n_perm, R2Y = perm_r2y, Q2 = perm_q2)
write.csv(perm_res, "PLSDA_permutation_results.csv", row.names = FALSE)

# 绘制置换检验散点图
perm_df <- data.frame(R2Y = perm_r2y, Q2 = perm_q2)
perm_plot <- ggplot(perm_df, aes(x = R2Y, y = Q2)) +
  geom_point(alpha = 0.5, color = "gray50") +
  geom_point(aes(x = r2y, y = q2), color = "red", size = 4) +
  annotate("text", x = r2y, y = q2, 
           label = paste0("Original\nR2Y=", r2y, "\nQ2=", q2),
           hjust = -0.1, vjust = 0.5, color = "red") +
  labs(title = "PLS-DA Permutation Test (500 times)",
       x = "R2Y", y = "Q2",
       caption = paste0("p(R2Y) = ", p_r2y, ", p(Q2) = ", p_q2)) + theme_bw()
ggsave("PLSDA_permutation_test.png", perm_plot, width = 6, height = 5)

# 保存 p 值到文本文件
writeLines(c(paste("Original R2Y =", r2y), paste("Original Q2 =", q2),
             paste("p-value (R2Y) =", p_r2y), paste("p-value (Q2) =", p_q2)),
           "PLSDA_permutation_pvalues.txt")

# 8. 保存 PERMANOVA 结果 -------------------------------------------
write.csv(as.data.frame(permanova_bc), "PERMANOVA_BrayCurtis_results.csv", row.names = TRUE)
write.csv(as.data.frame(permanova_eucl), "PERMANOVA_Euclidean_results.csv", row.names = TRUE)

# 9. 整合所有图形到 PDF --------------------------------------------
pdf("All_plots.pdf", width = 8, height = 6, onefile = TRUE)
print(pcoa_plot)
print(ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Clustering Tree (see PNG)", size = 6) + theme_void())
print(pca_plot)
print(plsda_plot)
print(vip_plot)
print(perm_plot)
dev.off()

cat("\n分析全部完成！输出文件见工作目录。\n")
