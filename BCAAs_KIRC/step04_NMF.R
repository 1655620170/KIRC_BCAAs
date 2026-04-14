############NMF使用TPM数据######
##################基于60个BCAA_DEGs划分KIRC
library(NMF)
library(survival)


folder_path <- "output/03_NMF/"


# 构建用于NMF分析的数据集
BCAA_tur.exp <- as.data.frame(t(merged_data_log[c(-1:-3)]))
surv_obj <- Surv(time = merged_data_log$surTime, event = merged_data_log$vitalStat)
# 对每个基因进行单因素Cox回归，筛选显著相关基因
set.seed(123)
sig_genes <- apply(BCAA_tur.exp, 1, function(gene_expr) {
  if(any(is.na(gene_expr))) return(1)
  cox_model <- coxph(surv_obj ~ gene_expr)
  p_value <- summary(cox_model)$coefficients[, "Pr(>|z|)"]
  return(p_value)
})
sig_genes <- names(sig_genes[sig_genes < 0.0001])   ###28
nmf_data <- BCAA_tur.exp[sig_genes,]

ranks <- 2:6
estim <- nmf(nmf_data, ranks, nrun=50, seed=123)
plot(estim)
best_rank <- 2
nmf_result <- nmf(nmf_data, rank = best_rank, nrun = 50,
                  seed = 123, method = "lee")

# 提取亚型分组
subtypes <- predict(nmf_result)
subtype_df <- data.frame(
  sample_id = names(subtypes),
  subtype = as.factor(subtypes),
  surTime = merged_data_log$surTime[match(names(subtypes), rownames(merged_data_log))],
  vitalStat = merged_data_log$vitalStat[match(names(subtypes), rownames(merged_data_log))],
  row.names = names(subtypes)
)
table(subtype_df$subtype)
save(nmf_result, nmf_data,subtypes, subtype_df, file = file.path(folder_path,"nmf.RData"))




# 绘制一致性矩阵图
jco <- c("#2874C5","#EABF00")###,"#868686","#356723","#C6524A","#F54367"
consensusmap(nmf_result,
             labRow = NA,  # 不显示行标签
             labCol = NA,  # 不显示列标签
             annCol = data.frame(Subtype = subtypes),  # 亚型注释信息
             annColors = list(Subtype = jco),  # 为不同亚型指定颜色
             main = "Consensus Map for NMF Subtypes")  # 图的标题



# 绘制生存曲线
surv_fit <- survfit(Surv(surTime, vitalStat) ~ subtype, data = subtype_df)
ggsurvplot(surv_fit, data = subtype_df,
           pval = TRUE,  # 添加log-rank检验p值
           palette = c("#2874C5", "#EABF00", "#C6524A"),
           xlab = "Time (years)",
           ylab = "Survival Probability",
           title = "Survival Curves by NMF Subtypes",
           legend = "right",
           legend.labs = paste0("Subtype ", 1:best_rank))



#########PCA,样本x基因，降维聚类
data_for_pca <- t(nmf_data)
pca_result <- prcomp(data_for_pca, scale. = FALSE)  # scale. = FALSE表示不标准化（已log2转换）
pca_df <- as.data.frame(pca_result$x[, 1:2])
colnames(pca_df) <- c("PC1", "PC2")
pc1_var <- round(summary(pca_result)$importance[2, 1] * 100, 1)
pc2_var <- round(summary(pca_result)$importance[2, 2] * 100, 1)
# 添加亚型分组信息
pca_df$cluster <- as.factor(subtype_df$subtype)
# 绘制PCA散点图，按亚型着色
jco <- c("#2874C5","#EABF00","#F54367")###,"#868686","#356723","#C6524A"
ggplot(pca_df, aes(x = PC1, y = PC2, color = cluster)) +
  geom_point(size = 2) +
  scale_color_manual(values = jco) +
  labs(title = "PCA of Samples by NMF Subtypes",
       x = paste0("PC1 (", pc1_var, "%)"),
       y = paste0("PC2 (", pc2_var, "%)"),
       color = "Subtype") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))


