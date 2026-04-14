folder_path <- "output/06_ssGSEA/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)


GSEAdata <- read.delim("data/TCGA-KIRC-ssGSEA.normalized.score.txt", sep = "\t", header = TRUE)


library(tibble)
library(tidyverse)
library(ggplot2)
library(ggrepel)  # 用于防止标签重叠
library(grid)
library(ggpubr)

names(GSEAdata)[-1] <- gsub("\\.", "-", names(GSEAdata)[-1])
sample_names <- colnames(GSEAdata)[-1]
trimmed_names <- sapply(strsplit(sample_names, "-"), function(x) {
  paste(x[1:4], collapse = "-") })
colnames(GSEAdata)[-1] <- trimmed_names
GSEA_df <- cbind(
  GSEAdata[, 1, drop = FALSE],   # 第一列（如通路名）
  GSEAdata[, rownames(subtype_df), drop = FALSE]    # 其他列按 a 顺序
)
rownames(GSEA_df) <- GSEA_df$Steps
GSEA_clean <- GSEA_df %>%
  mutate(across(everything(), as.numeric)) %>%  # 将所有列转为数值型
  rownames_to_column("Step")    # 再将行名转为Step列（此时Step是字符型，其他列是数值型）
GSEA_clean$Steps <- NULL
GSEA_long <- GSEA_clean %>%
  pivot_longer(
    cols = -Step,  # 排除Step列，其他列（样本ID）转为长格式
    names_to = "sample_id",
    values_to = "Score"
  )
ssGSEA_merged_df <- GSEA_long %>%
  left_join(subtype_df, by = "sample_id")  # 按样本ID关联亚型
save(ssGSEA_merged_df, file=file.path(folder_path,"ssGSEA_data.Rdata"))



# 绘制箱线图
# Step 1: 为每个 Step 计算 Wilcoxon 检验的 BH 校正 p 值
p_results <- ssGSEA_merged_df %>%
  group_by(Step) %>%
  summarise(
    p_unadj = wilcox.test(Score ~ subtype)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_unadj, method = "BH"),
    label = case_when(
      p_adj >= 0.05   ~ "ns",
      p_adj < 0.0005  ~ "***",
      p_adj < 0.005   ~ "**",
      p_adj < 0.05    ~ "*"
    )
  )

# Step 2: 绘图 + 手动添加 A/B/C/D/ns 标签到每个 Step 上方
p1 <- ggplot(ssGSEA_merged_df, aes(x = Step, y = Score, fill = factor(subtype))) +
  geom_boxplot(width = 0.6, outlier.alpha = 0.6) +
  scale_fill_manual(values = c("1" = "#F8766D", "2" = "#00BFC4"), name = "Subtype") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.title.y = element_text(size = 11),
    legend.position = "right"
  ) +
  labs(x = "", y = "Immune activity scores") +
  # 关键：添加自定义显著性标签（A/B/C/D/ns）
  geom_text(
    data = p_results,
    aes(x = Step, y = 6, label = label),   # y = Inf 表示放在顶部
    vjust = -0.5,                            # 向上偏移一点，避免贴边
    hjust = 0.5,                             # 水平居中
    size = 3,
    fontface = "bold",
    inherit.aes = FALSE                      # ⭐ 必须设置，否则会找 subtype
  )

print(p1)










