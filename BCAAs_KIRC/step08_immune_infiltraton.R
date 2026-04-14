library(ggplot2)
library(tidyr)
library(ggpubr)
library(tibble)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(grid)
library(ggpubr)
folder_path <- "output/07_immune_infiltration/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)


setequal(rownames(tur.exp),rownames(subtype_df))
jrdata <- read.csv("data/infiltration_estimation_for_tcga.csv")
any(is.na(jrdata))
jrdata_clean <- na.omit(jrdata)
subtype_id <- substr(rownames(subtype_df), 1, 15)
jr_id <- substr(jrdata_clean$cell_type , 1, 15)
common_id <- intersect(subtype_id,jr_id)

jr_filtered <- jrdata_clean[jrdata_clean$cell_type %in% common_id, , drop = FALSE]
any(is.na(jr_filtered))
# 提取b的主体ID和后缀
b <- rownames(subtype_df)
b_df <- data.frame(
  b_full = b,
  b_id = substr(b, 1, nchar(b) - 1),
  b_suffix = substr(b, nchar(b), nchar(b))
)
# 去重，确保每个主体ID只对应一个后缀
b_df_unique <- unique(b_df[, c("b_id", "b_suffix")])
table(b_df_unique$b_suffix)
# 匹配并补全a的后缀
common_filled <- paste0(common_id, b_df_unique$b_suffix[match(common_id, b_df_unique$b_id)])
jr_filtered$cell_type <- common_filled
jr_df <- jr_filtered %>%
  rename(sample_id = cell_type)  # 将cell_type改名为sample_id
st_df <- subtype_df[rownames(subtype_df) %in% common_filled,]

# 合并数据：按样本ID（cell_type和sample.id）匹配
jr_merged_df <- st_df %>%
  inner_join(jr_df, by = "sample_id")  # 按样本ID合并
save(jr_merged_df ,file = file.path(folder_path,"immune_infiltration.Rdata"))



# ===================== 【自动提取所有算法】 =====================
color <- c("#FF7777", "#4f8fe8ff")
immune_cols <- colnames(jr_merged_df)[5:ncol(jr_merged_df)]
algorithms <- sub("^.*_", "", immune_cols)
unique_algos <- unique(algorithms)

# ===================== 【循环：每种算法画一张箱线图】 =====================
save_path <- "D:\\60\\output\\07_immune_infiltration"
for (algo in unique_algos) {

  message("正在绘图：", algo)

  # 1. 筛选当前算法的免疫列
  target_cols <- grep(paste0("_", algo, "$"), colnames(jr_merged_df), value = TRUE)

  # 2. 构建绘图数据
  data <- data.frame(
    Sample = jr_merged_df$sample_id,
    group  = jr_merged_df$subtype
  )
  for (col in target_cols) {
    data[[col]] <- jr_merged_df[[col]]
  }

  # 3. 转长格式
  ldat <- pivot_longer(
    data,
    cols = -c(Sample, group),
    names_to = "Cell",
    values_to = "Value"
  )

  # 4. 美化细胞名称（去掉 _算法名）
  ldat$Cell <- gsub(paste0("_", algo, "$"), "", ldat$Cell)
  ldat$Cell <- gsub("[.]", " ", ldat$Cell)

  # 5. 绘图
  boxfig <- ggplot(ldat, aes(x = Cell, y = Value, fill = factor(group))) +
    geom_boxplot(alpha=1, color="black", lwd=0.5, outlier.size=1, outlier.colour="white") +
    labs(
      y = "Immune cell infiltration fraction",
      title = paste0("Immune Infiltration Comparison (", algo, ")")  # 自动显示算法名
    ) +
    scale_fill_manual(values=color, labels=c("Subtype1","Subtype2")) +
    stat_compare_means(label="p.signif", method="wilcox.test", vjust=1.5, hide.ns=FALSE) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size=14, face="bold"),
      legend.position="top",
      legend.title=element_blank(),
      axis.text.x = element_text(angle=45, hjust=1),
      axis.title.x=element_blank()
    )
  ggsave(
    filename = file.path(save_path, paste0("Subtype_Immune_", algo, ".png")),
    plot = boxfig,
    width = 12,
    height = 6,
    dpi = 300
  )
}


