#########################使用60个BCAA划分
folder_path <- "output/03_NMF/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

library(dplyr)
library(caret)
load("output/02_Deseq2/count_sample_info.Rdata")
load("data/TCGA-KIRC-STARdata.Rdata")

exp = STARdata[["tpm"]]
trimmed_names <- sapply(strsplit(colnames(exp)[-1:-3], "-"), function(x) {
  paste(x[1:4], collapse = "-") })
colnames(exp)[-1:-3] <- trimmed_names
any(duplicated(trimmed_names))
exp_clean <- exp[, !duplicated(names(exp))]
any(duplicated(colnames(exp_clean)))
exp_clean$gene_id <- NULL
exp_clean$gene_type <- NULL
exp <- as.data.frame(t(exp_clean))
colnames(exp) <- exp_clean$gene_name
exp <- exp[-1, ]

rownames(sample_info) <- sample_info$sample_id
Tumor <- rownames(sample_info)[sample_info$Group == "Tumor"]
tur.exp <- exp[rownames(exp) %in% Tumor , colnames(exp) %in% BCAA_gene]
save(tur.exp ,file = file.path(folder_path,"tpm_tumor_exp.Rdata"))

########4例缺失生存信息

surdata = read.csv("data/TCGA-KIRC.survival.tsv",header = T,sep = "\t")
surdata$X_PATIENT <- NULL

a <- intersect(surdata$sample , rownames(tur.exp))
surdata <- surdata[surdata$sample %in% a, ]
surdata$OS.time <- surdata$OS.time/365
tur.exp <-tur.exp[rownames(tur.exp) %in% a ,]
merged_data <- tur.exp %>%
  rownames_to_column("sample") %>%
  left_join(surdata, by = "sample") %>%
  select(sample, OS, OS.time, everything())
rownames(merged_data) <- merged_data$sample
colnames(merged_data)[1:3] <- c("patient", "vitalStat", "surTime")
table(merged_data$vitalStat)


#######################划分训练集与测试集##########################################
merged_data_log <- merged_data %>%
  mutate(across(-c(patient, vitalStat, surTime),
                ~ as.numeric(as.character(.x)))) %>%
  mutate(across(-c(patient, vitalStat, surTime),
                ~ log2(.x + 1)))
any(is.na(merged_data_log))


dataset<- merged_data_log[, unique(c(names(merged_data_log)[1:3], BCAAs_DEGs)), drop = FALSE]
save(dataset,file = file.path(folder_path,"dataset.Rdata"))




set.seed(123)
##########随机分类
n <- nrow(dataset)
train_index <- sample(1:n, size = round(0.7 * n))
# 生成训练集和测试集
train_set <- dataset[train_index, ]
test_set  <- dataset[-train_index, ]
save(train_set,test_set,file = file.path(folder_path,"train_test_set.Rdata"))








