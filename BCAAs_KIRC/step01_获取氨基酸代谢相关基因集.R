library(msigdbr)
library(dplyr)
library(tidyr)
library(stringr)
library(writexl)

# 定义目标文件夹路径
folder_path <- "output/01_getMF_geneset/"

# 创建文件夹：若存在则不创建，且不显示警告
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

hsaGS = msigdbr(species = "Homo sapiens")
head(hsaGS)
colnames(hsaGS)
length(hsaGS$gs_subcollection == "GO:MF")


gsName = unique(hsaGS$gs_name)
str(hsaGS)
# 同时匹配gs_name和gs_description，覆盖更多相关基因集
bcaags <- hsaGS[grepl("BCAA|BRANCHED[-_ ]CHAIN AMINO ACID|VALINE|LEUCINE|ISOLEUCINE|BCKDC|BRANCHED[-_ ]CHAIN ALPHA[-_ ]KETO ACID",
                      paste(hsaGS$gs_name, hsaGS$gs_description), ignore.case = TRUE), ]
unique(bcaags$gs_name)

#===========根据匹配的结果，人工筛查======
# 直接关联支链氨基酸（BCAA）代谢的通路向量（R字符向量格式）
bcaa_metabolism_pathways <- c(
  "GOBP_BRANCHED_CHAIN_AMINO_ACID_METABOLIC_PROCESS",
  "GOBP_ISOLEUCINE_METABOLIC_PROCESS",
  "GOBP_L_LEUCINE_CATABOLIC_PROCESS",
  "GOBP_L_LEUCINE_METABOLIC_PROCESS",
  "GOBP_VALINE_CATABOLIC_PROCESS",
  "GOBP_VALINE_METABOLIC_PROCESS",
  "KEGG_MEDICUS_REFERENCE_ISOLEUCINE_DEGRADATION",
  "KEGG_MEDICUS_REFERENCE_LEUCINE_DEGRADATION",
  "KEGG_MEDICUS_REFERENCE_VALINE_DEGRADATION",
  "KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_BIOSYNTHESIS",
  "KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_DEGRADATION",
  "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
  "REACTOME_DISEASES_OF_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
  "WP_LEUCINE_ISOLEUCINE_AND_VALINE_METABOLISM"
)

# 若需仅保留“分解代谢/降解”核心通路（最常用），可使用这个精简版向量：
bcaa_degradation_pathways <- c(
  "GOBP_BRANCHED_CHAIN_AMINO_ACID_METABOLIC_PROCESS",
  "KEGG_VALINE_LEUCINE_AND_ISOLEUCINE_DEGRADATION",
  "REACTOME_BRANCHED_CHAIN_AMINO_ACID_CATABOLISM",
  "WP_LEUCINE_ISOLEUCINE_AND_VALINE_METABOLISM"
)
sum(bcaags$gs_name %in% bcaa_metabolism_pathways)
bcaags = bcaags[bcaags$gs_name %in% bcaa_metabolism_pathways,]
# 将 bcaags 导出为 Excel，指定文件路径和名称
write_xlsx(
  x = bcaags,  # 要导出的数据框
  path = paste(folder_path,"BCAA METABOLIC related genes.xlsx"),  # 输出文件路径+名称（可自定义）
  col_names = TRUE  # 是否保留列名（默认TRUE，建议保留）
)

satabcaags <- select(bcaags,gene_symbol,gs_name,gs_collection)

# 使用str_split_fixed分割为两部分（n=2表示最多分割成2列）
split_result <- str_split_fixed(satabcaags$gs_name, "_", n = 2)
# 2. 第一部分作为前缀列（直接提取）
satabcaags$source <- split_result[, 1]

# 3. 第二部分处理为描述列（下划线替换为空格，首字母大写）
# 替换下划线为空格
description <- gsub("_", " ", split_result[, 2])
# 首字母大写（利用stringr的str_to_title函数）
satabcaags$term <- str_to_title(description)

satabcaags = satabcaags[,-2]

head(satabcaags)


# 按term、gs_collection、source三列组合统计出现次数
term_frequency <- satabcaags %>%
  count(term, gs_collection, source, name = "Number of genes")  # name指定计数列名

# 查看结果
head(term_frequency)
sum(term_frequency$`Number of genes`)
colnames(term_frequency)[2] = "MsigDB"
term_frequency
# 统计去掉重复基因后的基因个数
length(unique(satabcaags$gene_symbol))

term_frequency <- term_frequency %>%
  add_row(
    term = "",       # 第一列值为空字符串
    MsigDB = "",     # 第二列值为空字符串
    source = "",            # 第三列值为空字符串
    `Number of genes` = length(unique(satabcaags$gene_symbol))    # 第四列值是去掉重复的统计
  )
write_xlsx(
  x = term_frequency,  # 要导出的数据框
  path = paste(folder_path,"Statistics of genes related to BCAA METABOLIC.xlsx"),  # 输出文件路径+名称（可自定义）
  col_names = TRUE  # 是否保留列名（默认TRUE，建议保留）
)

# 整理输出gmt文件
library(MedBioInfoCloud) # 该包为自己开发的R包，截止2025-10-10，bug较多，修复后的未push。
gmtinput = satabcaags[,c("term","gene_symbol")]
colnames(gmtinput) = c("term","gene")

# outputGmtFile来自MedBioInfoCloud包，outputGmtFile函数报错，就在function文件夹中加载函数
source("function/outputGmtFile.R")
outputGmtFile(input = gmtinput,description = NA,folder= folder_path,
              filename = "BCAA METABOLIC related genes.gmt")


geneset2gmt(unique(gmtinput$gene),"BCAA METABOLIC related genes",folder= folder_path,
            filename = "BCAA METABOLIC related genes-unique.gmt")

writeLines(unique(gmtinput$gene),file.path(folder_path,"BCAA METABOLIC related genes-unique.txt"))
