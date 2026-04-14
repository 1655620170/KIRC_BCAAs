folder_path <- "output/02_Deseq2/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

library(readxl)
library(DESeq2)
library(dplyr)
library(ggvenn)

load("data/TCGA-KIRC-STARdata.Rdata")
bcaa_gene <- read.table("output/01_getMF_geneset/BCAA METABOLIC related genes-unique.txt")
colnames(bcaa_gene) <- "Gene Symbol"
BCAA_gene <- as.character(bcaa_gene$"Gene Symbol")


countdata = STARdata[["count"]]
trimmed_names <- sapply(strsplit(colnames(countdata)[-1:-3], "-"), function(x) {
  paste(x[1:4], collapse = "-") })
colnames(countdata)[-1:-3] <- trimmed_names
any(duplicated(trimmed_names))
countdata_clean <- countdata[, !duplicated(names(countdata))]
count <- countdata_clean %>%
  filter(gene_type == "protein_coding") %>%
  group_by(gene_name) %>%
  summarise(across(where(is.numeric), sum), .groups = "drop") %>%
  column_to_rownames("gene_name")

sample_names <- colnames(count)
is_normal <- grepl("-11A$", sample_names)  # $ 表示结尾
sample_type <- ifelse(is_normal, "Normal", "Tumor")
sample_info <- data.frame(
  sample_id = sample_names,
  Group = sample_type,
  stringsAsFactors = TRUE)  # 防止转为因子（可选）
table(sample_info$Group)
save(count, sample_info, file = file.path(folder_path,"count_sample_info.Rdata"))


############差异分析
ds = DESeqDataSetFromMatrix(countData=count,
                            colData=sample_info,
                            design= ~ Group)
ds$Group = relevel(ds$Group, ref = "Normal")
keep = rowSums(counts(ds)) >= 1.5*ncol(count)
count = count[keep, ]
ds = DESeq(ds, test="Wald", sfType="poscount")
sizeFactors(ds)
res = results(ds, contrast = c("Group", "Tumor", "Normal"))
res = results(ds)
class(res)
res = as.data.frame(res)
res = na.omit(res)
head(res)
res$sig1.5 = ifelse(res$padj > 0.05 | abs(res$log2FoldChange) < 1.5,"No",
                 ifelse(res$log2FoldChange > 0,"Up","Down"))
table(res$sig1.5)

DEGs <- rownames(res)[res$sig2 !="No"]
BCAAs_DEGs <- intersect(DEGs,BCAA_gene)
BCAA_res <- res[BCAAs_DEGs,]
table(BCAA_res$sig4)

#######FC>1，1.5，2, 4  BCAAs_DEGs:30 ，13 ，6 , 0
venn1 <- list(DEGs = DEGs,BCAAs = BCAA_gene)
p <- ggvenn(venn1) +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(t = 1, r = 1, b = 1, l = 1, unit = "cm")
  ) +
  labs(title = "Venn Diagram of DEGs and BCAAs FC>2") +
  coord_cartesian(expand = TRUE)
print(p)

save(res,BCAAs_DEGs, file = file.path(folder_path,"res_BCAAs_DEGs.rdata"))


###火山图可视化#################
colour = c("#00008B", "#808080","#DC143C")
ggplot(data = res, aes(x = log2FoldChange,
                       y = -log10(padj),
                       colour = sig1)) +
  geom_point(alpha = 1,size=2) +
  scale_color_manual(values = colour) +
  theme_bw() +
  theme(axis.title=element_text(size=15,face="plain",color="black"),
        axis.text = element_text(size=12,face="plain",color="black"),
        legend.title = element_blank(),
        legend.background = element_blank(),
        panel.background = element_rect(fill = "transparent",
                                        colour = "black"),
        plot.background = element_blank(),
        plot.title = element_text(size=15,
                                  lineheight=.8,
                                  hjust=0.5, face="plain"),
        legend.margin = margin(t = 0, r = 0, b = 0, l = 0,
                               unit = "pt"))+
  labs(title = "Tumor vs. Normal")+
  ylab(expression(-log[10]("padj"))) +
  xlab(expression(log[2]("Fold Change"))) +
  geom_vline(xintercept = c(-1, 1),
             lty = 2,
             col = "black",
             lwd = 0.3) +
  geom_hline(yintercept = -log10(0.05),
             lty = 2,
             col = "black",
             lwd = 0.3)
