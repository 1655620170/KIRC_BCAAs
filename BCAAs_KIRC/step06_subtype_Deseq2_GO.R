folder_path <- "output/05_SubtypesDeseq2_GO/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)
library(DESeq2)
library(dplyr)
library(ggvenn)
library(ggplot2)

###############对count改名####
sub_count <- count[, rownames(subtype_df)]
dds <- DESeqDataSetFromMatrix(
  countData = sub_count,       # 原始计数数据
  colData = subtype_df,         # 样本信息
  design = ~ subtype          # 设计公式，指定分组变量
)
dds <- DESeq(dds)
# 提取差异表达结果
sub_res <- results(dds)
class(sub_res)
sub_res<-as.data.frame(sub_res)
sub_res<-na.omit(sub_res)
head(sub_res)
sub_res$sig = ifelse (sub_res$padj > 0.05 | abs(sub_res$log2FoldChange) <2,"No",
                      ifelse(sub_res$log2FoldChange > 0, "Up", "Down") )
table(sub_res$sig)
#####down:up , 52:143
gene <- rownames(sub_res)[sub_res$sig != "No"]

save(sub_count,sub_res,gene,file = file.path(folder_path,"Subtypes_Deseq2_result.Rdata"))




###火山图可视化#################
colour = c("#00008B", "#808080","#DC143C")
ggplot(data = sub_res, aes(x = log2FoldChange,
                           y = -log10(padj),
                           colour = sig)) +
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
  labs(title = "sub1 vs. sub2")+
  ylab(expression(-log[10]("padj"))) +
  xlab(expression(log[2]("Fold Change"))) +
  geom_vline(xintercept = c(-2, 2),
             lty = 2,
             col = "black",
             lwd = 0.3) +
  geom_hline(yintercept = -log10(0.05),
             lty = 2,
             col = "black",
             lwd = 0.3)




########富集分析##########
##########geneid转换
library(clusterProfiler)
diffgene2ent <- bitr(gene,
                     fromType="SYMBOL",
                     toType="ENTREZID",
                     OrgDb="org.Hs.eg.db")
head(diffgene2ent)
# GO富集分析
go_BP <- enrichGO(diffgene2ent$ENTREZID,
                  'org.Hs.eg.db',
                  ont="BP",
                  pvalueCutoff=0.01,
                  qvalueCutoff = 0.2)
go_MF <- enrichGO(diffgene2ent$ENTREZID,
                  'org.Hs.eg.db',
                  ont="MF",
                  pvalueCutoff=0.01,
                  qvalueCutoff = 0.2)
go_CC <- enrichGO(diffgene2ent$ENTREZID,
                  'org.Hs.eg.db',
                  ont="CC",
                  pvalueCutoff=0.01,
                  qvalueCutoff = 0.2)

barplot(go_BP,drop=TRUE,showCategory = 6,title = "GO_BP")
barplot(go_MF,drop=TRUE,showCategory = 6,title = "GO_MF")
barplot(go_CC,drop=TRUE,showCategory = 6,title = "GO_CC")


options(timeout = 300)  # 单位：秒
R.utils::setOption( "clusterProfiler.download.method",'auto' )
############KEGG######
eKEGG <- enrichKEGG(
  gene = diffgene2ent$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.01,
  qvalueCutoff = 0.2
)
barplot(eKEGG, drop = TRUE, showCategory = 6, title = "KEGG Pathway Enrichment",color = "p.adjust"  )






