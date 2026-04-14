#############跳过多因素回归，直接使用LASSO的3个基因构建，测试集使用的分组指标是训练集的,结果良好
folder_path <- "output/06_model/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

library(survival)
library(pheatmap)
library(timeROC)
multicox2 <- coxph(Surv(time = surTime, event = vitalStat) ~ ., data = lassogene)
multisum2 <- summary(multicox2)
coef <- as.matrix(as.numeric(multisum2$coefficients[,1])) # 提取每一个基因的系数
gene_exp <- as.matrix(lassogene[ ,-c(1:2)])
risk_score <- gene_exp %*% coef
data <- cbind(lassogene, risk_score)
data$group <- ifelse(data$risk_score > median(data$risk_score), 'High-Score', 'Low-Score')
median <- median(data$risk_score)
table(data$group)


##########
fit <- survfit(Surv(surTime,vitalStat) ~data$group,data=data)
ggsurvplot(fit,
           data = data,
           legend.title="TrainSet Risk Score",
           legend.labs = c("High_Score","Low_Score"),
           risk.table = FALSE,
           pval = TRUE,
           conf.int = TRUE,
           xlim = c(0,12),
           xlab = "Time(years)",
           break.time.by = 3,
           ggtheme = theme_minimal()
)

###################风险评分分布
p1_data <- data.frame(patientid=1:nrow(data),riskscore=data$risk_score,riskgroup=data$group)
p1=ggplot(p1_data,aes(x=patientid,y=riskscore))+geom_point(aes(colour = riskgroup))+
  scale_color_manual(values = c("red","green"))+
  theme_bw()+labs(x="Patient Id(increasing risk score)",y="Risk score")+
  geom_hline(yintercept = median(p1_data$riskscore),color="black",linetype="dotted",linewidth=0.8)+
  geom_vline(xintercept = sum(p1_data$riskgroup=="Low-Score"),color="black",linetype="dotted",linewidth=0.8)
print(p1)

############热图########
data$group <- factor(data$group, levels = c("Low-Score", "High-Score"))
data_sorted <- data[order(data$group), ]
p3_data <- t(data_sorted[, 3:5])
group <- data.frame(group = data_sorted$group)
rownames(group) <- rownames(data_sorted)
p3 <- pheatmap(p3_data,
               annotation_col = group,
               show_colnames = FALSE,
               show_rownames = TRUE,
               fontsize = 8,
               color = colorRampPalette(c('#0000ff', '#ffffff', '#ff0000'))(50),
               annotation_legend = TRUE,
               scale = "row",
               cluster_rows = FALSE,
               cluster_cols = FALSE
)

##############训练集ROC#########
str(data)
ROC <- timeROC(T = data$surTime,       # 生存时间变量
               delta = data$vitalStat,  # 事件指示变量（0=未发生，1=发生）
               marker = data$risk_score, # 预测标记变量（风险评分）
               cause = 1,               # 阳性结局的编码
               weighting = "marginal",  # 计算方法：边际权重
               times = c(1, 3, 5),      # 时间点（例如1年、3年、5年）
               iid = FALSE               # 如果是天数，则设置为TRUE
)
plot(ROC,
     time=1, col="red", lty=1, lwd=2, title = "")
plot(ROC,
     time=3, col="blue", add=TRUE, lty=1, lwd=2)
plot(ROC,
     time=5, col="orange", add=TRUE, lty=1, lwd=2)
legend("bottomright",
       c(paste0("AUC at 1 year: ", round(ROC[["AUC"]][1], 2)),
         paste0("AUC at 3 year: ", round(ROC[["AUC"]][2], 2)),
         paste0("AUC at 5 year: ", round(ROC[["AUC"]][3], 2))),
       col=c("red", "blue", "orange"),
       lty=1,
       lwd=2,
       bty = "n")



#####################测试集###################################################
test_set <- test_set[,c("surTime","vitalStat",selected_genes)]
gene_exp <- as.matrix(sapply(subset(test_set, select = selected_genes), as.numeric))
risk_score <- gene_exp %*% coef
test_set <- cbind(test_set , risk_score)
test_set$group <- ifelse(test_set$risk_score > median,"High-Score","Low-Score")
data1 <- test_set
table(data1$group)



fit <- survfit(Surv(surTime,vitalStat) ~ data1$group,data=data1)
ggsurvplot(fit,
           data = data1,
           legend.title="test_set  Risk Score",
           legend.labs = c("High_Score","Low_Score"),
           risk.table = FALSE,
           pval = TRUE,
           conf.int = TRUE,
           xlim = c(0,12),
           break.time.by = 3,
           ggtheme = theme_minimal())
##############测试集ROC###################
str(data1)
ROC <- timeROC(T = data1$surTime,       # 生存时间变量
               delta = data1$vitalStat,  # 事件指示变量（0=未发生，1=发生）
               marker = data1$risk_score, # 预测标记变量（风险评分）
               cause = 1,               # 阳性结局的编码
               weighting = "marginal",  # 计算方法：边际权重
               times = c(1, 3, 5),      # 时间点（例如1年、3年、5年）
               iid = FALSE               # 如果是天数，则设置为TRUE
)
plot(ROC,
     time=1, col="red", lty=1, lwd=2, title = "")
plot(ROC,
     time=3, col="blue", add=TRUE, lty=1, lwd=2)
plot(ROC,
     time=5, col="orange", add=TRUE, lty=1, lwd=2)
legend("bottomright",
       c(paste0("AUC at 1 year: ", round(ROC[["AUC"]][1], 2)),
         paste0("AUC at 3 year: ", round(ROC[["AUC"]][2], 2)),
         paste0("AUC at 5 year: ", round(ROC[["AUC"]][3], 2))),
       col=c("red", "blue", "orange"),
       lty=1,
       lwd=2,
       bty = "n")
###################################风险评分分布
p1_data <- data.frame(patientid=1:nrow(data1),riskscore=data1$risk_score,riskgroup=data1$group)
p1=ggplot(p1_data,aes(x=patientid,y=riskscore))+geom_point(aes(colour = riskgroup))+
  scale_color_manual(values = c("red","green"))+
  theme_bw()+labs(x="Patient Id(increasing risk score)",y="Risk score")+
  geom_hline(yintercept = median(p1_data$riskscore),color="black",linetype="dotted",linewidth=0.8)+
  geom_vline(xintercept = sum(p1_data$riskgroup=="Low-Score"),color="black",linetype="dotted",linewidth=0.8)
print(p1)
############热图###############
data1$group <- factor(data1$group, levels = c("Low-Score", "High-Score"))
data_sorted <- data1[order(data1$group), ]
p3_data <- t(data_sorted[, 3:5])
group <- data.frame(group = data_sorted$group)
rownames(group) <- rownames(data_sorted)
p3_data <- as.matrix(p3_data, as.numeric)
p3 <- pheatmap(p3_data,
               annotation_col = group,
               show_colnames = FALSE,
               show_rownames = TRUE,
               fontsize = 8,
               color = colorRampPalette(c('#0000ff', '#ffffff', '#ff0000'))(50),
               annotation_legend = TRUE,
               scale = "row",
               cluster_rows = FALSE,
               cluster_cols = FALSE
)



folder_path <- "output/04_Cox_LASSO/"
save(data, data1, coef, file = file.path(folder_path,"模型数据.rdata"))



