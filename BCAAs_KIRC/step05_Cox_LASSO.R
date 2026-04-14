###使用30做回归， 去掉多因素

folder_path <- "output/04_Cox_LASSO/"
dir.create(
  path = folder_path,    # 目标文件夹路径
  recursive = TRUE,     # 允许创建多级文件夹（如先创建output，再创建子文件夹）
  showWarnings = FALSE  # 若文件夹已存在，不显示警告信息
)

############################单因素回归分析######################################################
pfilter <- 0.005
uniresult <- data.frame(
  gene = character(),
  HR = numeric(),
  L95CI = numeric(),
  H95CI = numeric(),
  pvalue = numeric(),
  stringsAsFactors = FALSE
)
for(i in colnames(train_set_DEGs)[4:ncol(train_set_DEGs)]){
  unicox <- coxph(Surv(time = surTime, event = vitalStat) ~ train_set_DEGs[,i], data = train_set_DEGs)
  unisum <- summary(unicox)
  pvalue <- round(unisum$coefficients[,5],3)
  if(pvalue < pfilter){
    uniresult <- rbind(uniresult,
                       cbind(gene=i,
                             HR=unisum$coefficients[,2],
                             L95CI=unisum$conf.int[,3],
                             H95CI=unisum$conf.int[,4],
                             pvalue=unisum$coefficients[,5]
                       ))
  }
}
unigene <- subset(train_set_DEGs,select = c("vitalStat","surTime",uniresult$gene))
save(uniresult,unigene, file=file.path(folder_path,"unicox.Rdata"))


# 转换数据类型
uniresult$HR     <- as.numeric(as.character(uniresult$HR))
uniresult$L95CI  <- as.numeric(as.character(uniresult$L95CI))
uniresult$H95CI  <- as.numeric(as.character(uniresult$H95CI))
uniresult$pvalue <- as.numeric(as.character(uniresult$pvalue))

# 按 HR 排序
uniresult <- uniresult %>%
  arrange(HR)

# 添加基因标签（带 p 值）
uniresult$label <- paste0(uniresult$gene, "\n(p = ",
                          sprintf("%.2e", uniresult$pvalue), ")")

# 创建森林图
p <- ggplot(uniresult, aes(x = reorder(gene, HR), y = HR)) +
  geom_point(size = 3, color = "red") +
  geom_errorbar(aes(ymin = L95CI, ymax = H95CI), width = 0.2, color = "blue") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray30") +
  coord_flip() +  # 横向显示基因名（更易读）
  labs(
    x = "Gene",
    y = "Hazard Ratio (HR)",
    title = "Univariate Cox Regression: Significant Genes (p < 0.005)",
    subtitle = "Error bars represent 95% confidence intervals"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "italic")  # 基因名斜体（可选）
  )
print(p)



########################################lasso回归分析############################
unigene_exp <- as.matrix(unigene[, -c(1, 2), drop = FALSE])
class(unigene_exp)  # 若输出为"list"，则需转换
surv_obj <- Surv(time = unigene$surTime, event = unigene$vitalStat)
set.seed(123)
cvfit <- cv.glmnet(
  x = unigene_exp,
  y = surv_obj,
  family = "cox",
  nfolds = 10,
  type.measure = "deviance",
  nlambda = 50,
  lambda.min.ratio = 0.05,
)
coef_1se <- coef(cvfit, s = "lambda.1se")
genes_1se <- rownames(coef_1se)[as.vector(coef_1se) != 0]  ########结果0
coef_min <- coef(cvfit, s = "lambda.min")
genes_min <- rownames(coef_min)[as.vector(coef_min) != 0]  ######结果7

################################循环挑选最有lambda
if (length(genes_1se) < 2 || length(genes_1se) > 8) {
  lambda_candidates <- seq(cvfit$lambda.1se, cvfit$lambda.min, length.out = 20)
  selected_genes <- NULL
  for (l in lambda_candidates) {
    coef_temp <- coef(cvfit, s = l)
    genes_temp <- rownames(coef_temp)[as.vector(coef_temp) != 0]
    if (length(genes_temp) <= 8 && length(genes_temp) > 2) {
      selected_genes <- genes_temp
      best_lambda <- l
      break
    }
  }
  if (is.null(selected_genes)) {
    warning("无法找到恰好 ≤8 个基因的 lambda，使用 lambda.1se 最接近结果")
    selected_genes <- genes_1se
  }
} else {
  selected_genes <- genes_1se
  best_lambda <- cvfit$lambda.1se
}
cat("最终筛选出", length(selected_genes), "个基因:\n")
print(selected_genes)
cat("使用的 lambda =", best_lambda, "\n")
lassogene <- unigene[, c("vitalStat", "surTime", selected_genes), drop = FALSE]
save(lassogene, selected_genes, cvfit, best_lambda, file = file.path(folder_path,"LASSO.rdata"))


############################LASSO 路径图
plot(cvfit, main = "")
title(main = "LASSO Path (Cox Model)",line = 2.5)
abline(v = -log(cvfit$lambda.min), col = "red", lty = 2, lwd = 2)
abline(v = -log(cvfit$lambda.1se), col = "blue", lty = 2, lwd = 2)
abline(v = -log(best_lambda), col = "green", lty = 2, lwd = 2)
legend("topright",
       legend = c(paste("lambda.min (red):", round(cvfit$lambda.min, 5)),
                  paste("lambda.1se (blue):", round(cvfit$lambda.1se, 5)),
                  paste("best_lambda (green):", round(best_lambda, 5))),
       bty = "n")


###################### 绘制交叉验证误差曲线
plot(log(cvfit$lambda), cvfit$cvm,
     type = "l", # 'l' 表示线条图
     col = "black",
     lwd = 2,
     xlab = "Log(λ)",
     ylab = "Partial Likelihood Deviance",
     main = "Cross-Validation Error")
upper <- cvfit$cvm + cvfit$cvsd
lower <- cvfit$cvm - cvfit$cvsd
lines(log(cvfit$lambda), upper, col = "purple", lty = 2,lwd = 2)
lines(log(cvfit$lambda), lower, col = "purple", lty = 2, lwd = 2)
abline(v = log(cvfit$lambda.min), col = "red", lty = 2, lwd = 2)
abline(v = log(cvfit$lambda.1se), col = "blue", lty = 2, lwd = 2)
abline(v = log(best_lambda), col = "green", lty = 2, lwd = 2)
# 添加图例
legend("topright",
       legend = c("Error",
                  "Upper",
                  "Lower",
                  "lambda.min",
                  "lambda.1se",
                  "best_lambda"),
       col = c("black", "purple", "purple", "red", "blue","green"),
       lty = c(1, 2, 2, 2, 2, 2),
       lwd = 2,
       bty = "n")


#####图3:系数非零个数随 lambda 变化
plot(cvfit$glmnet.fit, main = "",xvar = "lambda", label = TRUE)
title(main = "Coefficients Paths ",line = 2.5)
abline(v = -log(cvfit$lambda.min), col = "red", lty = 2, lwd = 2)
abline(v = -log(cvfit$lambda.1se), col = "blue", lty = 2, lwd = 2)
abline(v = -log(best_lambda), col = "green", lty = 2, lwd = 2)
legend("topright",
       legend = c("lambda.min(red)",
                  "lambda.1se(blue) ",
                  "best_lambda(green)"),
       bty = "n")












###############################################################################
###########################多因素COX回归#############################################
multicox <- coxph(Surv(time = surTime, event = vitalStat) ~ ., data = lassogene)
multisum <- summary(multicox)
gene <- colnames(lassogene)[3:ncol(lassogene)]
HR <- multisum$coefficients[,2]
L95CI <- multisum$conf.int[,3]
H95CI <- multisum$conf.int[,4]
pvalue <- multisum$coefficients[,5]
multiresult <- data.frame(gene=gene,
                          HR=HR,
                          L95CI=L95CI,
                          H95CI=H95CI,
                          pvalue=pvalue)
finalgene <- multiresult[multiresult$pvalue<0.05,]$gene
multigene <- subset(lassogene, select = c("surTime", "vitalStat", finalgene))
save(finalgene,multigene,multiresult,file = file.path(folder_path,"多因素结果.Rdata"))

##################多因素森林图####################
ggforest(multicox,
         data = lassogene,
         main = "Hazard ratio",
         cpositions = c(0.02,0.22,0.82),
         fontsize = 0.8,
         refLabel = "reference",
         noDigits = 2)





