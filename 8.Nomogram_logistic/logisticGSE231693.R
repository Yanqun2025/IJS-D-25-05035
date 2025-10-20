
rm(list = ls())

#安装包
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
install.packages(c("rms", "pROC", "ggplot2", "rmda", "precrec"))


# 下载所需要的R包 ----------------------------------------------------------------
# 检查 VIM 包是否已经安装
if (!require("VIM", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("VIM")
}

# 检查 rms 包是否已经安装
if (!require("rms", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("rms")
}

# 检查 nomogramFormula 包是否已经安装
if (!require("nomogramFormula", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("nomogramFormula")
}

# 检查 pROC 包是否已经安装
if (!require("pROC", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("pROC")
}

# 检查 rmda 包是否已经安装
if (!require("rmda", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("rmda")
}

# 检查 PRROC 包是否已经安装（用于PR曲线）
if (!require("PRROC", quietly = TRUE)) {
  # 如果未安装，则使用 install.packages 函数安装
  install.packages("PRROC")
}

# 加载需要的R包 -----------------------------------------------------------------
library(VIM)#缺失值可视化
library(rms)#拟合模型
library(nomogramFormula)#计算列线图得分
library(pROC)#绘制ROC曲线，计算AUC和95%置信区间
library(rmda)#临床决策曲线和临床影响曲线
library(PRROC)#绘制PR曲线

rm(list = ls())
# 载入示例数据 ------------------------------------------------------------------

mydata <- read.csv("dataGSE231693.csv",row.names = 1,sep = ",",header = T)
#mydata <- read.csv("dataGSE81292.csv",row.names = 1,sep = ",",header = T)
mydata_copy <- mydata#数据备份
# 查看数据和简单数据清洗 -------------------------------------------------------------
# 查看数据中的缺失值
aggr(mydata, col=c('skyblue','red'), numbers=TRUE, sortVars=TRUE, labels=names(mydata), cex.axis=.7, gap=3, ylab=c("Histogram of missing data","Percentage"))
# 删除缺失值所在的行
mydata <- na.omit(mydata)
summary(mydata)
#生存变量的处理
table(mydata$status)#检查生存状态
mydata$status <- factor(mydata$status,level=c(0,1),labels=c("Normal","SScILD"))
#最终变量不宜过多，一般 变量数＜阳性时间/10-20


# 开始构建logistic回归模型 ------------------------------------------------------------
#数据打包 
dd = datadist(mydata)
option <- options(datadist = "dd")

#拟合模型
colnames(mydata)#查看列名，选择你要构建模型的变量
formula <- as.formula(status ~ IGFBP2+ABCB1+CXCR2+MEOX1 )
#formula <- as.formula(status ~ KCNJ13 + ANGPTL3+GPER1+XYLT2 )
model <- lrm(formula, # 回归模型的公式,指定自变量和因变量
             data = mydata, maxit=1000,#"tol=1e-9",# 包含所有变量的数据框
             x=TRUE, # logistic回归也称为"广义线性模型",这个参数指定响应变量的二分类
             y=TRUE) # 参数y也是指定因变量是二分类的
model#查看模型具体情况
#1. 模型概况:显示数据集obs数(152)、LR卡方值(29.32)和p值(0.0001),说明模型整体是显著的。R2值为0.239,表现一定的预测能力。
#2. 区分度指数:包括R2(决定系数)、Brier分数(预测精度)、gamma(区分度)、tau-a(区分度)等,用于评估模型的预测能力。值越大越好。
#3. 变量系数:每一列代表一个自变量,从左至右是:
#- Coef:变量的Logistic回归系数,代表变量的权重大小。正值意味着当变量增加时,1的对数几率增加,负值相反。
#- S.E.:系数的标准误,用于后续的Wald检验。
#- Wald Z:系数显著性的Wald统计量,Z越大绝对值越显著。
#- Pr(>|Z|):对应Z值的p值。小于0.05为显著变量。

OR <- exp(model$coefficients)#计算Logistic回归模型中每个自变量的比值比(Odds Ratio, OR)
OR

# 结果可视化 -------------------------------------------------------------------
Nomogram_1 <- nomogram(model,
                       fun = function(x)1/(1+exp(-x)),
                       lp=F,
                       #fun.at = c(0.1,0.3,0.5,0.7,0.9),
                       fun.at = c(0.1,1),
                       #fun.at = c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0),
                       funlabel = "Risk")
plot(Nomogram_1)
# 答疑：
# 在Nomogram图的绘制中,线段长度同时取决于两个因素:
# 1) 变量的回归系数:系数绝对值越大的变量,其线段越长,其他条件相同。
# 2) 变量的取值范围:范围越大的变量,其线段也越长,其他条件相同。

#调整一些参数
plot(Nomogram_1,
     #模型的名称
     xfrac = .35,
     #变量与图形的占比（调整变量与坐标抽距离）
     cex.var = 1.6,
     #变量字体加粗
     cex.axis = 1.4,
     #数轴：字体的大小
     tcl = -0.5,
     #数轴：刻度的长度
     lmgp = 0.3,
     #数轴：文字与刻度的距离
     label.every = 1,
     #数轴：刻度下的文字，1=连续显示，2=隔一个显示一个
     col.grid = gray(c(0.8,0.95)))

#计算列线图评分(要计算评分，数据中不能含有因子变量)
options(option) 
#设置options()函数相关参数
results <- formula_rd(nomogram = Nomogram_1)
#使用formula_rd()函数基于nomogram对象Nomogram_1生成公式formula和相应的数据框rd
mydata$points<-points_cal(formula = results$formula,rd=mydata)
#使用points_cal()函数基于formula公式和原始数据框mydata计算points列,并添加到mydata
head(mydata) 
#查看mydata的数据框的前6行

#可以根据列线图评分（中位数、均值、四分位数）对所有样本进行分组

# 模型评估 -----------------------------------------------------------------
# ROC曲线 -------------------------------------------------------------------
#AUC计算
model_ROC <- glm(formula,data = mydata,family = binomial())
#lrm()函数属于Design包,专门用于拟合Logistic回归模型。
#glm()函数属于stats包,是用于拟合广义线性模型(Generalized Linear Models)的泛用函数,可以拟合Logistic回归、Poisson回归等多种模型。

#type=“response”给出具体的预测概率，而type=“class”按规定的阈值给出分类
mydata$predvalue <- predict(model_ROC,type="response")
# 计算AUC和95%CI
ROC <- roc(mydata$status,mydata$predvalue)
auc(ROC)
ci(auc(ROC))
#绘制ROC曲线
plot(1-ROC$specificities,  
     #x轴为1-Specificity,特异度的补值
     ROC$sensitivities,type = "l", 
     #y轴为ROC$sensitivities,敏感度
     col="red", 
     #线条颜色为红色
     lty=1,
     #线型为实线
     xlab = "1-Specificity",
     #x轴标签为1-Specificity,特异度的补值
     ylab = "Sensitivity",
     #y轴标签为Sensitivity,敏感度
     lwd=2) 
#线条宽度为2
abline(0,1) 
#添加对角线
legend(0.45,0.05,
       # c("AUC of Nomogram:0.8242(95%CI 0.6216-1)"),
       #图例位置及内容
       lty = c(1),   
       text(0.5,0.05, labels = 'Nomogram:AUC=1(95%CI 1-1)',font = 1) ,#0.7,0.05：设置添加的文本位置，0.7代表X轴位置，0.05代表Y轴位置
       #labels = 'AUC:0.7314'：设置添加的文本内容
       #font = 1：设置字体类型（正常，粗体，斜体，粗斜体）
       #图例线型为实线
       lwd = c(2),   
       #图例线条宽度为2
       col = c("red"), 
       #图例颜色为红色
       bty = "0")    


# 分割线 ---------------------------------------------------------------------
#假如你想绘制其中几个变量的ROC曲线，并在同一张图中展示
colnames(mydata)
roc1 <- roc(mydata$status,mydata$predvalue)#模型的ROC
roc2 <- roc(mydata$status,mydata$IGFBP2)#模型的ROC
roc3 <- roc(mydata$status,mydata$ABCB1)#gender变量的ROC
roc4 <- roc(mydata$status,mydata$CXCR2)#KCNJ13变量ROC
roc5 <- roc(mydata$status,mydata$MEOX1)#KCNJ13变量ROC
plot(roc1, 
     #roc1为ROC对象,用于绘制ROC曲线图
     col="red",  
     #线条颜色为红色
     print.auc=F, 
     #在图中打印AUC值
     print.thres=T,
     #在图中打印最佳切割点的阈值
     lty=1,  
     #线型为实线
     xlab = "Specificity",
     #x轴标签为Specificity,特异度
     ylab = "Sensitivity", 
     #y轴标签为Sensitivity,敏感度
     lwd=2)  
#线条宽度为2
plot(roc2, add=TRUE, col="#99DD98")
plot(roc3, add=TRUE, col="#8F94E0")
plot(roc4, add=TRUE, col="#EE7600")
plot(roc5, add=TRUE, col="#1FAAD2")
#简单计算另外两个变量的AUC和95%CI
auc(roc2)
ci(auc(roc2))
auc(roc3)
ci(auc(roc3))
auc(roc4)
ci(auc(roc4))
auc(roc5)
ci(auc(roc5))
#添加图例
legend("bottomright",legend=c("Nomogram:1(95%CI 1-1)",
                              "IGFBP2:0.96(95%CI 0.905-1)",
                              "ABCB1:0.98(95%CI 0.948-1)",
                              "CXCR2:0.92(95%CI 0.827-1)",
                              "MEOX1:0.97(95%CI 0.931-1)",),
       col=c("red","#99DD98","#8F94E0","#EE7600","#1FAAD2"),
       lty=1,
       lwd=3)


# 校准曲线 ---------------------------------------------------------------------
cal <- calibrate(model,method = "boot",B=1000)
# 使用calibrate()函数基于bootstrap方法对模型model进行校准,bootstrap重复次数为1000
plot(cal, 
     #绘制cal校准对象的校准曲线图
     xlim=c(0,1),  
     #x轴范围从0到1
     ylim=c(0,1), 
     #y轴范围从0到1
     xlab="Predicted Probability",
     #x轴标签为Predicted Probability,预测概率
     ylab="Observed Probability", 
     #y轴标签为Observed Probability,观察概率
     subtitles=FALSE) 
#不显示子标题

# =============================================================================
# PR曲线 (精确率-召回率曲线) - 新增部分
# =============================================================================
cat("\n=== PR曲线分析 ===\n")

# 将状态转换为数值型
status_numeric <- as.numeric(mydata$status) - 1  # Normal=0, SScILD=1

# 使用PRROC包计算PR曲线
pr_curve <- pr.curve(scores.class0 = mydata$predvalue[status_numeric == 1],
                     scores.class1 = mydata$predvalue[status_numeric == 0],
                     curve = TRUE)

# 绘制PR曲线
plot(pr_curve,
     main = paste("Precision-Recall Curve\nAUPRC =", 
                  round(pr_curve$auc.integral, 3)),
     color = "red",
     lwd = 2,
     auc.main = FALSE,
     xlab = "Recall (Sensitivity)",
     ylab = "Precision (PPV)")

# 添加基准线（随机猜测的精确率）
baseline_precision <- mean(status_numeric)
abline(h = baseline_precision, col = "red", lty = 2, lwd = 1)
legend("topright", 
       legend = c(paste("PR Curve (AUPRC =", round(pr_curve$auc.integral, 3), ")"),
                  paste("Baseline (", round(baseline_precision, 3), ")")),
       col = c("purple", "red"), 
       lty = c(1, 2), 
       lwd = 2,
       cex = 0.8)

# 输出PR曲线相关指标
cat("PR曲线指标:\n")
cat("AUPRC (PR曲线下面积):", round(pr_curve$auc.integral, 4), "\n")
cat("基线精确率 (随机猜测):", round(baseline_precision, 4), "\n")
cat("病例比例:", round(mean(status_numeric), 4), "\n")

# =============================================================================
# 备选PR曲线计算方法（如果PRROC包有问题）
# =============================================================================
# 手动计算PR曲线数据
calculate_pr_manual <- function(predictions, labels) {
  thresholds <- seq(0, 1, by = 0.01)
  precision <- numeric(length(thresholds))
  recall <- numeric(length(thresholds))
  
  for(i in seq_along(thresholds)) {
    threshold <- thresholds[i]
    pred_class <- ifelse(predictions >= threshold, 1, 0)
    
    tp <- sum(pred_class == 1 & labels == 1)
    fp <- sum(pred_class == 1 & labels == 0)
    fn <- sum(pred_class == 0 & labels == 1)
    
    precision[i] <- ifelse((tp + fp) > 0, tp / (tp + fp), 1)
    recall[i] <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
  }
  
  return(data.frame(threshold = thresholds, precision = precision, recall = recall))
}

# 计算PR数据
pr_data <- calculate_pr_manual(mydata$predvalue, status_numeric)

# 计算AUPRC（手动）
auprc_manual <- 0
valid_pr <- pr_data[complete.cases(pr_data), ]
if(nrow(valid_pr) > 1) {
  for(i in 2:nrow(valid_pr)) {
    if(valid_pr$recall[i] >= valid_pr$recall[i-1]) {
      auprc_manual <- auprc_manual + (valid_pr$recall[i] - valid_pr$recall[i-1]) * 
        (valid_pr$precision[i] + valid_pr$precision[i-1]) / 2
    }
  }
}

cat("手动计算AUPRC:", round(auprc_manual, 4), "\n")

# 临床决策曲线和临床影响曲线 -----------------------------------------------------------
model_DCA <- decision_curve(formula, 
                            #公式formula为模型的公式 
                            data = mydata_copy, 
                            #data为模型拟合的数据集 
                            family = binomial(link = 'logit'), 
                            #模型属于二项式Logistic回归  
                            thresholds = seq(0,1,by=0.01),  
                            #阈值范围从0到1,间隔为0.01
                            confidence.intervals = 0.95, 
                            #置信区间为95%
                            study.design = 'case-control', 
                            #研究设计为病例对照研究 
                            population.prevalence = 0.6)  
#人群基线发病概率为0.6
#DCA曲线
plot_decision_curve(model_DCA,  
                    #绘制model_DCA的决策曲线图 
                    curve.names = c('Nomogram'), 
                    #曲线名称为Nomogram 
                    xlim = c(0,1.0),   
                    #x轴范围0到1 
                    cost.benefit.axis = FALSE,  
                    #不显示成本效益坐标轴 
                    col = c('red'),   
                    #曲线颜色为红色
                    confidence.intervals =FALSE, 
                    #不显示置信区间 
                    standardize = FALSE) 
#不进行标准化
#临床影响曲线
plot_clinical_impact(model_DCA, 
                     #绘制临床影响曲线图
                     population.size = 1000,  
                     #总人群规模为1000人 
                     cost.benefit.axis = T,    
                     #显示成本效益坐标轴 
                     n.cost.benefits = 8, 
                     #成本效益轴分为8段 
                     col = c('red','blue'), 
                     #红色代表病例,蓝色代表对照 
                     confidence.intervals = F) 
#不显示置信区间

# =============================================================================
# 综合性能指标输出
# =============================================================================
cat("\n=== 模型综合性能指标 ===\n")
cat("ROC AUC:", round(auc(ROC), 4), "\n")
cat("PR AUC (AUPRC):", round(pr_curve$auc.integral, 4), "\n")
cat("病例比例:", round(mean(status_numeric), 4), "\n")

# 计算其他性能指标
pred_class <- ifelse(mydata$predvalue > 0.5, 1, 0)
conf_matrix <- table(Predicted = pred_class, Actual = status_numeric)

accuracy <- sum(diag(conf_matrix)) / sum(conf_matrix)
sensitivity <- ifelse(sum(conf_matrix[2,]) > 0, conf_matrix[2,2] / sum(conf_matrix[2,]), 0)
specificity <- ifelse(sum(conf_matrix[1,]) > 0, conf_matrix[1,1] / sum(conf_matrix[1,]), 0)
precision <- ifelse(sum(conf_matrix[,2]) > 0, conf_matrix[2,2] / sum(conf_matrix[,2]), 0)
f1_score <- ifelse((sensitivity + precision) > 0, 2 * sensitivity * precision / (sensitivity + precision), 0)

cat("准确率:", round(accuracy, 4), "\n")
cat("敏感性:", round(sensitivity, 4), "\n")
cat("特异性:", round(specificity, 4), "\n")
cat("精确率:", round(precision, 4), "\n")
cat("F1 Score:", round(f1_score, 4), "\n")rm(list = ls())

