#f1 = glmnet(x, y, family="binomial", nlambda=100, alpha=1) #这里alpha=1为LASSO回归，如果等于0就是岭回归
#参数 family 规定了回归模型的类型：
#family="gaussian" 适用于一维连续因变量（univariate）
#family="mgaussian" 适用于多维连续因变量（multivariate）
#family="poisson" 适用于非负次数因变量（count）
#family="binomial" 适用于二元离散因变量（binary）
#family="multinomial" 适用于多元离散因变量（category）
#我们这里结局指标是2分类变量，所以使用binomial
#print(f1)#把f1结果输出

library(tidyverse)
library(broom)
library(glmnet)
rm(list = ls())

k<-read.csv("GSE231693_16gene_data.csv",row.names = 1)
states<-as.matrix(k)
x<-states[,-1]  ##X是自变量
y<-states[,1]   ##y是分组信息
cvfit=cv.glmnet(x,y,type.measure = "mse",nfolds = 5,alpha=1)

pdf(file=paste0("1.", "lassomap.pdf"),height=7,width=8)
plot(cvfit)
dev.off()

cvfit$lambda.min
c(cvfit$lambda.min, cvfit$lambda.1se)
lasso<-glmnet(x,y,family="binomial",alpha=1,nlambda = 100)
coef(lasso, s=c(0.03089094 ,0.11362860))
print(lasso) #结果中依次特征数，偏差解释比，参数λ，通常看最后一
plot(lasso,label=T) #L1范数

pdf(file=paste0("1.", "lassomap2.pdf"),height=7,width=8)
plot(lasso,xvar="lambda",label=T) #lambda参数
dev.off()

pdf(file=paste0("1.", "lassomap3.pdf"),height=7,width=8)
lasso.coef<-predict(lasso,s=0.4,type="coefficients") #回归系数
plot(lasso,xvar="dev",label=T) #解释偏差和回归系数的关系
dev.off()

pdf(file=paste0("1.", "lassomap4.pdf"),height=7,width=8)
lasso.y<-predict(lasso,newx=x,type="response",s=0.4) #拟合
plot(lasso.y,y,xlab="Predicted",ylab="Actual",main="Lasso Regression")
dev.off()



###以下是盛夏的果实代码，根据lambda.min筛选hubgene及提取表达矩阵
# 根据lambda值，确定哪些变量应该被保留
coef_cv <- coef(cvfit, s =cvfit$lambda.min)
coef_cv 
# 根据回归系数计算OR值
exp(coef_cv)#自然对数的指数函数，它的定义为 exp(x) = e^x，其中 e 是自然对数的基数（约等于 2.718）。


# 把既定Lambda下有意义的变量提取出来 ----------------------------------------------------
coef_cv <- as.matrix(coef_cv)# 先转为矩阵
coef_cv <- data.frame(coef_cv)# 再转为数据框

coef_cv$OR <- exp(coef_cv$s1)# 计算每一个变量的OR值
nonzero_vars <- rownames(coef_cv[coef_cv$OR != 1, ])# OR值不为1的就是我们要筛选的变量
nonzero_vars <- nonzero_vars [2:10]#去除截距项，根据你自己获得的变量数量修改

# 构建筛选获得变量的表达矩阵
lasso_data <-k[,nonzero_vars]
write.csv(lasso_data,file = "lasso_data.csv")
