library(caret)

library(shape)
display.progress = function (index, totalN, breakN=20) {
  if ( index %% ceiling(totalN/breakN)  ==0  ) {
    cat(paste(round(index*100/totalN), "% ", sep=""))
  }
}

k<-read.csv("GSE231693_16gene_data.csv",row.names = 1)
set.seed(19991018) # 设置种子
control <- rfeControl(functions = rfFuncs, # 选择随机森林；详细可参考http://topepo.github.io/caret/recursive-feature-elimination.html#rfe
                      method = "LGOCV", # 选择交叉验证法
                      number = 10) # 10折交叉验证
tmp <- k
candidate.gene<-colnames(k)
results <- rfe(x = tmp[,-1], 
             y =as.factor(k$SSc.ILD),
               metric = "Accuracy",
               sizes = 1:(length(candidate.gene)-2), # 步长为1，速度较慢请耐心（约2小时）
               rfeControl = control)
final.gene <- predictors(results) # 取出最终基因
write.table(final.gene,"output_selected features.txt",sep = "\t",row.names = F,col.names = F,quote = F)

accres <- results$results # 取出迭代结果
write.table(accres, "output_accuracy result.txt", sep = "\t", row.names = F,col.names = T,quote = F)


# 设置颜色
jco <- c("#2874C5","#EABF00")

# 图1：随机森林准确性图
pdf(file = "accuracy.pdf", width = 6, height = 4.5)
par(bty="o", mgp = c(2,0.5,0), mar = c(3.1,4.1,2.1,2.1),tcl=-.25,las = 1)
index <- which.max(accres$Accuracy) # 取出准确率最大时的索引（基因个数）
## 画圈圈
plot(accres$Variables,
     accres$Accuracy,
     ylab = "",
     xlab = "Number of genes",
     col = "steelblue")
## 添加连线
lines(accres$Variables,accres$Accuracy,col = "steelblue")
## 定位最大值
points(index, accres[index,"Accuracy"],
       col = "steelblue",
       pch = 19,
       cex = 1.2)
## 补Y轴坐标（在plot时候写会和axis文字重叠）
mtext("Accuracy (Repeated Cross-Validation)",side = 2,line = 2.5, las = 3)
## 添加好看滴箭头 
Arrows(x0 = index-1, x1 = index -0.5,##xo, yo 指定起始点的x和y坐标，x1, y1 指定终止点的x和y坐标
       y0 = accres[index,"Accuracy"], y1 = accres[index,"Accuracy"],
       arr.length = 0.2,
       lwd = 2,
       col = "black",
       arr.type = "triangle")
## 添加基因数目信息
text(x = index -1,
     y = accres[index,"Accuracy"],
     labels = paste0("N=",index),
     pos = 2)
invisible(dev.off())

 