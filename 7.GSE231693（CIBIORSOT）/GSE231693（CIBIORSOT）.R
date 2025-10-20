

rm(list=ls(all=TRUE))
# 安装和加载CIBERSORT包 ---------------------------------------------------------
library(CIBERSORT)
library(ggplot2)#绘图
library(pheatmap)#绘制热图
library(ggpubr)#堆积比例图
library(reshape2)#数据处理
library(tidyverse)#数据处理

# 准备数据:转录组+免疫细胞类型列表+分组数据 -------------------------------------
DEG_expr <- read.csv("GSE231693exprSet.csv",row.names = 1)
group <- read.csv("metadata.csv",row.names = 1)

#数据检验
boxplot(DEG_expr,outline=F, notch=F , las=2)
qx <- as.numeric(quantile(DEG_expr, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))  #数据的分布，样本分位数
LogC <- (qx[5] > 100) ||
  (qx[6]-qx[1] > 50 && qx[2] > 0)||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)#判断是否进行log的标准
LogC
if (LogC) { 
  DEG_expr[which(DEG_expr <= 0)] <- NaN
  DEG_expr <- log2(DEG_expr) 
  print("log2 transform is finished")
} else {
  print("log2 transform is not needed")
}   

# 均数不一致需标准化 ---------------------------------------------------------------
library(limma)

# 免疫细胞类型列表 ----------------------------------------------------------------
LM22_local <- read.table("LM22.txt",header = T,row.names = 1,sep = "\t")
data(LM22)#调用cibersort包中自带的LM22数据，22种免疫细胞参考marker基因表达情况
all(LM22==LM22_local)#判断官网下载的文件是否与cibersort包中自带的LM22数据一致

# 正式开始Cibersort免疫细胞浸润分析 ---------------------------------------------------
#运行CIBERSORT以估计样本中免疫细胞类型的比例
result <- cibersort(sig_matrix = LM22, mixture_file = DEG_expr, perm = 1000, QN = FALSE)
#参数包括 sig_matrix、mixture_file、perm 和 QN。sig_matrix 参数是 CIBERSORT 软件包的内置数据，mixture_file 参数是待测样本的基因表达数据。perm 参数表示是否使用随机排列法，QN 参数是 TRUE 或 FALSE，表示是否使用质量归一化(芯片数据设置为T，测序数据就设置为F）。cibersort 函数会返回一个数据框，包含了各种免疫细胞类型的比例和基因表达数据的质量归一化结果。

result <- as.data.frame(result)
colnames(result)
write.csv(result,"GSE231693cibersort_result.csv")



#####以下是根据审稿人要求增加FDR验证等内容
# ======================
# 1. 样本过滤 (P < 0.05) 与 FDR 校正
# ======================

# 读取原始的CIBERSORT结果
result <- read.csv("GSE231693cibersort_result.csv", row.names = 1)

# 1.1 报告通过P值阈值的样本数量
high_confidence_samples <- result[result$P.value < 0.05, ]
cat("Number of samples passing CIBERSORT P < 0.05 threshold:", nrow(high_confidence_samples), "/", nrow(result), "\n")

# 1.2 提取高置信度样本的细胞比例数据 (排除最后三列：P-value, Correlation, RMSE)
cell_proportions_ciber <- high_confidence_samples[, 1:(ncol(high_confidence_samples) - 3)]

# 1.3 执行统计检验与FDR校正 (以Wilcoxon检验为例，比较SSc-ILD vs. HC)
# 确保分组信息与过滤后的样本对齐
group_filtered <- group[rownames(high_confidence_samples), , drop = FALSE]

# 初始化结果数据框
stats_results <- data.frame(CellType = character(),
                            P_value = numeric(),
                            stringsAsFactors = FALSE)

# 对每种细胞类型进行Wilcoxon检验
for(cell_type in colnames(cell_proportions_ciber)) {
  test_data <- data.frame(Proportion = cell_proportions_ciber[[cell_type]],
                          Group = group_filtered$group) # 请确保group列名正确
  
  # 执行检验，确保两组都有数据
  if(length(unique(na.omit(test_data$Group))) == 2) {
    test_result <- wilcox.test(Proportion ~ Group, data = test_data, exact = FALSE)
    stats_results <- rbind(stats_results, 
                           data.frame(CellType = cell_type,
                                      P_value = test_result$p.value))
  }
}

# 进行FDR校正
stats_results$FDR_q_value <- p.adjust(stats_results$P_value, method = "BH")

# 查看并输出显著结果
significant_cells <- stats_results[stats_results$FDR_q_value < 0.05, ]
print("Significantly different cell types (FDR < 0.05):")
print(significant_cells)

# 保存校正后的结果
write.csv(stats_results, "CIBERSORT_statistics_with_FDR.csv", row.names = FALSE)

# ======================
# 2. 方法三角验证 (以 xCell 和 MCP-counter 为例)
# 2.1 使用 xCell 进行反卷积
#从CRAN安装二进制版本
install.packages("devtools", type = "binary")
# 安装IOBR的开发版本
devtools::install_git("https://github.com/IOBR/IOBR.git")


# 注意：xCell需要输入基因表达矩阵，使用过滤前的标准化数据 DEG_expr
xcell_results <- xCellAnalysis(DEG_expr)
xcell_results <- as.data.frame(t(xcell_results))
write.csv(xcell_results, "xCell_Results.csv")

# 2.2 使用 MCP-counter 进行反卷积
# 注意: 需要先安装 MCPcounter 包
 BiocManager::install("MCPcounter")
library(MCPcounter)
a# 使用内置的MCPcounter.genes签名
mcp_results <- MCPcounter.estimate(expression = as.matrix(DEG_expr),
                                   featuresType = "HUGO_symbols") # 请根据您的基因标识类型调整
mcp_results <- as.data.frame(t(mcp_results))
write.csv(mcp_results, "MCPcounter_Results.csv")

# 2.3 验证关键发现的一致性 (例如：巨噬细胞 M2 Macrophages)
# 提取三种方法中与巨噬细胞M2相关的数据
comparison_data <- data.frame(
  Sample = rownames(cell_proportions_ciber),
  CIBERSORT_Macrophages_M2 = cell_proportions_ciber$`Macrophages M2`, # 请根据CIBERSORT实际列名调整
  xCell_Macrophages_M2 = xcell_results[rownames(cell_proportions_ciber), "M2 macrophages"], # 请根据xCell实际列名调整
  MCPcounter_Macrophages = mcp_results[rownames(cell_proportions_ciber), "Macrophages"] # MCP-counter不区分M1/M2
)

# 计算Spearman相关系数矩阵
cor_matrix <- cor(comparison_data[, -1], method = "spearman", use = "complete.obs")
print("Correlation matrix for Macrophage estimates across methods:")
print(cor_matrix)

# 可视化相关性 (以CIBERSORT和xCell的M2巨噬细胞为例)
library(ggplot2)
pdf("Method_Triangulation_Macrophages.pdf", width = 6, height = 5)
ggplot(comparison_data, aes(x = CIBERSORT_Macrophages_M2, y = xCell_Macrophages_M2)) +
  geom_point(aes(color = group_filtered$group)) +
  geom_smooth(method = "lm", se = TRUE, color = "black") +
  labs(x = "CIBERSORT M2 Macrophage Proportion",
       y = "xCell M2 Macrophage Score",
       title = "Method Triangulation: M2 Macrophages",
       color = "Group") +
  theme_minimal()
invisible(dev.off())

cat("Triangulation analysis complete. Key immune features show a correlation of", 
    cor_matrix["CIBERSORT_Macrophages_M2", "xCell_Macrophages_M2"], 
    "between CIBERSORT and xCell.\n")

# 结果可视化 -------------------------------------------------------------------
result1 <- result[,1:ncol(LM22)]
result1 <- result1[,apply(result1, 2, function(x){sum(x)>0})]#删除全是0的列
#在矩阵的列上应用函数：apply(X, 2, fun)，其中X是矩阵，fun是要应用的函数，2表示按列应用函数。
#热图
pdf(file="GSE231693Heatmap.pdf",width = 12,height = 8)
pheatmap(result1,
         color = colorRampPalette(c(rep("skyblue",3.5),"#FEFCFB",rep("#ED5467",3.5)))(50),
         border="skyblue",#边框颜色
         main = "Heatmap",#指定图表的标题
         show_rownames = T,#是否展示行名
         show_colnames = T,#是否展示列名
         cexCol = 1,#指定列标签的缩放比例。
         scale = 'row',#指定是否应按行方向或列方向居中和缩放，或不居中和缩放。对应的值为row, column和none。
         cluster_col=T,#分别指定是否按列和行聚类。
         cluster_row=F,
         angle_col = "45",#指定列标签的角度。
         legend = T,#指定是否显示图例。
         legend_breaks=c(-3,0,3),#指定图例中显示的数据范围为-3到3。
         cellwidth=20,
         fontsize_row = 10,#分别指定行标签和列标签的字体大小。
         fontsize_col = 10)
dev.off()



# ggplot2绘制堆积比例图 ----------------------------------------------------------
#数据整理
identical(rownames(result1),group$sample)
data <- cbind(rownames(result1),result1)
colnames(data)[1] <- "Samples"
data <- melt(data,id.vars = c("Samples"))
colnames(data) <- c('Samples','celltype','proportion')
#开始绘图
mycolors <- c('#D4E2A7','#88D7A4','#A136A1','#BAE8BC','#C757AF',
              '#DF9FCE','#D5E1F1','#305691','#B6C2E7','#E8EFF7',
              '#9FDFDF','#EEE0F5','#267336','#98CEDD','#CDE2EE',
              '#DAD490','#372E8A','#4C862D','#81D5B0','#BAE8C9',
              '#A7DCE2','#AFDE9C')
pdf(file="GSE231693stacked bar chart.pdf",width = 10,height = 8)
ggplot(data,
       aes(Samples,proportion,fill=celltype))+geom_bar(stat="identity",position="fill")+#x 轴是变量 Samples，y 轴是变量 proportion，条形的填充颜色由变量 celltype 决定
       scale_fill_manual(values=mycolors)+#填入需要填充的颜色，22种免疫细胞
       ggtitle("Proportion of immune cells")+theme_gray()+theme(axis.ticks.length=unit(3,'mm'),axis.title.x=element_text(size=11))+
       theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5))+
       guides(fill=guide_legend(title="Types of immune cells"))
dev.off()  



# ggplot2绘制分组箱式图 ----------------------------------------------------------
#数据整理
data1 <- cbind(result1,group)
colnames(data1)
data1 <- data1[,c(22,23,1:20)]
colnames(data1)
rownames(data1) <- NULL
data1 <- pivot_longer(data = data1,
                      cols = 3:22,
                      names_to = "celltype",
                      values_to = "proportion")
#开始绘图
pdf(file="GSE231693分组箱式图.pdf",width = 10,height = 8)
ggboxplot(data = data1,
          x = "celltype",#箱形图中的分组变量。
          y = "proportion",#绘制箱形图的响应变量。
          combine = TRUE,#是否将数据合并为一个箱形图。
          merge = FALSE,#是否将相同值的分组合并。
          color = "black",#箱形图边框的颜色。
          fill = "group",#箱形图填充色。
          palette = NULL,#颜色调色板。
          title = "TME Cell composition",#图形标题。
          xlab = NULL,#x 轴标签。
          angle_xlab = "45",#指定列标签的角度。
          ylab = "Cell composition",#y 轴标签
          bxp.errorbar = FALSE,#是否在箱形图中绘制误差条。
          bxp.errorbar.width = 0.2,#误差条宽度。
          facet.by = NULL,#基于哪些变量进行分面
          panel.labs = NULL,#分面的标签
          short.panel.labs = TRUE,#是否将分面标签缩短
          linetype = "solid",#线条类型
          size = NULL,#图形大小。
          width = 0.8,#箱形图的宽度。
          notch = FALSE,#是否在箱形图中绘制刻度。
          outlier.shape = 20,#异常值标记的形状。
          select = NULL,#要绘制的变量
          remove = NULL,#不要绘制的变量。
          order = NULL,#箱形图的排序方式。
          error.plot = "pointrange",#如何绘制误差，可以是 "pointrange" 或 "errorbar"。
          label = NULL,#要添加的标签
          font.label = list(size = 12, color = "black"),#标签的字体属性
          label.select = NULL,#要添加标签的数据点
          repel = FALSE,#是否使用 repel 库的功能使标签互不重叠
          label.rectangle = TRUE, ggtheme = theme_pubr())+ theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 1))  #这个函数的作用是将 x 轴文本旋转 90 度，并调整其对齐方式。
dev.off()  







