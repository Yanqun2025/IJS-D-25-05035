
### 用行名提取数据
rm(list = ls())
## 1.加载表达数据
load(file = "output/GSE81292_expr_rmdup.Rdata")
## 2.加载差异列表
allDiff<-read.table("output/GSE81292DEG_result_0.5_0.05.txt",header = T,
                      row.names = 1,sep = "\t")
save(allDiff,file = "output/GSE81292DEG_result_0.5_0.05.Rdata")
load(file = "output/GSE81292DEG_result_0.5_0.05.Rdata")


library(dplyr)
library(tibble)
diffgene <- allDiff %>% 
  rownames_to_column() %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >1) %>% 
  column_to_rownames()

## 3.用名称提取部分数据用作热图绘制
heatdata <- expr_data[rownames(diffgene),]
## 4.制作一个分组信息用于注释
group <- c(rep("Normal",5),rep("SSc-ILD",15)) 
annotation_col <- data.frame(group)
rownames(annotation_col) <- colnames(heatdata)

## 加载热图的R包
library(pheatmap)
## 颜色包 viridisLite
library(viridisLite)
## 直接作图
pheatmap(heatdata)

pheatmap(heatdata, #热图的数据
         color = colorRampPalette(c('blue','white','red'))(100), 
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         treeheight_col = 30, # 分别设置横、纵向聚类树高
         treeheight_row = 30,
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames = F,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         legend_breaks=c(-1,0,1),# 设置图例范围
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 5, # 格子宽度
         cellheight = 0.8,# 格子高度
         #fontsize_row = 3, # 分别设置横向和纵向字体大小
         fontsize_col = 5)









#################### 经过修饰的图(果子代码)
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames = F,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         color = viridis(10, alpha = 1, begin = 0.5, end = 1, direction = 1),#调色
         cellwidth = 60, # 格子宽度
         cellheight = 0.2,# 格子高度
         fontsize = 10 # 字体大小
         )

############################################################
### 可以重新筛选，阈值设大一点
diffgene <- allDiff %>% 
  rownames_to_column() %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >2) %>% 
  column_to_rownames()
## 用名称提取部分数据用作热图绘制
heatdata <- expr_data[rownames(diffgene),]
## 制作一个分组信息用于注释
group <- c(rep("Normal",5),rep("SSc-ILD",15)) 
annotation_col <- data.frame(group)
rownames(annotation_col) <- colnames(heatdata)
#如果注释出界，可以通过调整格子比例和字体修正
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames = T,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         color = viridis(10, alpha = 1, begin = 0.5, end = 1, direction = 1),#调色
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 5, # 格子宽度
         cellheight = 5,# 格子高度
         fontsize = 5 # 字体大小
         )


########红白色热图
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames = F,# 显示行名
         show_colnames = F,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         color =colorRampPalette(c("blue", "white","red"))(100),#调色
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 10, cellheight = 0.5,# 格子比例
         fontsize = 10)

################################################
### 导出图
## 加载R包
library(export)
## 导成PPT可编辑的格式
graph2ppt(file="output/heatmap_modified.pptx")
graph2pdf(file="output/heatmap_modified.pdf")

##################################################################
## one more thing!!
## 热图的强悍教程
## https://jokergoo.github.io/ComplexHeatmap-reference/book/
## GEO教程长期更新的链接是这个:
## https://codingsoeasy.com/archives/geo