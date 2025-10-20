################################################
################################################
### 作者：果子
### 更新时间：2020-11-20
### 微信公众号:果子学生信
### 私人微信：guotosky
### 个人博客: https://codingsoeasy.com/
### 个人邮箱：hello_guozi@126.com

### 本节任务：画热图，以及掌握热图的用法
###############
####heatmap热图
### 热图就是表达量数据，行是差异基因，列是样本
### 想一想该如何提取

### 用行名提取数据
rm(list = ls())
## 1.加载表达数据
load(file = "output/GSE76808exprSet_rmdup.Rdata")
## 2.加载差异列表
load(file = "output/GSE76808allDiff.Rdata")
library(dplyr)
library(tibble)
diffgene <- allDiff %>% 
  rownames_to_column() %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >1) %>% 
  column_to_rownames()

## 3.用名称提取部分数据用作热图绘制
heatdata <- exprSet[rownames(diffgene),]
## 4.制作一个分组信息用于注释
group <- c(rep("SSc-ILD",14),rep("Normal",4))
annotation_col <- data.frame(group)
rownames(annotation_col) <- colnames(heatdata)

## 加载热图的R包
library(pheatmap)
## 颜色包 viridisLite
library(viridisLite)
## 直接作图
pheatmap(heatdata)

### 经过修饰的图
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         show_rownames =F,# 显示行名
         scale = "row", #以行来标准化，这个功能很不错
         color = viridis(10, alpha = 1, begin = 0.5, end = 1, direction = 1),#调色
         cellwidth = 10, # 格子宽度
         cellheight = 1,# 格子高度
         fontsize = 10 # 字体大小
         )

############################################################
### 重新筛选，阈值统一设置为设logFC>1，adj.P.Val < 0.05
diffgene <- allDiff %>% 
  rownames_to_column() %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >1) %>% 
  column_to_rownames()
## 用名称提取部分数据用作热图绘制
heatdata <- exprSet[rownames(diffgene),]
## 制作一个分组信息用于注释
group <- c(rep("SSc-ILD",14),rep("Normal",4))
annotation_col <- data.frame(group)
rownames(annotation_col) <- colnames(heatdata)
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         treeheight_col = 30, # 分别设置横、纵向聚类树高
         treeheight_row = 30,
         show_rownames = F,# 显示行名
         show_colnames = T,# 显示列名
         scale = "row", #以行来标准化，这个功能很不错
         color =colorRampPalette(c("blue", "white","red"))(100),#调色
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 10, cellheight = 0.7,# 格子比例
         fontsize = 10)


### 重新筛选，阈值统一设置为设logFC >2,adj.P.Val < 0.05
diffgene <- allDiff %>% 
  rownames_to_column() %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >2) %>% 
  column_to_rownames()
## 用名称提取部分数据用作热图绘制
heatdata <- exprSet[rownames(diffgene),]
## 制作一个分组信息用于注释
group <- c(rep("SSc-ILD",14),rep("Normal",4))
annotation_col <- data.frame(group)
rownames(annotation_col) <- colnames(heatdata)
pheatmap(heatdata, #热图的数据
         cluster_rows = TRUE,#行聚类
         cluster_cols = TRUE,#列聚类，可以看出样本之间的区分度
         annotation_col =annotation_col, #标注样本分类
         annotation_legend=TRUE, # 显示注释
         treeheight_col = 30, # 分别设置横、纵向聚类树高
         treeheight_row = 30,
         show_rownames = F,# 显示行名
         show_colnames = T,# 显示列名
         scale = "row", #以行来标准化，这个功能很不错
         color =colorRampPalette(c("blue", "white","red"))(100),#调色
         #filename = "heatmap_F.pdf",#是否保存
         cellwidth = 10, cellheight =3,# 格子比例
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