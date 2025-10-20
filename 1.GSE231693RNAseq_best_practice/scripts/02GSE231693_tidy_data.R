

rm(list = ls())
### 本节任务: 转录组数据变成清洁数据
###################################################################
### 一个基因，或者多个基因的差异作图
### 需要清洁数据
###即兴发挥：GSE231693所有差异表达的数据GSE231693DEseq2_ESR1_Diff进行基因去重整理
### 加载差异分析结果
load("output/GSE231693DEseq2_ESR1_Diff.Rdata")
### 获取注释文件
library(dplyr)
ensemble_symbol = res %>% 
  dplyr::select(gene_id,gene) %>% 
  filter(gene !="") 
### 交叉合并
exprSet<- merge(ensemble_symbol,res,by="gene_id")
### 基因名称去重
exprSet <- exprSet %>% 
  dplyr::select(-gene_id) ##%>% 
save(exprSet,file = "output/GSE231693DEG.Rdata")
write.csv(exprSet,file = "output/GSE231693DEG.csv") 

######以下为正式分析
rm(list = ls())
### 本节任务: 转录组数据变成清洁数据
###################################################################
### 一个基因，或者多个基因的差异作图
### 需要清洁数据
### 1.vst后的数据
load("output/GSE231693exprSet_vst.Rdata")
### 2.差异分析结果
load("output/GSE231693DEseq2_ESR1_Diff.Rdata")###导入后名称为res
### 3.分组
load("output/metadata.Rdata")
### 获取清洁数据
### 1.获取注释文件
library(dplyr)
ensemble_symbol = res %>% 
  dplyr::select(gene_id,gene) %>% 
  filter(gene !="") 

### 2.准备表达量数据
### 行名变成列
exprSet <- cbind(gene_id=rownames(res),res)

### 3.交叉合并
exprSet <- merge(ensemble_symbol,exprSet,by="gene_id")

### 4.基因名称去重(保留最大值法)
### 列转行名一定要去重，因为行名不支持重复
exprSet <- exprSet %>% 
  dplyr::select(-gene_id) %>% 
  mutate(newcolumn = rowMeans(.[,-1])) %>% 
  arrange(desc(newcolumn)) %>% 
  distinct(gene,.keep_all = T) %>% 
  dplyr::select(-newcolumn)

### 5.列变成行名
rownames(exprSet) <- exprSet[,1]
exprSet <- exprSet[,-1]
### 保存数据，画热图
save(exprSet,file = "output/GSE231693exprSet_heatmap.Rdata")
write.csv(exprSet,file = "output/GSE231693exprSet_heatmap.csv")

save(exprSet,file = "output/GSE231693exprSet.Rdata")
write.csv(exprSet,file = "output/GSE231693exprSet.csv")


### 6.行列转置
exprSet <- t(exprSet)
exprSet <- as.data.frame(exprSet)
test <- exprSet[,1:10]

### 7.添加分组
exprSet <- cbind(group= metadata$group,exprSet)
test <- exprSet[,1:10]
save(exprSet,file = "output/GSE231693exprSet_tidy.Rdata")
write.csv(exprSet,file = "output/GSE231693exprSet_tidy.csv")
###########################################################
### 清洁数据探索
rm(list = ls())
load(file = "output/GSE231693exprSet_tidy.Rdata")

## steal plot
my_comparisons <- list(
  c("SSc-ILD", "Normal")
)
library(ggpubr)
ggboxplot(
  exprSet, x = "group", y = "TFDP1",
  color = "group", palette = c("#00AFBB", "#E7B800"),
  add = "jitter"
)+
  stat_compare_means(comparisons = my_comparisons, method = "t.test")

## 改写成函数
diffplot <- function(gene){
  my_comparisons <- list(
    c("Normal", "SSc-ILD")
  )
  library(ggpubr)
  ggboxplot(
    exprSet, x = "group", y = gene,
    color = "group", palette = c("#00AFBB", "#E7B800"),
    add = "jitter"
  )+
    stat_compare_means(comparisons = my_comparisons, method = "t.test")
}

### TFDP1	 CDK1	LIMA1	 BUB3  TACC3
diffplot("CDK1")
diffplot("LIMA1")
diffplot("BUB3")
## 多个基因作图查看
## 先把基因提取出来
genelist <- c("AGR3","ESR1","SLC4A10", "ALPP","VSIR","PLA2G2F")
genelist <- c("AGR3","ESR1","SLC4A10", "ALPP","VSIR","PLA2G2F")
## 再提取表达量，使用名称选取行
data <- exprSet[,c("group",genelist)]
## 用pivot_longer调整数据，数据变长，增加的是行
library(tidyr)
data <- data %>% 
  pivot_longer(cols=-1,
               names_to= "gene",
               values_to = "expression")
## 多基因作图
## 作图
ggplot(data = data,aes(x=group,y=expression,fill=group))+
  geom_boxplot()+
  geom_jitter()+
  theme_bw()+
  facet_grid(.~gene)+
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", method = "t.test")
