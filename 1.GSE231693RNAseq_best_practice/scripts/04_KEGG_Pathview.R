
### 本节任务：KEGG分析
rm(list = ls())
library(clusterProfiler)
load(file = "output/DEseq2_ESR1_Diff.Rdata")
### 筛选差异基因
library(dplyr)
diffgene <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) > 1)

##############################################################
#**KEGG分析**
##############################################################
EGG <- enrichKEGG(gene = diffgene$entrez,
                  organism = 'hsa',
                  pvalueCutoff = 0.05)
KEGG_df <- as.data.frame(EGG)
## 画图
barplot(EGG)
dotplot(EGG)

######################################################################
### KEGG的富集分析比较特殊，他的背后是个网站

browseKEGG(EGG, 'hsa04151')

### pathview需要的genelist
library(clusterProfiler)
diffgene <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.05) %>% 
  filter(abs(logFC) >1)

## geneList 三部曲
## 1.获取基因logFC
geneList <- diffgene$logFC
## 2.命名
names(geneList) = diffgene$entrez
## 3.排序很重要
geneList = sort(geneList, decreasing = TRUE)

head(geneList)
############################################################################
### pathview可视化
library(pathview)
pathway.id = "hsa04151"
pv.out <- pathview(gene.data  = geneList,
                   pathway.id = pathway.id,
                   species    = "hsa")

#########################################################################
### pathview批量画图
### 新建文件夹，
dir.create("output/pathview_out")
### 设置工作目录到想要的地方
getwd()
### 然后循环绘图
for (pathway.id in KEGG_df$ID ){
  pathview(gene.data  = geneList,
           pathway.id = pathway.id,
           species    = "hsa"
  )
}

### 结束后切换回原来的工作目录
### 确认
getwd()

##########################################################################
### 多组同时做
### 比如: 上调基因，下调基因，所有差异基因
### 函数 compareCluster
rm(list = ls())
library(clusterProfiler)
library(dplyr)
library(tibble)

load(file = "output/DEseq2_ESR1_Diff.Rdata")
diffgene <- res %>% 
  filter(gene !="") %>% 
  filter(adj.P.Val < 0.05) %>% 
  arrange(desc(logFC))

upgeneall <- diffgene$gene[diffgene$logFC>0]
dngeneall <- diffgene$gene[diffgene$logFC<0]

## 选取一定数目上调基因
upgene = head(upgeneall,3000)
## 选取一定数目下调基因
dngene = tail(dngeneall,3000)

## 输入文件
gcSample = list(up = upgene,
                down = dngene,
                all = c(upgene,dngene))

## 基因集 
h_df <- read.gmt("resource/h.all.v2022.1.Hs.symbols.gmt")

## 万能代码！！
xx <- compareCluster(gcSample, fun="enricher",TERM2GENE = h_df)
## 作图
dotplot(xx)
dotplot(xx,showCategory = 30)


################################################
### compareCluster extension
### 2022年10月5日,即兴
generate_genes <- function(number){
  ## 选取一定数目上调基因
  upgene = head(upgeneall,number)
  ## 选取一定数目下调基因
  dngene = tail(dngeneall,number)
  ## 输入文件
  gcSample = data.frame(group= c(rep("up",number),rep("down",number),rep("all",number*2)),
                        genes = c(upgene,dngene,c(upgene,dngene)),
                        num = number)
  return(gcSample)
}


mydata <- do.call("rbind",lapply(c(500,1000,1500,2000),generate_genes))
# mydata$group <- factor(mydata$group,levels = c("up","down","all"))
# mydata$num <- factor(mydata$num,levels = c("500","1000","1500","2000"))

xx <- compareCluster(genes~group+num, data=mydata, fun="enricher",TERM2GENE = h_df)
dotplot(xx)
dotplot(xx,showCategory = 30)
xx@compareClusterResult$num <- factor(xx@compareClusterResult$num,
                                      levels = c("500","1000","1500","2000"))
xx@compareClusterResult$group <- factor(xx@compareClusterResult$group,
                                      levels = c("up","down","all"))
library(ggplot2)
dotplot(xx,showCategory = 30,x = "group")+
  facet_grid(~num)

dotplot(xx,showCategory = 30,
        label_format = 60,
        x = "num")+
  facet_grid(~group)
