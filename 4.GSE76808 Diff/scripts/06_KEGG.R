
### 本节任务：KEGG分析
rm(list = ls())
library(clusterProfiler)
load(file = "output/diffgene.Rdata")
### 这个分析需要什么数据？
### 获得基因列表
gene <- rownames(diffgene)
#基因名称转换，返回的是数据框
gene = bitr(gene, 
            fromType="SYMBOL", 
            toType="ENTREZID", 
            OrgDb="org.Hs.eg.db")
head(gene)
##############################################################
#**KEGG分析**
##############################################################
# 如果你想把KEGG 本地化
# organism = 'hsa'
# http://rest.kegg.jp/list/organism
# https://mp.weixin.qq.com/s/PwrdQAkG3pTlwMB6Mj8wXQ
# library(createKEGGdb)
# species <-c("mmu","hsa")
# create_kegg_db(species)
# library(KEGG.db)
# EGG <- enrichKEGG(gene = gene$ENTREZID,
#                   organism = 'hsa',
#                   pvalueCutoff = 0.05,
#                   use_internal_data =T)

## 在线分析
EGG <- enrichKEGG(gene = gene$ENTREZID,
                 organism = 'hsa',
                 pvalueCutoff = 0.05)

## 画图
barplot(EGG)
dotplot(EGG)

######################################################################
### KEGG的富集分析比较特殊，他的背后是个网站
KEGG_df <- as.data.frame(EGG)
symboldata <- setReadable(EGG, OrgDb="org.Hs.eg.db", keyType = "ENTREZID")
symboldata  <- as.data.frame(symboldata )

browseKEGG(EGG, 'hsa04110')
save(EGG,file = "output/EGG.Rdata")


