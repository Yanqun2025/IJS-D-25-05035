

### 本节目标：下载geo的数据

###########
#先解压GSE42872_series_matrix.txt.gz，注意解压到当前目录，再读入
#comment.char="!" 意思是！后面的内容不要读取，可以打开文件看一下?read.table
rm(list = ls())
exprSet <- read.table("data/GSE48149adjust_series_matrix.txt",
                      comment.char="!",
                      stringsAsFactors=F,
                      header=T)

### 高频操作来了：第一列变成行名
### 分两步操作
rownames(exprSet) <- exprSet[,1]
exprSet <- exprSet[,-1]
