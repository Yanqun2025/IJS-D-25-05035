
#
exprSet <- read.table("data/GSE81292_series_matrix.txt",
                      comment.char="!",
                      stringsAsFactors=F,
                      header=T)

### 高频操作来了：第一列变成行名
### 分两步操作
rownames(exprSet) <- exprSet[,1]
exprSet <- exprSet[,-1]
