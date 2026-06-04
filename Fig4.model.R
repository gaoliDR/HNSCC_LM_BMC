library(synapser)
library(tidyverse)
library(org.Hs.eg.db)
library(gelnet)

###down data(PCBC) ###
synRNA <- synGet( "syn2701943", downloadLocation = "./PCBC")
exp <- read_delim(file = synRNA$path) %>%
  separate(col = "tracking_id", sep = "\\.", into = c("Ensembl_ID", "suffix")) %>%
  dplyr::select(-suffix) %>%
  column_to_rownames("Ensembl_ID") %>%
  as.matrix()

#将 ENSEMBL 转换为 Symbol
unimap <- mapIds(
  org.Hs.eg.db, keys = rownames(exp), keytype = "ENSEMBL", 
  column = "SYMBOL", multiVals = "filter")

data.exp <- exp[names(unimap),]
rownames(data.exp) <- unimap

#使用 synTableQuery 函数来获取元数据，使用 SQL 语法选择 syn3156503 数据中的 UID 和 Diffname_short 列
synMeta <- synTableQuery("SELECT UID, Diffname_short FROM syn3156503")

#处理数据
metaInfo <- synMeta$asDataFrame() %>%
  dplyr::select(UID, Diffname_short) %>%
  column_to_rownames("UID") %>%
  filter(!is.na(Diffname_short))

X <- data.exp  
y <- metaInfo[colnames(X), ]
names(y) <- colnames(X)
head(y)
write.table(data.frame(y),"cli.xls",sep="\t", quote=F)

##构建模型
# 对数据进行均值中心化
X <- data.exp
m <- apply(X, 1, mean)
X <- X - m
# 将样本分为干细胞组和非干细胞组
sc <- which(y == "SC")
X.sc <- X[, sc]
X.or <- X[, -sc]

model.RNA <- gelnet(t(X.sc), NULL, 0, 1)

##保存模型
save(X, y, model.RNA, file = "./model.rda")

TCGAexp <-read.table("./TCGA_HNSC_tumorfpkm.xls",sep="\t",row.names=1,header=T,check.names=F)

##提取交叠基因的表达谱及权重
common <- intersect(names(model.RNA$w), rownames(exp))
X <- exp[common, ]
w <- model.RNA$w[common]
##对于 RNA 表达数据，使用 spearman 计算权重与表达值之间的相关性来衡量样本的干性指数，并进行标准化使其落在 [0,1] 之间
score <- apply(X, 2, function(z) {cor(z, w, method="sp", use="complete.obs")})
score <- score - min(score)
score <- score / max(score)

head(score)
write.table(data.frame(score),"score.xls",sep="\t", quote=F)

