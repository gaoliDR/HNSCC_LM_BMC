
library(oncoPredict)
GDSC2<-readRDS('./GDSC2_Expr_RMA_Normalized_and_Log_Transformed.rds')
GDSC2 <- log2(GDSC2+1)
GDSC2_Res <- readRDS('./GDSC2_Res.rds')
GDSC2_Res <- exp(GDSC2_Res)

Expr<-read.table("./TCGA_HNSC_tumorfpkm.xls",sep="\t",row.names=1,header=T)
testExpr<-as.matrix(log2(Expr+1))

#   "eb" for ComBat 
calcPhenotype(trainingExprData = GDSC2,
              trainingPtype = GDSC2_Res,
              testExprData = testExpr,
              batchCorrect = 'eb',
              powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 10, 
              printOutput = TRUE, 
              removeLowVaringGenesFrom = 'rawData')


#函数calcPhenotype运行完毕后，会在当前工作目录下面输出 calcPhenotype_Output 文件夹，里面有一个 DrugPredictions.csv 的文件。

