library(GSVA)
library("clusterProfiler")
library(GSEABase)
library(org.Hs.eg.db)
library(dplyr)
library(tibble)

library(TCGAbiolinks)


h_gmt <- getGmt("h.all.v2023.1.Hs.symbols.gmt")

files = dir("./") %>% .[grepl("txt",.)]


meta = read.table("meta_info.xls",sep="\t",header=T)

tumor = meta %>% .[.$group %in% "tumor",] %>% .$rowname

tumorLn = meta %>% .[.$group %in% "tumorLn",] %>% .$rowname


for(each in files){
    print(each)
    cellType = each %>% gsub(".txt","",.) %>% gsub("expr.","",.)
    expr = read.table(each, sep=",",check.names=F,header=T)  %>% as.matrix
    res = gsva(expr, h_gmt, kcdf = "Poisson", min.sz = 10, parallel.sz =12 )

    save(res,file=paste0("gsva.",cellType,".Rdata",sep=""))
    gs.exp     = res %>% as.data.frame
    gs.exp_out = gs.exp %>% rownames_to_column
    write.table(gs.exp_out,paste0("gsva.",cellType,"_expr.xls",sep=""),row.names=F,col.names=T,sep="\t",quote=F)
    Normal = intersect( colnames(gs.exp), tumor)
    Tumor  = intersect( colnames(gs.exp), tumorLn)

    
    DEA.gs <- TCGAanalyze_DEA(
        mat1 = gs.exp[, Normal],
        mat2 = gs.exp[, Tumor],
        metadata = FALSE,
        pipeline = "limma",
        Cond1type = "tumor",
        Cond2type = "tumorLn",
        fdr.cut = 1,
        logFC.cut = 0,)
    write.table(DEA.gs,paste0("gsva.",cellType,"_score.xls"),row.names=T,col.names=T,sep="\t",quote=F)

}
