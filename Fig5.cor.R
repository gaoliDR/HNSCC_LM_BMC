library(ggstatsplot)
library(ggplot2)

udata<-read.table("merge_mRNAsi_oncoPredict.xls",sep = "\t",header = T,check.names=F)


p1<-ggscatterstats(udata,x=Dasatinib,y =score,type = "pearson",centrality.para = "mean", margins = "both", xfill = "#009E73",yfill = "#D55E00", marginal.type = "histogram",title="",ylab="mRNAsi")+theme_ggstatsplot()+theme_bw()
ggsave("Dasatinib_cor.pdf",p1,width = 6,height = 8)
ggsave("Dasatinib_cor.png",p1,width = 6,height = 8)
