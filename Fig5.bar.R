
library(ggplot2)
library(ggpubr)
library(argparser)

argv <- arg_parser('')
argv <- add_argument(argv,"--metadata", help="input meta.data.xls")
argv <- add_argument(argv,"--pvalue", help="wilcox pvalue result")
argv <- parse_args(argv)

metadata<-read.table(argv$metadata,sep="\t",header=T,check.names=F)
pvalueresult<-read.table(argv$pvalue,sep="\t",header=T,check.names=F)

e=globalenv()
metadata$group<-factor(metadata$group,level=c("Low mRNAsi","High mRNAsi"))

genename<-pvalueresult[pvalueresult$pvalue<0.05,]$Drug

for(eachpathway in  genename){
	pngname=paste0("u_",eachpathway)
	e[[pngname]]  <-ggplot(data = metadata, aes(x = group, y = .data[[eachpathway]],fill = group))+geom_violin(trim=FALSE,color="black")+geom_boxplot(width=0.2,position=position_dodge(0.9),fill="white")+stat_compare_means(method = "wilcox.test",label.x = 1)+ggsci::scale_fill_aaas()+theme_bw()+theme(axis.text.x = element_text(size = 10,color = "black"),axis.text.y = element_text(size = 10,color = "black"),axis.title.y = element_text(size = 10,color = "black"))+labs(x = "",y=paste0(eachpathway," Estimated IC50"))+theme(legend.position = "none",plot.title = element_text(hjust = 0.5),panel.grid = element_blank())

	ggsave(paste0("bar_",eachpathway,".pdf"), e[[pngname]] ,width=6,height=6)
	ggsave(paste0("bar_",eachpathway,".png"), e[[pngname]] ,type = "cairo-png",width=6,height=6)	
}

