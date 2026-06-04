library(ggplot2)
library(ggpubr)
library(dplyr)
library(ggheatmap)
library(aplot)
library(RColorBrewer)
library(argparser)

argv <- arg_parser('')
argv <- add_argument(argv,"--DGEresult", help="DGE result")
argv <- add_argument(argv,"--gene", help="uesgene")
argv <- add_argument(argv,"--pheat", help="pheat file")
argv <- add_argument(argv,"--prefix", help="outfile prefix")

argv <- parse_args(argv)
DGEresult <- argv$DGEresult
gene <- argv$gene
pheat<- argv$pheat
prefix<-argv$prefix


data<-read.table(DGEresult,header = T,sep="\t",check.names = F,row.names=1)
genename<-read.table(gene,header = F,)[,1]


comm_genes = intersect(genename, rownames(data)) 

##gene filter,sorted
ugeneexp<-data[comm_genes,]
ugeneexp$log10P<- -log10(ugeneexp$P.Value)
ugeneexp$gene<-row.names(ugeneexp)
sort_ugeneexp<-ugeneexp%>%arrange(log10P )%>%mutate(gene=factor(gene,levels=gene))


#plot
p1<-ggplot(sort_ugeneexp,aes(x=log10P,y=gene))+
    geom_point(aes(size=abs(logFC)),color="#79a5d7")+
    geom_segment(aes(y=gene,yend=gene,x=0,xend=log10P),colour="grey")+
    theme_bw()+
    theme(axis.text.x = element_text(size = 10,color = "black"),axis.text.y = element_text(size = 10,color = "black"),axis.title.y = element_text(size = 10,color = "black"),plot.title = element_text(hjust = 0.5,size=10))+
    ylab("")+xlab("-log10(Pvalue)")+ggtitle("")+labs(size="log2(FC)")+
    geom_vline(xintercept = 0,color="black",size=0.5,linetype="dashed")

# pheatmap
udata<-read.table(pheat,header = T,row.names = 1)
udata3<-udata[row.names(sort_ugeneexp),]
p2<-ggheatmap(udata3,
    cluster_rows = F,
    cluster_cols = F,
    scale="none",
    border = "black",
    color=rev(colorRampPalette(brewer.pal(10, "RdBu"))(20)),
    levels_rows=(row.names(udata3)),
    levels_cols=(colnames(udata3)),
    text_show_rows=F,
    legendName="cor"
)
p2 %>% insert_right(p1,width = 0.9)

merge_plot<-p2 %>% insert_right(p1,width = 3)
ggsave(file=paste0(prefix,".pdf"),merge_plot,width = 7,height = 6)
ggsave(file=paste0(prefix,".png"),merge_plot,width = 7,height = 6)
