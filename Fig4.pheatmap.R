library(ComplexHeatmap)
library(tidyverse)
library(dplyr)
library(RColorBrewer)

miRNAsi<-read.table("./mRNAsi_result.xls",sep="\t",header=T,check.names=F)
cli<-read.table("./TCGA_HNSC_tumor_uescli.xls",sep="\t",header=T,check.names=F)
cli[is.na(cli)] = "NA"
mergedf<-left_join(miRNAsi,cli,by="sample")
sort_mergedf<-mergedf%>%arrange(score)%>%mutate(sample=factor(sample,levels=sample))
write.table(sort_mergedf,"sort_mergedf.xls",sep="\t", quote=F,row.names=F)


row.names(sort_mergedf)<-sort_mergedf$sample
sort_mergedf<-select(sort_mergedf,-sample)

##提取mRNAsi
bardata<-data.frame(row.names = rownames(sort_mergedf),mRNAsi=sort_mergedf[,1])

#去掉mRNAsi
sort_mergedf<-sort_mergedf[,-1]

ha=HeatmapAnnotation(mRNAsi = anno_barplot(bardata,height = unit(4, "cm"),gp = gpar(fill = "#CCCCCC")),df=sort_mergedf,col=list(Age=c("<=40"="#E64B35FF","40-50"="#4DBBD5FF","50-60"="#00A087FF","60-70"="#3C5488FF","70-80"="#F39B7FFF",">80"="#8491B4FF"),Gender=c("Male"="#E64B35FF","Female"="#4DBBD5FF"),"TMN Stage"=c("Stage I"="#31A354FF","Stage II"="#74C476FF","Stage III"="#A1D99BFF","Stage IV"="#C7E9C0FF","NA"="#D9D9D9FF"),"T"=c("T0"="#0073C2FF","T1"="#EFC000FF","T2"="#868686FF","T3"="#CD534CFF","T4"="#7AA6DCFF","TX"="#003C67FF","NA"="#D9D9D9FF"),"M"=c("M0"="#D43F3AFF","M1"="#EEA236FF","MX"="#5CB85CFF","NA"="#D9D9D9FF"),N=c("N0"="#3182BDFF","N1"="#6BAED6FF","N2"="#9ECAE1FF","N3"="#C6DBEFFF","NX"="blue","NA"="#D9D9D9FF"),"Smoking histroy"=c("Yes"=brewer.pal(7, "PuRd")[2],"No"=brewer.pal(7, "PuRd")[3]),"Drinking histroy"=c("Yes"=brewer.pal(7, "OrRd")[4],"No"=brewer.pal(7, "OrRd")[2],"NA"="#D9D9D9FF")))

heat<-Heatmap(matrix(nrow=0, ncol=nrow(sort_mergedf)),top_annotation = ha)
pdf("./heatCluster.detail.pdf",height=8, width=6)
draw(heat,annotation_legend_side="bottom")
dev.off()

