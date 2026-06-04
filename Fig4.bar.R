library(ggpubr)
library(dplyr)
library(ggplot2)


data<-read.table("./sort_mergedf.xls",sep = "\t",header = T)
colnames(data) <-c("sample","score","Age","Gender","TMN_Stage","T","M","N","Smoking_histroy","Drinking_histroy")

Genderues<-na.omit(select(data,score,Gender))
p2<-ggviolin(Genderues, x = "Gender", y = "score", fill = "Gender", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("Female","Male"))+stat_compare_means(method = "wilcox.test",label.x = 1)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size = 13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+theme(legend.position='top')
ggsave("Age.pdf",p2,height=6, width=6)
ggsave("Age.png",p2,height=6, width=6)


Stageues<-na.omit(select(data,score,TMN_Stage))
#Stageues<-filter(Stage !=)
my_comparisons<-list(c("Stage I","Stage II"),c("Stage I","Stage III"),c("Stage I","Stage IV"),c("Stage II","Stage III"),c("Stage II","Stage IV"),c("Stage III","Stage IV"))
p3<-ggviolin(Stageues, "TMN_Stage",  "score", fill = "TMN_Stage", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("Stage I","Stage II","Stage III","Stage IV"))+stat_compare_means(comparisons = my_comparisons,method = "wilcox.test")+stat_compare_means(label.y =2)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size =13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+ theme(legend.position='top')
ggsave("Stage.pdf",p3,height=6, width=6)
ggsave("Stage.png",p3,height=6, width=6)


Tues<-na.omit(select(data,score,T))
endTues<-Tues%>%filter(T !="T0" & T !="TX")
my_comparisons<-list(c("T1","T2"),c("T1","T3"),c("T1","T4"),c("T2","T3"),c("T2","T4"),c("T3","T4"))
p5<-ggviolin(endTues, "T",  "score", fill = "T", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("T1","T2","T3","T4"))+stat_compare_means(comparisons = my_comparisons,method = "wilcox.test")+stat_compare_means(label.y =2)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size =13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+ theme(legend.position='top')
ggsave("T.pdf",p5,height=6, width=6)
ggsave("T.png",p5,height=6, width=6)


Nues<-na.omit(select(data,score,N))
endNues<-Nues %>%filter(N !="NX")
my_comparisons<-list(c("N0","N1"),c("N0","N2"),c("N0","N3"),c("N1","N2"),c("N1","N3"),c("N2","N3"))
p6<-ggviolin(endNues, x = "N", y = "score", fill = "N", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("N0","N1","N2","N3"))+stat_compare_means(comparisons = my_comparisons,method = "wilcox.test")+stat_compare_means(label.y =2)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size = 13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+theme(legend.position='top')
ggsave("N.pdf",p6,height=6, width=6)
ggsave("N.png",p6,height=6, width=6)


Mues<-na.omit(select(data,score,M))
#endMues<-Mues%>%filter(M !="M1" &M !="NA")
my_comparisons<-list(c("M0","M1"),c("M0","MX"),c("M1","MX"))
p7<-ggviolin(Mues, "M",  "score", fill = "M", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("M0","M1","MX"))+stat_compare_means(comparisons = my_comparisons,method = "wilcox.test")+stat_compare_means(label.y =2)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size =13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+ theme(legend.position='top')

ggsave("M.pdf",p7,height=6, width=6)
ggsave("M.png",p7,height=6, width=6)

smokeues<-na.omit(select(data,score,Smoking_histroy))
p8<-ggviolin(smokeues, x = "Smoking_histroy", y = "score", fill = "Smoking_histroy", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("Yes","No"))+stat_compare_means(method = "wilcox.test",label.x = 1)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size = 13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+theme(legend.position='top')
ggsave("Smoking.pdf",p8,height=6, width=6)
ggsave("Smoking.png",p8,height=6, width=6)

drinkues<-na.omit(select(data,score,Drinking_histroy))
p9<-ggviolin(drinkues, x = "Drinking_histroy", y = "score", fill = "Drinking_histroy", palette = "jco", add = "boxplot", add.params = list(fill = "white"),xlab = "",ylab = "mRNAsi",legend="",order=c("Yes","No"))+stat_compare_means(method = "wilcox.test",label.x = 1)+theme(axis.text.x = element_text(size = 13,color = "black"),axis.text.y = element_text(size = 13,color = "black"),axis.title.y = element_text(size = 13,color = "black"))+theme(legend.position='top')
ggsave("drink.pdf",p9,height=6, width=6)
ggsave("drink.png",p9,height=6, width=6)



library(patchwork)
ggsave("cli_merge.pdf",p2+p3+p5+p6+p7+p8+p9,height=12, width=16)
ggsave("cli_merge.png",p2+p3+p5+p6+p7+p8+p9,height=12, width=16)
