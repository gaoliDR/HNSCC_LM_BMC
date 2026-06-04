library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
library(argparser)

argv <- arg_parser('')
argv <- add_argument(argv,"--os", help="os_time")
argv <- add_argument(argv,"--mRNAsi_result", help="mRNAsi_result")
argv <- parse_args(argv)

mRNAsi_result <- argv$mRNAsi_result
uesos <- argv$os



os<-read.table(uesos,sep = "\t",header = T,check.names = F)
mRNAsi<-read.table(mRNAsi_result,sep = "\t",header = T,check.names = F)
merge_df<-left_join(os,mRNAsi,by="sample")


##cutoff
res.cut <- surv_cutpoint(merge_df,  time = "os_time",event = "os_event",variables = "score")
cutoff<-res.cut$score$estimate
merge_df$group<-ifelse(merge_df$score >cutoff,"High","Low")
table(merge_df$group)

merge_df$group<-factor(merge_df$group,levels = c("Low","High"))
write.table(merge_df,"merge_os_mRNAsi.xls",sep="\t", quote=F,row.names=F)

diff_test<-survdiff(Surv(os_time,os_event)~group,data =merge_df)
p_valuetest<-signif((1 - pchisq(diff_test$chisq,df=1)),3)
p_valuetest
fit<-survfit(Surv(os_time,os_event)~group,data =merge_df)
logrank_p <- round(surv_pvalue(fit)$pval,3)

##HR、95%CI
umodel<-summary(coxph(Surv(os_time,os_event) ~ group, data = merge_df))
HR<- round(umodel$coefficients[2],3)
HR.confint.low<-signif(umodel$conf.int[,"lower .95"],3)
HR.confint.high<-signif(umodel$conf.int[,"upper .95"],3)
umodel


res2<-ggsurvplot(fit,data=merge_df,
                 pval = paste0('logrank p = ',logrank_p,'\nHR = ',HR,'\n95% CI:',HR.confint.low,'-',HR.confint.high),
                 pval.method = TRUE,legend.title="",xlab=" Surivival Time(Days)",ylab="Survival rate",
                 risk.table = TRUE,
                 legend.labs=c('Low','High'),
                 palette = c("#1F78B4","#E31A1C"),
                 conf.int = TRUE)


ggsave_workaround <- function(g) {
  survminer:::.build_ggsurvplot(
    x = g,
    surv.plot.height = NULL,
    risk.table.height = NULL,
    ncensor.plot.height = NULL
  )
}

ggsave(file=paste("TCGA_os.pdf",sep=""),ggsave_workaround(res2),width = 6,height = 6)
ggsave(file=paste("TCGA_os.png",sep=""),ggsave_workaround(res2))

