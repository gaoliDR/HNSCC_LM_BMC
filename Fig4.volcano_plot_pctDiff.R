suppressMessages({
library(ggplot2)
library(argparser)})

argv <- arg_parser('')
argv <- add_argument(argv,"--das", help="the differential analysis result")
argv <- add_argument(argv,"--cpname", help="the compare name")
argv <- add_argument(argv,"--fc", help="the foldchange vlaue")
argv <- add_argument(argv,"--pvalue", help="the p value")
argv <- add_argument(argv,"--padj", help="the p adjust value")
argv <- add_argument(argv,"--outdir", help="the output dir")
argv <- parse_args(argv)

das <- argv$das
cpname <- argv$cpname
fc <- argv$fc
p <- argv$pvalue
q <- argv$padj
outdir <- argv$outdir

if (!is.na(fc)){fc <-as.numeric(fc)}
if (!is.na(p)){p <-as.numeric(p)}
if (!is.na(q)){q <-as.numeric(q)}

das_frame <- read.delim(das,header=TRUE,sep='\t',quote='')



if (is.na(p)) {

    volcano <- subset(das_frame,select=c(ID,log2FoldChange,padj))

    volcano["group"] <- "NO"
    volcano[which( volcano["log2FoldChange"] >= fc),"group"] <- "UP"
    volcano[which( volcano["log2FoldChange"] <= -fc),"group"] <- "DOWN"
    NO_number <- nrow(volcano[which(volcano["group"]=='NO'),])
    UP_number <- nrow(volcano[which(volcano["group"]=='UP'),])
    DOWN_number <- nrow(volcano[which(volcano["group"]=='DOWN'),])
    volcano[which(volcano["group"]=='NO'),"group"] <- paste('NO',NO_number,sep=' ')
    volcano[which(volcano["group"]=='UP'),"group"] <- paste('UP',UP_number,sep=' ')
    volcano[which(volcano["group"]=='DOWN'),"group"] <- paste('DOWN',DOWN_number,sep=' ')
    volcano$group <- factor(volcano$group,levels=c(paste('UP',UP_number,sep=' '),paste('DOWN',DOWN_number,sep=' '),paste('NO',NO_number,sep=' ')))
    fc_min <- min(volcano$log2FoldChange)
    fc_max <- max(volcano$log2FoldChange)
    x_breaks <- c(0,-q,q,pretty(volcano$padj,n=4))
    if (length(unique(round(pretty(volcano$padj,n=3))))==length(round(pretty(volcano$padj,n=3)))){
        x_labels <- c(0,-q,q,round(pretty(volcano$padj,n=4)))
    }else{
        x_labels <- c(0, -q,q,pretty(volcano$padj,n=3))
    }
    P <- ggplot(volcano,aes(x=log2FoldChange,y=padj,group=group,color=group)) +
        geom_point() +
        labs(title=cpname,color=paste('|log2FoldChange| > ',fc,sep=''),y="Delta Percent") +
        theme(plot.title=element_text(hjust=0.5)) +
        scale_x_continuous(breaks=c(-fc,fc,round(seq(fc_min,fc_max,by=(fc_max-fc_min)/4)))) +
        #scale_y_continuous(breaks=c(-q, q, round(seq( q_min, q_max,by=( q_max- q_min)/4)))) +
        scale_y_continuous(breaks=x_breaks[x_breaks!=0],labels=x_labels[x_labels!=0]) +
        geom_vline(xintercept=c(-fc,fc),linetype='dotdash',size=0.8,color='grey') +
        geom_hline(yintercept=q,linetype='dotdash',size=0.8,color='grey')
}

if (is.na(q)) {
    volcano <- subset(das_frame,select=c(ID,log2FoldChange,pvalue))

    volcano["group"] <- "NO"
    volcano[which(volcano["pvalue"] <= p & volcano["log2FoldChange"] >= fc),"group"] <- "UP"
    volcano[which(volcano["pvalue"] <= p & volcano["log2FoldChange"] <= -fc),"group"] <- "DOWN"
    NO_number <- nrow(volcano[which(volcano["group"]=='NO'),])
    UP_number <- nrow(volcano[which(volcano["group"]=='UP'),])
    DOWN_number <- nrow(volcano[which(volcano["group"]=='DOWN'),])
    volcano[which(volcano["group"]=='NO'),"group"] <- paste('NO',NO_number,sep=' ')
    volcano[which(volcano["group"]=='UP'),"group"] <- paste('UP',UP_number,sep=' ')
    volcano[which(volcano["group"]=='DOWN'),"group"] <- paste('DOWN',DOWN_number,sep=' ')
    volcano$group <- factor(volcano$group,levels=c(paste('UP',UP_number,sep=' '),paste('DOWN',DOWN_number,sep=' '),paste('NO',NO_number,sep=' ')))
    fc_min <- min(volcano$log2FoldChange)
    fc_max <- max(volcano$log2FoldChange)
    x_breaks <- c(-log10(p),pretty(-log10(volcano$pvalue),n=3))
    if (length(unique(round(pretty(-log10(volcano$pvalue),n=3))))==length(round(pretty(-log10(volcano$pvalue),n=3)))){
        x_labels <- c(round(-log10(p),3),round(pretty(-log10(volcano$pvalue),n=3)))
    }else{
        x_labels <- c(round(-log10(p),3),pretty(-log10(volcano$pvalue),n=3))
    }
    P <- ggplot(volcano,aes(x=log2FoldChange,y=-log10(pvalue),group=group,color=group)) +
        geom_point() +
        labs(title=cpname,color=paste('pvalue<',p,'\n','|log2FoldChange|>',fc,sep='')) +
        theme(plot.title=element_text(hjust=0.5)) +
        scale_x_continuous(breaks=c(-fc,fc,round(seq(fc_min,fc_max,by=(fc_max-fc_min)/4)))) +
        scale_y_continuous(breaks=x_breaks[x_breaks!=0],labels=x_labels[x_labels!=0]) +
        geom_vline(xintercept=c(-fc,fc),linetype='dotdash',size=0.8,color='grey') +
        geom_hline(yintercept=-log10(p),linetype='dotdash',size=0.8,color='grey')
}

P <- P + theme(panel.background=element_rect(fill="transparent"),axis.line=element_line())

if (!is.na(p)) {
  file_name = paste0(cpname,'_pval_volcano' )
  }else if(! is.na(q)){
  file_name = paste0(cpname,'_padj_volcano' )
  }else{
  file_name = paste0(cpname,'__volcano' )
  }

pdf(file=paste(outdir,'/',file_name,'.pdf',sep=''))
print(P)
dev.off()
svg(filename=paste(outdir,'/',file_name,'.svg',sep=''))
print(P)
dev.off()
ggsave(file=paste(outdir,'/',file_name,'.png',sep=''),type='cairo-png',plot=P)

