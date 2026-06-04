suppressPackageStartupMessages({
    library(tidyverse) 
    library(ggthemes)
    library(ggprism)
    library(dplyr)
    })


cells = dir("./") %>% .[grepl("score",.)] %>% gsub("_score.xls","",.) %>% gsub("gsva.","",.)


# fc = 0.5 trans for
t_up = 4
t_down = -4

for(eachCell in cells){
    print(eachCell)
    gsva_deg_dir = paste0("gsva.", eachCell, "_score.xls",sep="")
    print(gsva_deg_dir)

    gsva_deg = read.table( gsva_deg_dir, sep = "\t", header = T ,check.names = F)
    
    gsva_deg = gsva_deg[gsva_deg$adj.P.Val<0.05,]
    
    
    dat_plot <- data.frame(id  = gsva_deg$Pathway,
                           t   = gsva_deg$t)
    
    
    dat_plot$threshold <- factor(ifelse(dat_plot$t >= t_up,
                                        "Up",ifelse(dat_plot$t >= t_down,"Not","Down")),
                                levels=c('Up','Down','Not'))
    
    dat_plot <- dat_plot %>% arrange(t)
    dat_plot$id <- factor(dat_plot$id,levels = dat_plot$id)
    
    
    ## 设置不同标签数量
    low_down <- dat_plot %>% filter(t < t_down) %>% nrow()
    low_0    <- dat_plot %>% filter(t < 0) %>% nrow()
    up_0     <- dat_plot %>% filter(t < t_up) %>% nrow()
    up_high <- nrow(dat_plot)
    
    p = ggplot(data = dat_plot,aes(x = id, y = t, fill = threshold)) +
          geom_col() +
          coord_flip() + 
          scale_fill_manual(values = c('Up'= '#36638a','Not'='#cccccc','Down'='#7bcd7b')) +
          geom_hline(yintercept = c(t_down,t_up),color = 'white', linewidth = 0.5,lty='dashed') +
          xlab('') + 
          ylab('t value of GSVA score') +
          guides(fill="none") +
          theme_prism(border = T) +
          theme(
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
          ) +
          ggtitle(paste("HallMark pathways in ",eachCell,"\n tumorLn versus tumor")) +
          geom_text(data = dat_plot[1:low_down,],aes(x = id,y = 0.1,label = id),
                      hjust = 0,color = 'black') + #黑色标签
          geom_text(data = dat_plot[(low_down +1):low_0,],aes(x = id,y = 0.1,label = id),
                    hjust = 0,color = 'grey') + # 灰色标签
          geom_text(data = dat_plot[(low_0 + 1):up_0,],aes(x = id,y = -0.1,label = id),
                    hjust = 1,color = 'grey') + # 灰色标签
          geom_text(data = dat_plot[(up_0 +1):up_high,],aes(x = id,y = -0.1,label = id),
                    hjust = 1,color = 'black') # 黑色标签
    
    dat_plot$length = length(dat_plot$id)
    height = dim(dat_plot)[2] +1
    width = max(dat_plot$length)
    if(width/height >4){
        height = height * 1.5
        width  = width * 0.8
    } 
    pdfFile = paste0("./pdfs/GSVA_barplot_pvalue_",eachCell,".pdf")
    ggsave(pdfFile,p,width = width,height  = height)


}

