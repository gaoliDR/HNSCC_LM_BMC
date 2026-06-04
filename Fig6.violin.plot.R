
suppressPackageStartupMessages({
    library(circlize)
    library(tidyverse)
    library(ggplot2)
    library(ggpubr)
    library(reshape2)
    })

library(Seurat)


m = "input.rds"

mag_ = readRDS(m )
mag_@meta.data$group2 = ifelse(mag_@meta.data$seurat_clusters %in% c(0,1,4),"LMEC","mEC")


data = subset(mag_,features = c("APOL1", "TOP2A", "CENPF", "IFI27", "CCL20", "RBP1", "CDC20", "BIRC5", "CDKN3"))

mat = GetAssayData(data,slot="data") %>% 
    as.matrix %>% 
    t %>% 
    as.data.frame %>% rownames_to_column(var="cellID") 

meta = data@meta.data %>% rownames_to_column(var="cellID")

new_mat = left_join(mat,meta,by="cellID") %>% select(c("cellID","APOL1", "TOP2A", "CENPF", "IFI27", "CCL20", "RBP1", "CDC20", "BIRC5", "CDKN3","group2")) %>% rename("group"="group2") 

sub_mat = new_mat %>% select(c("cellID","APOL1", "TOP2A", "CENPF", "group"))  %>% melt

p = ggviolin(sub_mat, 
         x = "variable", 
         y = "value", 
         fill = "group", 
         palette = "viridis",
         add = "mean_sd", 
         add.params = list(fill = "white"),
         xlab = "",
         ylab = "expression",legend="") + 
    stat_compare_means(aes(group=group),method="wilcox.test",label.y= c(4,4,4),label = "p.signif") + 
    theme(
        axis.text.x = element_text(size = 10,color = "black"),
        axis.text.y = element_text(size = 10,color = "black"),
        axis.title.y = element_text(size = 10,color = "black")) + 
    theme(legend.position='top')


p = VlnPlot(mag_,
        features = c("APOL1", "TOP2A", "CENPF"),
        group.by = "group2") 

p = VlnPlot(mag_,
        features = c("APOL1", "TOP2A", "CENPF"),
        group.by = "group2") + 
    theme(
        text = element_text(size = 13),
        axis.text=element_text(size=13))

ggsave("LMEC_vs_EC_featureExpression.pdf", p, width=8, height=4 )
