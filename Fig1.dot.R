
library(Seurat)
library(ggplot2)

annot_lm_rds = "input.rds"

annot_lm_rds =  readRDS(annot_lm_rds)
dim(annot_lm_rds)

final_lm_markers = read.table("mark.xls",sep="\t",header=F)$V1

p_lm_final = DotPlot(
    object = annot_lm_rds, 
    features = final_lm_markers) + 
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), text = element_text(size = 13),axis.text=element_text(size=13))

ggsave("dot.pdf", p_lm_final ,width=length(final_lm_markers)/3, height = length(levels(annot_lm_rds))/2.5)
