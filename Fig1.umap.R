library(Seurat)
library(ggplot2)
library(ggsci)
ggsci::scale_fill_npg(palette ="nrc")

annot_rds = readRDS("./annot.rds")
nType  = length(levels(annot_rds))

annot_rds@meta.data$celltype = Idents(annot_rds)

Idents(annot_rds) = annot_rds@meta.data$celltype

p_c = DimPlot(annot_rds,
       label.size=6,
        pt.size =0.3,
        cols    = pal_npg("nrc",alpha = 0.9)(length(unique(annot_rds@meta.data$seurat_clusters))),
        label   = T,
        group.by = "seurat_clusters"
       ) + 
    NoLegend() + 
    theme(
        axis.text  = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black")
    )

p = DimPlot(annot_rds,
        label.size=6,
        pt.size =0.3,
        cols    = pal_npg("nrc",alpha = 0.9)(nType),
        label   = T,
       ) + 
    NoLegend() + 
    theme(
        axis.text  = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black")
    ) 

p_g = DimPlot(annot_rds,
        label.size=6,
        pt.size =0.3,
        cols    = pal_npg("nrc",alpha = 0.9)(nType),
        label   = T,
        split.by = "group"
       ) + 
    NoLegend() + 
    theme(
        axis.text  = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black")
    )


p_g2 = DimPlot(annot_rds,
        label.size=6,
        pt.size =0.3,
        cols    = pal_npg("nrc",alpha = 0.9)(nType),
        label   = T,
        split.by = "group2"
       ) + 
    NoLegend() + 
    theme(
        axis.text  = element_text(size = 15,color = "black"),
        axis.title = element_text(size = 15,color = "black")
    )
