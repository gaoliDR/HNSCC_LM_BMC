library(Seurat)
library(tidyverse)
library(reshape2)

seurat.obj  = readRDS("./annot_HNSCC.rds")

outdir = "./"

prefix = "annot_HNSCC"


seurat.obj@meta.data$group = gsub("[_0-9]*$","",seurat.obj@meta.data$stim)

seurat.obj@meta.data$group = gsub("tumorLn","LMT",seurat.obj@meta.data$group)
seurat.obj@meta.data$group = gsub("tumor","PT",seurat.obj@meta.data$group)


#allcolour <- c("#DC143C", "#0000FF", "#20B2AA", "#FFA500", "#9370DB", "#98FB98", "#F08080", "#1E90FF", "#7CFC00", "#FFFF00", "#808000", "#FF00FF", "#FA8072", "#7B68EE", "#9400D3", "#800080", "#A0522D", "#D2B48C", "#D2691E", "#87CEEB", "#40E0D0", "#5F9EA0", "#FF1493", "#0000CD", "#008B8B", "#FFE4B5", "#8A2BE2", "#228B22", "#E9967A", "#4682B4", "#32CD32", "#F0E68C", "#FFFFE0", "#EE82EE", "#FF6347", "#6A5ACD", "#9932CC", "#8B008B", "#8B4513", "#DEB887")

allcolour <-  c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB")


#cluster_abundance = dcast(as.data.frame(table(Idents( seurat.obj ), seurat.obj@meta.data$group )),Var1~Var2)
cluster_abundance = table(Idents( seurat.obj ), seurat.obj@meta.data$group ) %>%  as.data.frame %>% dcast(., Var1~Var2)
colnames(cluster_abundance)[1] = "Cluster"
write.table(cluster_abundance, file = paste0(outdir, "/CellsRatio/", prefix, "_cluster_abundance.csv"), sep = ",", row.names = F, quote = F)


#cluster_percent = dcast(as.data.frame(prop.table(table(Idents( seurat.obj ), seurat.obj@meta.data$group),margin=1)),Var1~Var2)
cluster_percent = table(Idents( seurat.obj ), seurat.obj@meta.data$group) %>% prop.table(., margin=1)  %>% as.data.frame %>% dcast(., Var1~Var2)
colnames(cluster_percent)[1] = "Cluster"
write.table(cluster_percent, file = paste0(outdir, "/CellsRatio/", prefix, "_cluster_persent.csv"), sep = ",", row.names = F, quote = F)


# draw barplot
sample_number <- length(unique(seurat.obj@meta.data$group))
colour1 <- if (sample_number > 40) hue_pal()(sample_number) else allcolour[1:sample_number]
# # td <- gather(df_r, key = "Cluster Name", value = "Cells Ratio", -Cluster)
td <- table(Idents( seurat.obj ), seurat.obj@meta.data$group) %>% prop.table(., margin=1)  %>% as.data.frame
colnames(td) = c("Cluster", "Cluster Name", "Cells Ratio")

td$counts = table(Idents(seurat.obj))[ td$Cluster ] * td$"Cells Ratio"


#ratio change to pair percentage
td_tmp = table(Idents( seurat.obj ), seurat.obj@meta.data$group) %>% prop.table(., margin=2) %>% prop.table(., margin=1) %>% as.data.frame
colnames(td_tmp) = c("Cluster", "Cluster Name", "Cells Ratio")
td_tmp$combine = paste(td_tmp$Cluster,"_",td_tmp$`Cluster Name`,sep="")
td$`Cells Ratio` = td_tmp[td_tmp$combine %in% paste(td$Cluster,"_",td$`Cluster Name`,sep=""),]$"Cells Ratio"


#td[, 1] <- factor(td[, 1], levels = sort(as.numeric( cluster_percent$Cluster)))
td[, 1] <- factor(td[, 1], levels = sort(  cluster_percent$Cluster) )
td[, 2] <- factor(td[, 2], levels = unique(seurat.obj@meta.data$group))

plt <- ggplot(td, aes(x = td[, 1], y = td[, 3], fill = td[, 2])) +
  geom_bar(position = "stack", stat = "identity") +
  geom_text(aes(label = counts,group=td[, 2] ), position = position_fill(vjust = 0.5 ),  size = 3)  + 
  labs(x = "Cluster Name", y = "Cells Ratio") +
  theme(
    panel.background = element_rect(fill = "transparent", color = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"), axis.text = element_text(color = "black")
  ) +
  scale_y_continuous(expand = c(0.001, 0.001)) +
  scale_fill_manual(values = c("#20B2AA","#FA8072")) +
  #scale_fill_manual(values = c(colour1[2],colour1[1])) +
  guides(fill = guide_legend(keywidth = 1, keyheight = 1, ncol = 1, title = "Group")) +
  theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 0)) + coord_flip()
#c("#20B2AA","#FA8072")

pdf(paste0(outdir, "/CellsRatio/", prefix, "_cluster_persent.pdf"),height = length(levels(seurat.obj))/2, width = 5)
plt
dev.off()

#sample_percent = dcast(as.data.frame(prop.table(table(Idents( seurat.obj ), seurat.obj@meta.data$stim),margin=2)),Var1~Var2)
sample_percent = table(Idents( seurat.obj ), seurat.obj@meta.data$stim) %>% prop.table(., margin=2)   %>% as.data.frame %>% dcast(., Var1~Var2)
colnames(sample_percent)[1] = "Cluster"
write.table(sample_percent, file = paste0(outdir, "/CellsRatio/", prefix, "_sample_persent.csv"), sep = ",", row.names = F, quote = F)

# # cluster_number <- length(row.names(df_c))
cluster_number <- dim(sample_percent)[1]
colour2 <- if (cluster_number > 40) hue_pal()(cluster_number) else allcolour[1:cluster_number]

td_c <- as.data.frame(prop.table(table(Idents( seurat.obj ), seurat.obj@meta.data$stim),margin=2))
colnames(td_c) = c("Cluster", "Sample Name", "Cells Ratio")
# # td_c <- gather(df_c, key = "Sample Name", value = "Cells Ratio", -Cluster)
#td_c[, 1] <- factor(td_c[, 1], levels = sort(as.numeric( sample_percent$Cluster)))
td_c[, 1] <- factor(td_c[, 1], levels = sort( sample_percent$Cluster))
td_c[, 2] <- factor(td_c[, 2], levels = unique(seurat.obj@meta.data$stim))

plt_c <- ggplot(td_c, aes(x = td_c[, 2], y = td_c[, 3], fill = td_c[, 1])) +
  geom_bar(position = "stack", stat = "identity") +
  labs(x = "Cluster Name", y = "Cells Ratio") +
  theme(
    panel.background = element_rect(fill = "transparent", color = "black"),
    legend.key = element_rect(fill = "transparent", color = "transparent"), axis.text = element_text(color = "black")
  ) +
  scale_y_continuous(expand = c(0.001, 0.001)) +
  scale_fill_manual(values = colour2) +
  guides(fill = guide_legend(keywidth = 1, keyheight = 1, ncol = 1, title = "Cluster")) +
  theme(axis.text.x = element_text(vjust = 0.5, hjust = 0.5, angle = 90))


pdf(paste0(outdir, "/CellsRatio/", prefix, "_sample_persent.pdf"))
plt_c
dev.off()

png(paste0(outdir, "/CellsRatio/", prefix, "_sample_persent.png"), type = "cairo-png")
plt_c
dev.off()

