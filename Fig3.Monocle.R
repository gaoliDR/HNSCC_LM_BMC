##Installation
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("monocle")

outdir<-"./"

seurat_match =  readRDS("test.rds")

#Extract data, phenotype data, and feature data from the SeuratObject
data <- as(as.matrix(seurat_match@assays$RNA@counts), 'sparseMatrix')
pd <- new('AnnotatedDataFrame', data = as.data.frame(seurat_match@meta.data))
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

# The number 2 is picked arbitrarily in the line below.
# Where "2" is placed you should place the column number that corresponds to your
# featureData's gene short names.
#Construct monocle cds
gbm_cds <- newCellDataSet(data,
                              phenoData = pd,
                              featureData = fd,
                              lowerDetectionLimit = 0.5,
                              expressionFamily = negbinomial.size())

pData(gbm_cds)$Barcode <-rownames(pData(gbm_cds))
new_pData<-merge(pData(gbm_cds),clus,by="Barcode",sort=F)
rownames(new_pData)<-rownames(pData(gbm_cds))
pData(gbm_cds)<-new_pData


### Requirements fot estimateSizeFactors and estimateDispersions
# estimateSizeFactors() and estimateDispersions() will only work, and are only needed, if you are working with a CellDataSet with a negbinomial() or negbinomial.size() expression family.
gbm_cds <- estimateSizeFactors(gbm_cds)
gbm_cds <- estimateDispersions(gbm_cds)

#Selecting genes with high dispersion across cells
#We can filter genes based on average expression level, and we can additionally select genes that are unusually variable across cells.
disp_table <- dispersionTable(gbm_cds
ordering_genes <- subset(disp_table,
                  mean_expression >= 0.1 &
                                  dispersion_empirical >= 1 * dispersion_fit)
write.table(ordering_genes, file = paste(outdir,'ordering_genes.csv',sep='/'), row.names = F, quote = F,sep=',')
gbm_cds <- setOrderingFilter(gbm_cds, ordering_genes$gene_id)

pdf(file = paste(outdir,"ordering_genes.pdf",sep='/'), width = 9, height = 5)
print(plot_ordering_genes(gbm_cds))
dev.off()

mypdf = paste(outdir,"ordering_genes.pdf",sep='/')
mypng = paste(outdir,"ordering_genes.png",sep='/')
system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))

### Trajectory step 2: reduce data dimensionality
gbm_cds <- reduceDimension(gbm_cds, max_components = 2,
    method = 'DDRTree')

### Trajectory step 3: order cells along the trajectory

gbm_cds <- orderCells(gbm_cds)
write.table(pData(gbm_cds), file = paste(outdir,'cell_Pseudotime.csv',sep='/'), row.names = F, quote = F,sep=',')


tsne_xy <- t(reducedDimS(gbm_cds))
colnames(tsne_xy) <- c('Component1','Component2')
tsne_xy <- cbind(rownames(tsne_xy),tsne_xy)
colnames(tsne_xy)[1] <- 'Barcode'
write.table(tsne_xy, file = paste(outdir,'cell_tsne.csv',sep='/'), row.names = F, quote = F,sep=',')

pData(gbm_cds)[,3]<-as.character(pData(gbm_cds)[,3])
pdf(file = paste(outdir,"cell_trajectory.pdf",sep='/'), width = 9, height = 5)
plot_cell_trajectory(gbm_cds, color_by = "Cluster") +
      ggtitle(sample) + theme(plot.title = element_text(hjust = 0.5),legend.position = "right")
dev.off()

mypdf = paste(outdir,"cell_trajectory.pdf",sep='/')
mypng = paste(outdir,"cell_trajectory.png",sep='/')
system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))

pdf(file = paste(outdir,"Pseudotime_cell_trajectory.pdf",sep='/'), width = 9, height = 5)
plot_cell_trajectory(gbm_cds, color_by = "Pseudotime") +
      ggtitle(sample) + theme(plot.title = element_text(hjust = 0.5),legend.position = "top")
dev.off()

mypdf =  paste(outdir,"Pseudotime_cell_trajectory.pdf",sep='/')
mypng =  paste(outdir,"Pseudotime_cell_trajectory.png",sep='/')
system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))


pdf(file = paste(outdir,"cell_trajectory_cluster.pdf",sep='/'),width = 9, height = 5)
plot_cell_trajectory(gbm_cds, color_by = "Cluster") + facet_wrap(~Cluster, nrow = 2, scales = "free")
dev.off()

mypdf =  paste(outdir,"cell_trajectory_cluster.pdf",sep='/')
mypng =  paste(outdir,"cell_trajectory_cluster.png",sep='/')
system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))


pdf(file = paste(outdir,"cell_trajectory_facet_stat.pdf",sep='/'),width = 9, height = 5)
plot_cell_trajectory(gbm_cds, color_by="State") + facet_wrap(~State, nrow = 1)
dev.off()

pdf(file = paste(outdir,"cell_trajectory_stat.pdf",sep='/'),width = 9, height = 5)
plot_cell_trajectory(gbm_cds, color_by="State")
dev.off()

mypdf = paste(outdir,"cell_trajectory_facet_stat.pdf",sep='/')
mypng = paste(outdir,"cell_trajectory_facet_stat.png",sep='/')
system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))



### Analyzing Branches in Single-Cell Trajectories
#BEAM takes as input a CellDataSet that's been ordered with orderCells and the name of a branch point in the trajectory. It returns a table of significance scores for each gene. Genes that score significant are said to be branch-dependent in their expression.
BEAM_res <- BEAM(gbm_cds, branch_point = 1, cores = 2)  ## branch_point: alternative
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
write.table(BEAM_res, file = paste(outdir,'gene_related_to_branch.txt',sep='/'), row.names = T, quote = F)
# You can visualize changes for all the genes that are significantly branch dependent using a special type of heatmap. Columns are points in pseudotime, rows are genes, and the beginning of pseudotime is in the middle of the heatmap. 
heatmap_gene<-row.names(BEAM_res)[order(BEAM_res$qval)][1:50]
pdf(file = paste(outdir,"branch_dependent_gene_heatmap.pdf",sep='/'), width = 9, height = 5)
plot_genes_branched_heatmap(gbm_cds[heatmap_gene,],
                                          branch_point = 1,
                                          num_clusters = 6,
                                          cores = 2,
                                          use_gene_short_name = T,
                                          show_rownames = T)
## num_clusters: Number of clusters for the heatmap of branch genes
dev.off()

mypdf = paste(outdir,"branch_dependent_gene_heatmap.pdf",sep='/')
mypng = paste(outdir,"branch_dependent_gene_heatmap.png",sep='/')

# We can plot a couple of these genes, such as Pdpn and Sftpb (both known markers of fate in this system), using the plot_genes_branched_pseudotime function
branched_genes <- row.names(BEAM_res)[order(BEAM_res$qval)][1:3]   #top3


pdf(file = paste(outdir,"genes_in_pseudotime.pdf",sep='/'), width = 9, height = 5)
plot_genes_in_pseudotime(gbm_cds[branched_genes,],
                       color_by = "Cluster",
                       ncol = 1) +ggtitle(sample)+
                       theme(plot.title = element_text(hjust = 0.5),legend.position = "right")

dev.off()
mypdf = paste(outdir,"genes_in_pseudotime.pdf",sep='/')
mypng = paste(outdir,"genes_in_pseudotime.png",sep='/')

system(paste("/usr/bin/convert  -density 600",   mypdf ,mypng  ))

save(list =ls(all=TRUE), file=paste(outdir,"monocle.RData",sep="/"))
saveRDS(gbm_cds,file=paste0(outdir,'/',sample,'_monocle.rds'))
