library(infercnv)
library(argparse)
library(Seurat)
parser = ArgumentParser()
parser$add_argument("--rds", help="rdsfile")
parser$add_argument("--barcode_cluster", help="barcode_cluster.csv,no colname")
parser$add_argument("--gtf", help="transcript_gtf.csv")
parser$add_argument("--ref_group", help="the reference group")
parser$add_argument("--out_dir", help="the out_dir of results")
args <- parser$parse_args()
str(args)

rds = args$rds
barcode_cluster = args$barcode_cluster
gtf = args$gtf
ref_group = args$ref_group
ref_group = unlist(strsplit(ref_group, ","))
out_dir = args$out_dir

pbmc  = readRDS(rds)
gb = pbmc@assays$RNA@counts
ori_barcode <- read.table(barcode_cluster,row.names=1,sep=',',header=F,stringsAsFactors = F)
m<-na.omit(match(rownames(ori_barcode),colnames(gb)))
data<-gb[,m]

n<-na.omit(match(colnames(data),rownames(ori_barcode)))
common_barcode<-data.frame(ori_barcode[n,])
rownames(common_barcode)<-colnames(data)
common_barcode$ori_barcode.n... <- as.character(common_barcode$ori_barcode.n...)

transcript_gtf <- read.table(gtf,sep=',',header=F,stringsAsFactors = F,row.names = 1)

infercnv_obj = CreateInfercnvObject(
  raw_counts_matrix = as.matrix(data),
  annotations_file = common_barcode,
  delim=",",
  gene_order_file=transcript_gtf,
  ref_group_names=ref_group)

infercnv_obj_default = infercnv::run(
  infercnv_obj,
  cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
  out_dir=out_dir,
  cluster_by_groups=TRUE,
  denoise=TRUE,
  plot_steps=T,
  scale_data=T,
  noise_filter=0.12,
  analysis_mode='subclusters',
  tumor_subcluster_partition_method = "random_trees",
  HMM=TRUE,
  HMM_type='i6',
  num_threads = 15
)
