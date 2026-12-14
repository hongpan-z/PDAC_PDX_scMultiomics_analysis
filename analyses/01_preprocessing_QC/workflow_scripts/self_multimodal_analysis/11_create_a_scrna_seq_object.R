# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Create a scRNA-seq object
# Code block : 11 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#Create an object with RNA-seq data first
#QC has been done using Seurat(RNA-seq) and ArchR(ATAC-seq)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(ggplot2)

setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")

path_to_raw_data_1 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/"
raw_counts_1 <-read.table(file=paste0(path_to_raw_data_1,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt")$V1
barcodes1 <- gsub('-','.',barcodes1)
all(barcodes1%in%colnames(raw_counts_1))

filtered_counts_1 <- raw_counts_1[,barcodes1]

#create seurat object without filtering
#recommend to add cellranger-arc metadata using parameter 'metadata' here
proj_RNA_1 <- CreateSeuratObject(counts = filtered_counts_1 , project = "R366M_human")

#second RNA project
path_to_raw_data_2 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/"
raw_counts_2 <-read.table(file=paste0(path_to_raw_data_2,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt")$V1
barcodes2 <- gsub('-','.',barcodes2)
all(barcodes2%in%colnames(raw_counts_2))

filtered_counts_2 <- raw_counts_2[,barcodes2]

#create seurat object without filtering
#recommend to add cellranger-arc metadata using parameter 'metadata' here
proj_RNA_2 <- CreateSeuratObject(counts = filtered_counts_2 , project = "R366P_human")

#merge objects
proj_RNA <- merge(
  x = proj_RNA_1,
  y = list(proj_RNA_2),
  add.cell.ids = c("366M_human", "366P_human")
)

