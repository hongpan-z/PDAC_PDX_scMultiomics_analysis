# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : create seurat project
# Code block : 7 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(dplyr)
library(Matrix)

set.seed(1)

#read in hdf5 file
## the 10x hdf5 file contains both data types. 
#inputdata.10x <- Read10X_h5("../data/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5")

# extract RNA and ATAC data
#rna_counts <- inputdata.10x$`Gene Expression`
#atac_counts <- inputdata.10x$Peaks

#read in pre-extracted count matrix
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/"
raw_counts<-read.table(file=paste0(path_to_raw_data,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#create seurat object without filtering
R366M_human <- CreateSeuratObject(counts = raw_counts, project = "R366M_human")

saveRDS(R366M_human,"R366M_human.rds")
#R366M_human<- readRDS("R366M_human.rds")
