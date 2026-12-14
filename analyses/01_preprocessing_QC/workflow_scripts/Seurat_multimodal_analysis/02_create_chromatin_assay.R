# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Create chromatin assay
# Code block : 2 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
library(hdf5r)
#merge the peak sets of datasets
#read in peak sets
matrix_1 <- Read10X_h5("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/filtered_feature_bc_matrix.h5")

atac_counts_1 <- matrix_1$Peaks

matrix_2 <- Read10X_h5("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/filtered_feature_bc_matrix.h5")

atac_counts_2 <- matrix_2$Peaks

#map peak coordinates to a data frame
peakregion1.vct <- sapply(rownames(atac_counts_1),function(string){
    split_tmp = strsplit(string,":")[[1]]
    chr = split_tmp[1]
    return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
})

peakregion1.df <- as.data.frame(matrix(peakregion1.vct,ncol=3,byrow=T))
colnames(peakregion1.df) <- c("chr","start","end")

peakregion2.vct <- sapply(rownames(atac_counts_2),function(string){
    split_tmp = strsplit(string,":")[[1]]
    chr = split_tmp[1]
    return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
})

peakregion2.df <- as.data.frame(matrix(peakregion2.vct,ncol=3,byrow=T))
colnames(peakregion2.df) <- c("chr","start","end")

#convert df to gr object
peakregion1.gr <- makeGRangesFromDataFrame(peakregion1.df)
peakregion2.gr <- makeGRangesFromDataFrame(peakregion2.df)

#keep identified chromosomes
chr_keep <- seqlevels(peakregion1.gr)[1:24]
chr_keep
peakregion1.gr <- keepSeqlevels(peakregion1.gr, pruning.mode="coarse", chr_keep)
peakregion2.gr <- keepSeqlevels(peakregion2.gr, pruning.mode="coarse", chr_keep)

#merge peak sets
peakcombined.gr <- reduce(x = c(peakregion1.gr, peakregion2.gr))

#read in filtered bacodes list
barcodes1 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt")$V1

barcodes2 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt")$V1

# create fragment objects
frags1 <- CreateFragmentObject(
  path = "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/atac_fragments.tsv.gz",
  cells = barcodes1
)

frags2 <- CreateFragmentObject(
  path = "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/atac_fragments.tsv.gz",
  cells = barcodes2
)

#Quantify peaks in each dataset
peakcount1 <- FeatureMatrix(
  fragments = frags1,
  features = peakcombined.gr,
  cells = barcodes1
)

colnames(peakcount1) <- gsub("-",".",colnames(peakcount1))

peakcount2 <- FeatureMatrix(
  fragments = frags2,
  features = peakcombined.gr,
  cells = barcodes2
)

colnames(peakcount2) <- gsub("-",".",colnames(peakcount2))

# update cell names in fragment objects
frags1@cells <- gsub("-", ".", frags1@cells)
names(frags1@cells) <- frags1@cells
frags2@cells <- gsub("-", ".", frags2@cells)
names(frags2@cells) <- frags2@cells

#create ATAC-seq assays and objects
proj1_assay <- CreateChromatinAssay(peakcount1, fragments = frags1)
proj1 <- CreateSeuratObject(proj1_assay, assay = "ATAC", project = "A366M_human")

proj2_assay <- CreateChromatinAssay(peakcount2, fragments = frags2)
proj2 <- CreateSeuratObject(proj2_assay, assay = "ATAC", project = "A366P_human")

#merge objects
proj_ATAC <- merge(
  x = proj1,
  y = list(proj2),
  add.cell.ids = c("366M_human", "366P_human")
)

