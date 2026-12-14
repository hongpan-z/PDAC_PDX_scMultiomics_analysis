# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Create chromatin assay
# Code block : 2 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(hdf5r)
library(GenomicRanges)
#merge the peak sets of datasets
#read in peak sets
matrix_1 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_1 <- matrix_1$Peaks

matrix_2 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_2 <- matrix_2$Peaks

matrix_3 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_3 <- matrix_3$Peaks

matrix_4 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_4 <- matrix_4$Peaks

#map peak coordinates to grange
getCoord <- function(string_coord){
    peakregion.vct <- sapply(
        string_coord, function(string){
        split_tmp = strsplit(string,":")[[1]]
        chr = split_tmp[1]
        return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
    })
    
    peakregion.df <- as.data.frame(matrix(peakregion.vct, ncol=3, byrow=T))
    colnames(peakregion.df) <- c("chr","start","end")
    
    peakregion.gr <- makeGRangesFromDataFrame(peakregion.df)
    return(peakregion.gr)
}

peakregion1.gr <- getCoord(rownames(atac_counts_1))
peakregion2.gr <- getCoord(rownames(atac_counts_2))
peakregion3.gr <- getCoord(rownames(atac_counts_3))
peakregion4.gr <- getCoord(rownames(atac_counts_4))

#keep identified chromosomes
chr_keep <- seqlevels(peakregion1.gr)[1:21]
chr_keep
peakregion1.gr <- keepSeqlevels(peakregion1.gr, pruning.mode="coarse", chr_keep)
peakregion2.gr <- keepSeqlevels(peakregion2.gr, pruning.mode="coarse", chr_keep)
peakregion3.gr <- keepSeqlevels(peakregion3.gr, pruning.mode="coarse", chr_keep)
peakregion4.gr <- keepSeqlevels(peakregion4.gr, pruning.mode="coarse", chr_keep)

#merge peak sets
peakcombined.gr <- reduce(x = c(peakregion1.gr, peakregion2.gr,peakregion3.gr,peakregion4.gr))

#read in filtered bacodes list
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_mouse/barcodes_passing_both_filters.txt")$V1

barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_mouse/barcodes_passing_both_filters.txt")$V1

barcodes3 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395M_mouse/barcodes_passing_both_filters.txt")$V1

barcodes4 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395P_mouse/barcodes_passing_both_filters.txt")$V1

# create fragment objects
frags1 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes1
)

frags2 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes2
)

frags3 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes3
)

frags4 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes4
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

peakcount3 <- FeatureMatrix(
  fragments = frags3,
  features = peakcombined.gr,
  cells = barcodes3
)

colnames(peakcount3) <- gsub("-",".",colnames(peakcount3))

peakcount4 <- FeatureMatrix(
  fragments = frags4,
  features = peakcombined.gr,
  cells = barcodes4
)

colnames(peakcount4) <- gsub("-",".",colnames(peakcount4))

#create ATAC-seq assays and objects
proj1_assay <- CreateChromatinAssay(peakcount1, fragments = frags1)
proj1 <- CreateSeuratObject(proj1_assay, assay = "ATAC", project = "A366M_mouse")

proj2_assay <- CreateChromatinAssay(peakcount2, fragments = frags2)
proj2 <- CreateSeuratObject(proj2_assay, assay = "ATAC", project = "A366P_mouse")

proj3_assay <- CreateChromatinAssay(peakcount3, fragments = frags3)
proj3 <- CreateSeuratObject(proj3_assay, assay = "ATAC", project = "A395M_mouse")

proj4_assay <- CreateChromatinAssay(peakcount4, fragments = frags4)
proj4 <- CreateSeuratObject(proj4_assay, assay = "ATAC", project = "A395P_mouse")

#merge objects
proj_ATAC <- merge(
  x = proj1,
  y = list(proj2, proj3, proj4),
  add.cell.ids = c("366M_mouse", "366P_mouse", "395M_mouse", "395P_mouse")
)

