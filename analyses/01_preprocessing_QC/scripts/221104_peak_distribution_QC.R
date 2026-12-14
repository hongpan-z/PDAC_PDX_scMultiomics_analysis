# ============================================================
# Source     : scripts/221104_peak_distribution_QC.R
# Analysis   : 01_preprocessing_QC
# Manuscript : Methods / QC - ATAC QC
# ============================================================
setwd("/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")

library(Seurat)
library(GenomicRanges)

proj<-readRDS('multimodal_366_human_combined.rds')

ATAC.assay <- GetAssay(proj, assay="ATAC")
peak.gr <- ATAC.assay@ranges

#read in TSS file
tss.df <- read.table("/nv/vol190/zanglab/hz9fq/annotation/Human/hg38_gene_annotation_geneID_LenOrder_TSS.bed", header=F)
tss.df$V2 <- tss.df$V2+1

#overlap with TSS +/- 1kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-1000
tss.df.use$V3 <- tss.df.use$V3+1000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res1<-countOverlaps(peak.gr, tss.gr)

#overlap with TSS +/- 2kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-2000
tss.df.use$V3 <- tss.df.use$V3+2000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res2<-countOverlaps(peak.gr, tss.gr)

#overlap with TSS +/- 2kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-3000
tss.df.use$V3 <- tss.df.use$V3+3000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res3<-countOverlaps(peak.gr, tss.gr)

print(paste0("<=1kb: ", length(which(res1>0))))
print(paste0("1kb-2kb: ", (length(which(res2>0))-length(which(res1>0)))))
print(paste0("2kb-3kb: ", (length(which(res3>0))-length(which(res2>0)))))
print(paste0("non-promoter: ", (length(res1)-length(which(res3>0)))))



#Mouse
setwd("/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_mouse_multimodal")

library(Seurat)
library(GenomicRanges)

proj<-readRDS('multimodal_366_mouse_combined.rds')

ATAC.assay <- GetAssay(proj, assay="ATAC")
peak.gr <- ATAC.assay@ranges

#read in TSS file
tss.df <- read.table("/nv/vol190/zanglab/hz9fq/annotation/Mouse/mm10_gene_annotation_geneID_LenOrder_TSS.bed", header=F)
tss.df$V2 <- tss.df$V2+1

#overlap with TSS +/- 1kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-1000
tss.df.use$V3 <- tss.df.use$V3+1000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res1<-countOverlaps(peak.gr, tss.gr)

#overlap with TSS +/- 2kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-2000
tss.df.use$V3 <- tss.df.use$V3+2000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res2<-countOverlaps(peak.gr, tss.gr)

#overlap with TSS +/- 2kb
tss.df.use <- tss.df
tss.df.use$V2 <- tss.df.use$V2-3000
tss.df.use$V3 <- tss.df.use$V3+3000

tss.gr <- GRanges(
    seqnames = factor(tss.df.use$V1),
    ranges = IRanges(start = tss.df.use$V2,end = tss.df.use$V3)
)

res3<-countOverlaps(peak.gr, tss.gr)

print(paste0("<=1kb: ", length(which(res1>0))))
print(paste0("1kb-2kb: ", (length(which(res2>0))-length(which(res1>0)))))
print(paste0("2kb-3kb: ", (length(which(res3>0))-length(which(res2>0)))))
print(paste0("non-promoter: ", (length(res1)-length(which(res3>0)))))

