# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : second time filtering (simultaneous filter between RNA and ATAC)
# Code block : 9 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(dplyr)
library(Matrix)

R395P_mouse<- readRDS("R395P_mouse.rds")

cellname <- Cells(R395P_mouse)

bc <- gsub("[.]","-",cellname)
length(bc)
write.table(bc,"barcodes_primary_filter.txt",row.names=F,col.names=F,sep="\t",quote=F)

ATAC_bc <- read.table("/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/395P_mouse/barcodes_primary_filter.txt",header=F)
ATAC_bc <- ATAC_bc$V1

bc_pf <- intersect(ATAC_bc,bc)
length(bc_pf)

write.table(bc_pf,"barcodes_passing_both_filters.txt",row.names=F,col.names=F,sep="\t",quote=F)

cellname_pf <- gsub("[-]",".",bc_pf)
R395P_mouse_pf <- subset(R395P_mouse,cells=cellname_pf)

saveRDS(R395P_mouse_pf,"R395P_mouse.rds")

R395P_mouse <- R395P_mouse_pf
