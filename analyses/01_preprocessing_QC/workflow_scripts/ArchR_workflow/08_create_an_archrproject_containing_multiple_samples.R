# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Create an ArchRproject containing multiple samples
# Code block : 8 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_human_combined")

library(ArchR)
library(parallel)
set.seed(1)

addArchRThreads(threads = 32)
addArchRGenome("hg38")

proj <- ArchRProject(
  ArrowFiles = c("../366M_human/366M_human_ATAC/ArrowFiles/366M_human_ATAC.arrow", "../366P_human/366P_human_ATAC/ArrowFiles/366P_human_ATAC.arrow"), 
  outputDirectory = "366_human_combined_ATAC",
  copyArrows = TRUE #This is recommened so that if you modify the Arrow files you have an original copy for later usage.
)

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellname <- rownames(Cdata)

#filter by barcodes
#get barcodes
bc1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt",header=F)$V1
cellnames1 <- paste0("366M_human_ATAC#",bc1)

bc2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt",header=F)$V1
cellnames2 <- paste0("366P_human_ATAC#",bc2)

cellnames <- c(cellnames1,cellnames2)

subproj <- subsetCells(proj, cellNames = cellnames)

proj <- saveArchRProject(ArchRProj = subproj)
