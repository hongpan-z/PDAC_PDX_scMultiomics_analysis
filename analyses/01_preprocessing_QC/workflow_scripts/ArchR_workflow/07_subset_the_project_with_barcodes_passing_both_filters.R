# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Subset the project with barcodes passing both filters
# Code block : 7 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
library(ArchR)
set.seed(1)

proj <- loadArchRProject(path = "366_human_ATAC")
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)

#get barcodes
bc <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt",header=F)
bc <- bc$V1

cellnames <- paste0("366M_human_ATAC#",bc)

subproj <- subsetCells(proj, cellNames = cellnames)

#save and substitute the previous one
proj <- saveArchRProject(ArchRProj = subproj)

