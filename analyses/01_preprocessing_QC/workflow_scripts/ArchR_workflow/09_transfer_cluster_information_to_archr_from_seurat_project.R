# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Transfer cluster information to ArchR (from Seurat project)
# Code block : 9 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
head(Cdata)

library(Seurat)

SeuratProject <- readRDS( "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")

seurat.meta<- SeuratProject[[]]
rownames(seurat.meta) <- gsub("\\.","-",rownames(seurat.meta))
rownames(seurat.meta) <- gsub("human_","human_ATAC#",rownames(seurat.meta))

head(seurat.meta)

#reorder seurat.meta to make sure its rownames are in the same order as Cdata
seurat.meta <- seurat.meta[rownames(Cdata),]

proj <- addCellColData(
    ArchRProj = proj,
    data = as.integer(seurat.meta$renamed_clusters),
    name = "seurat_renamed_clusters",
    cells = rownames(Cdata),
    force = TRUE
)

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
head(Cdata)

proj <- saveArchRProject(ArchRProj = proj)
