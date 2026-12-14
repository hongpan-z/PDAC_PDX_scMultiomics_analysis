# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Build pseudo-bulk replicates and call peaks
# Code block : 12 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
proj <- loadArchRProject(path = "366_human_combined_ATAC")

#make pseudo-bulk replicates
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "seurat_renamed_clusters")

#load annaconda first
pathToMacs2 <- findMacs2()

#call peaks
proj <- addReproduciblePeakSet(
    ArchRProj = proj, 
    groupBy = "seurat_renamed_clusters", 
    pathToMacs2 = pathToMacs2,
    additionalParams = "--nomodel --nolambda -q 0.01 --extsize 100",
    force=TRUE
)

#add peak matrix
proj <- addPeakMatrix(proj)

getAvailableMatrices(proj)

proj <- saveArchRProject(ArchRProj = proj)
