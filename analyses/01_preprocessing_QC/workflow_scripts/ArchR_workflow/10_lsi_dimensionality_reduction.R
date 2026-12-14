# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : LSI dimensionality reduction
# Code block : 10 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
set.seed(1)
# run step 8 and replace "IterativeLSI" here with "Harmony" if batch effect correction is neccessary!
proj <- addIterativeLSI(ArchRProj = proj, useMatrix = "TileMatrix", name = "IterativeLSI", force = TRUE)

# call clusters in this reduced dimension sub-space (seurat graph clustering)
# proj <- addClusters(input = proj, reducedDims = "IterativeLSI")

