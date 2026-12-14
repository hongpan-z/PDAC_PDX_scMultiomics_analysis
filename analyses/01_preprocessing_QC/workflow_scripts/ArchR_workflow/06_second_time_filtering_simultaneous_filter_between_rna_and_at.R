# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Second time filtering (simultaneous filter between RNA and ATAC)
# Code block : 6 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellname <- rownames(Cdata)

bc <- sapply(cellname,function(X){
    tmp <- strsplit(X,"#")
    return(tmp[[1]][2])
})

write.table(bc,"barcodes_primary_filter.txt",row.names=F,col.names=F,sep="\t",quote=F)

