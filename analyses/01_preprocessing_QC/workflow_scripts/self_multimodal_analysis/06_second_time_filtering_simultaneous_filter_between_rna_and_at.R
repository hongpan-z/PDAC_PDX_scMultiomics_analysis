# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Second time filtering (simultaneous filter between RNA and ATAC)
# Code block : 6 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellname <- rownames(Cdata)

bc <- sapply(cellname,function(X){
    tmp <- strsplit(X,"#")
    return(tmp[[1]][2])
})

write.table(bc,"barcodes_primary_filter.txt",row.names=F,col.names=F,sep="\t",quote=F)

