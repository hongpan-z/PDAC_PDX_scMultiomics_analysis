# ============================================================
# Source doc : workflow/10xMultiome_extract_CountMatrix.md
# Section    : choose feature type
# Code block : 2 of 3
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#Gene Expression OR Peaks
#seurat asks for Gene Expression matrix
gene.names <- feature.names[which(feature.names$V3=="Gene Expression"),]
#label duplicate symbols with '.n' suffix
dupgenes <- names(table(gene.names$V2))[which(table(gene.names$V2)>=2)]
for(i in dupgenes){
    dupidx <- which(gene.names$V2 == i)
    for(j in 2:length(dupidx)){
        gene.names$V2[dupidx[j]] <- paste0(gene.names$V2[dupidx[j]],".",(j-1))
    }
}

mtx <- as.matrix(mat)
exp.mtx <- mtx[gene.names$V1,]
rownames(exp.mtx) <- gene.names$V2

