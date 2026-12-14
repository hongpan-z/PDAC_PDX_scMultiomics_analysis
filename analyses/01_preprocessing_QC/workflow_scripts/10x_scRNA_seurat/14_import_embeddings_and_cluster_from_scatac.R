# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : import embeddings and cluster from scATAC
# Code block : 14 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(dplyr)
library(Matrix)

R395P_human <- readRDS("R395P_human.rds")

cellnames <- rownames(R395P_human[[]])

ATAC_data <- read.delim("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/395P_human/395P_human_ATAC_umap_Embeddings.txt",header=T,row.names=1,sep="\t")

bc_ATAC <- sapply(rownames(ATAC_data),function(X){
    tmp <- strsplit(X,"#")
    return(tmp[[1]][2])
})

#change cell name format
bc_ATAC <- unname(bc_ATAC)
cellnames_ATAC <- gsub("-",".",bc_ATAC)
rownames(ATAC_data) <- cellnames_ATAC

#reorder ATAC cells according to the order in RNA
ATAC_data <- ATAC_data[cellnames,]

#write in cluter
ATAC_data$Clusters <- factor(ATAC_data$Clusters,levels=c(1:length(unique(ATAC_data$Clusters))))
R395P_human$ATAC_clusters <- ATAC_data$Clusters
R395P_human <- SetIdent(R395P_human, value = "ATAC_clusters")

#store the cell-name-changed embedding table
write.table(ATAC_data,"395P_human_ATAC_umap_Embeddings_mod.txt",row.names=T,col.names=T,quote=F,sep="\t")

saveRDS(R395P_human,"R395P_human.rds")

