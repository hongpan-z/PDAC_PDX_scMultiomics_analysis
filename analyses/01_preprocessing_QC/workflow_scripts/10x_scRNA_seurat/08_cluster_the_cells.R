# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : cluster the cells
# Code block : 8 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_human <- FindNeighbors(R366M_human, dims = 1:15)
#Optimal resolution often increases for larger datasets. 
R366M_human <- FindClusters(R366M_human, resolution = 0.5)
# Look at cluster IDs of the first 5 cells
head(Idents(R366M_human), 5)

#rename the clusters
clusterCount <- length(levels(R366M_human@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(R366M_human@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
R366M_human <- AddMetaData(R366M_human,renamed_clusters,col.name = "renamed_clusters")
R366M_human <- SetIdent(R366M_human, value = "renamed_clusters")

saveRDS(R366M_human,"R366M_human.rds")
