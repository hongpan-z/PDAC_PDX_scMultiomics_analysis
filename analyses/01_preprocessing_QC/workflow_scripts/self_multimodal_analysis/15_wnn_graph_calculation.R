# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : WNN graph calculation
# Code block : 15 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
proj <- FindMultiModalNeighbors(proj, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
proj <- RunUMAP(proj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
proj <- FindClusters(proj, graph.name = "wsnn", algorithm = 3, verbose = FALSE)

#rename clusters
clusterCount <- length(levels(proj@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(proj@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
proj <- AddMetaData(proj,renamed_clusters,col.name = "renamed_clusters")
proj <- SetIdent(proj, value = "renamed_clusters")

saveRDS(proj,"multimodal_366_human_combined.rds")

# perform sub-clustering on cluster 6 to find additional structure
#pbmc <- FindSubCluster(pbmc, cluster = 6, graph.name = "wsnn", algorithm = 3)
#Idents(pbmc) <- "sub.cluster"
