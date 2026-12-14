# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : WNN graph calculation
# Code block : 5 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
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
