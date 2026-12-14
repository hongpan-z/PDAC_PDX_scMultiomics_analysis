# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : WNN graph calculation and clustering
# Code block : 5 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
combined.proj <- FindMultiModalNeighbors(combined.proj, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
combined.proj <- RunUMAP(combined.proj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
combined.proj <- FindClusters(combined.proj, graph.name = "wsnn", algorithm = 3, verbose = FALSE)

#rename clusters
clusterCount <- length(levels(combined.proj@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(combined.proj@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
combined.proj <- AddMetaData(combined.proj,renamed_clusters,col.name = "renamed_clusters")
combined.proj <- SetIdent(combined.proj, value = "renamed_clusters")

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")

