# ============================================================
# Source doc : workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md
# Section    : 4. Copy cluster labels
# Code block : 5 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
proj_366 <- readRDS("../366_human_multimodal/multimodal_366_human_combined.rds")
proj_395 <- readRDS("../395_human_multimodal/multimodal_395_human_combined.rds")

P366_clusters <- paste0("366_",proj_366@meta.data$renamed_clusters)
P395_clusters <- paste0("395_",proj_395@meta.data$renamed_clusters)

clusters <- c(P366_clusters,P395_clusters)

order(names(table(clusters)))

clusters <- factor(clusters,levels=names(table(clusters)))

proj <- AddMetaData(proj, metadata=clusters, col.name="renamed_clusters")

saveRDS(proj,"all_human_multimodal_combined.rds")

