# ============================================================
# Source doc : workflow/Seurat_RNA_multi_projects_combined_analysis.md
# Section    : 4. copy cluster labels
# Code block : 4 of 7
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_clusters <- paste0("366M_",R366M_human@meta.data$renamed_clusters)
R366P_clusters <- paste0("366P_",R366P_human@meta.data$renamed_clusters)
R395M_clusters <- paste0("395M_",R395M_human@meta.data$renamed_clusters)
R395P_clusters <- paste0("395P_",R395P_human@meta.data$renamed_clusters)

clusters <- c(R366M_clusters,R366P_clusters,R395M_clusters,R395P_clusters)

clusters <- factor(clusters,levels=names(table(clusters)))

combined.proj <- AddMetaData(combined.proj, metadata=clusters, col.name="renamed_clusters")

saveRDS(combined.proj,"all_human_combined.rds")

