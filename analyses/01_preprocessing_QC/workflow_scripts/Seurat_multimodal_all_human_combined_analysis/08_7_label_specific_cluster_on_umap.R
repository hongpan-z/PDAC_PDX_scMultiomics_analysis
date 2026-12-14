# ============================================================
# Source doc : workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md
# Section    : 7. label specific cluster on UMAP
# Code block : 8 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(ggplot2)

proj <- readRDS("all_human_combined.rds")

umap <- as.data.frame(proj@reductions$umap@cell.embeddings)
highlight.vct <- as.vector(proj@meta.data$renamed_clusters)

#vipclusters <- c("395M_5","395P_6","366M_7","366P_4")
vipclusters <- c("395P_4","366M_4","366P_3")


highlight.vct[which(!highlight.vct %in% vipclusters)] <- "other"
highlight.vct[which(highlight.vct %in% vipclusters)] <- "highlights"

umap$label <- factor(highlight.vct, levels=c("highlights","other"))

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=label)) + geom_point(size=0.5) +
scale_color_manual(values=c("blue","grey")) + 
theme(aspect.ratio=1)

ggsave("highlighted_clusters_UMAP2.pdf",plot=p,path="result_plots")

