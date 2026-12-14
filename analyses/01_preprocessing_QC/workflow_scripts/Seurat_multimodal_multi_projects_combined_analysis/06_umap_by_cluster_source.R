# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : UMAP by cluster/source
# Code block : 6 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
dir.create("result_plots")

library(ggplot2)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(combined.proj)

#rename orig.ident (remove the initial 'R')
combined.proj@meta.data$orig.ident <- substr(combined.proj@meta.data$orig.ident, 2, 11)

umap$sources <- combined.proj@meta.data$orig.ident

pallete <- c("#61c350", "#a862d9", "#9cb735", "#5969d7", "#c8a83a", "#ce4db4", "#38c481", "#da4279", "#4e8f30", "#8850a3", "#76b978", "#d94b37", "#3abec8", "#e0873b", "#50a1d8", "#a94a34", "#58c1a4", "#a25085", "#3b7e44", "#d78ac9", "#6a7229", "#9997e2", "#a1743a", "#5368aa", "#b5b06d", "#a1465d", "#308266", "#e48484")

#plot clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=pallete) + theme(aspect.ratio=1)

ggsave("clusters_UMAP.pdf",plot=p,path="result_plots")

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")

