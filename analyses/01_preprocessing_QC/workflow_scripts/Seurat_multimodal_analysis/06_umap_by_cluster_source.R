# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : UMAP by cluster/source
# Code block : 6 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
dir.create("result_plots")

library(ggplot2)

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(proj)
umap$sources <- proj@meta.data$orig.ident

pallete <- c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")

# colored by clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=1) +
scale_color_manual(values=pallete) + theme_bw() + theme(aspect.ratio=1, text = element_text(size = 28), legend.position = "none")

ggsave("clusters_UMAP.pdf",plot=p,path="result_plots")


# colored by cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=1) +
scale_color_manual(values=c("navy","firebrick3")) + theme_bw() +
theme(aspect.ratio=1, text = element_text(size = 28), legend.position = "none")

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")


# colored by clusters, but only show cells from one source
umap_M <- umap[which(umap$sources == "R395M_human"),]
p <- ggplot(umap_M, aes(x=UMAP_1, y=UMAP_2, color=clusters)) +
	geom_point(size=.75) +
	scale_color_manual(values=pallete) +
	xlim(min(umap$UMAP_1), max(umap$UMAP_1)) +
	ylim(min(umap$UMAP_2), max(umap$UMAP_2)) +
	theme(aspect.ratio=1)

ggsave("clusters_UMAP_metastasis.pdf",plot=p,path="result_plots")


umap_P <- umap[which(umap$sources == "R395P_human"),]
p <- ggplot(umap_P, aes(x=UMAP_1, y=UMAP_2, color=clusters)) +
	geom_point(size=.75) +
	scale_color_manual(values=pallete) +
	xlim(min(umap$UMAP_1), max(umap$UMAP_1)) +
	ylim(min(umap$UMAP_2), max(umap$UMAP_2)) +
	theme(aspect.ratio=1)

ggsave("clusters_UMAP_primary.pdf",plot=p,path="result_plots")

