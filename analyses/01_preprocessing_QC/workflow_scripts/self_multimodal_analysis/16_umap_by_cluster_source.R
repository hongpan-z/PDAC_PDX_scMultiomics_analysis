# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : UMAP by cluster/source
# Code block : 16 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
dir.create("result_plots")

library(ggplot2)

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(proj)
umap$sources <- proj@meta.data$orig.ident

pallete <- c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")

# colored by clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=.75) +
scale_color_manual(values=pallete) + theme(aspect.ratio=1)

ggsave("clusters_UMAP.pdf",plot=p,path="result_plots")


# colored by cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("navy","firebrick3")) + 
theme(aspect.ratio=1)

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

