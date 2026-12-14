# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Visualize in a 2d umap
# Code block : 11 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
# run step 8 and replace "IterativeLSI" here with "Harmony" if batch effect correction is neccessary!
proj <- addUMAP(ArchRProj = proj, reducedDims = "IterativeLSI", force = TRUE)

#color by sample
p1 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = "Sample", embedding = "UMAP")

#color by cluster
p2 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = "seurat_renamed_clusters", embedding = "UMAP")

pdf("umap.pdf")
ggAlignPlots(p1, p2, type = "h")
dev.off()

## ggplot
library(ggplot2)

umap <- getEmbedding(ArchRProj = proj, embedding = "UMAP", returnDF = TRUE)
colnames(umap) <- c("UMAP_1", "UMAP_2")
umap$cluster <- as.factor(Cdata$seurat_renamed_clusters)
umap$sources <- Cdata$Sample

pallete <- c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")

# colored by clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=cluster)) + geom_point(size=.75) +
scale_color_manual(values=pallete) + theme_bw() + theme(aspect.ratio=1)

dir.create("366_human_combined_ATAC/result_plots")
ggsave("clusters_UMAP.pdf",plot=p,path="366_human_combined_ATAC/result_plots")

# colored by cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("navy","firebrick3")) + theme_bw() +
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="366_human_combined_ATAC/result_plots")

