# ============================================================
# Source doc : workflow/Seurat_RNA_multi_projects_combined_analysis.md
# Section    : 3. UMAP with sources labeled
# Code block : 3 of 7
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(ggplot2)

umap <- as.data.frame(combined.proj@reductions$umap@cell.embeddings)
umap$clusters <- Idents(combined.proj)
umap$sources <- combined.proj@meta.data$orig.ident

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("#9671c3","#69a75f","#cc5366","#be883d")) + 
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")

