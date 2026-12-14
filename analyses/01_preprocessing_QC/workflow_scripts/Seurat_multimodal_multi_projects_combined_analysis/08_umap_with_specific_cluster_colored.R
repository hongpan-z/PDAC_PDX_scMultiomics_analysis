# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : UMAP with specific cluster colored
# Code block : 8 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#read in cluster tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_cluster_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_cluster_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$sources <- combined.proj@meta.data$orig.ident
umap$old_clusters <- ct.vct

#change colored region based on selected cluster
cluster="395_13"
umap$sources2 <- umap$old_clusters
umap$sources2[which(umap$old_clusters!=cluster)] <- "other"

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources2)) + geom_point(size=0.2, alpha=1) +
scale_color_manual(values=c("red", "white")) + labs(title=cluster) +
theme(aspect.ratio=1, legend.title = element_blank())

ggsave(paste0("single_cluster_colored_UMAP_",cluster,".pdf"),plot=p,path="result_plots")

