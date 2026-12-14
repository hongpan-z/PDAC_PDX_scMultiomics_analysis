# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : UMAP with identified cells colored
# Code block : 7 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#read in celltype tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_celltype_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_celltype_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap$celltype <- ct.vct

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$celltype))){
    sub_umap <- umap[which(umap$celltype==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "celltype")
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

#adjust coordinate
center_coord[2,1] <- center_coord[2,1]-1
center_coord[2,2] <- center_coord[2,2]-1
center_coord[7,1] <- center_coord[7,1]+1
center_coord[7,2] <- center_coord[7,2]+1

#change colored region based on selected cell type
table(umap$celltype)
ct="mesenchymal"
umap$sources2 <- umap$sources
umap$sources2[which(umap$celltype!=ct)] <- "other"

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources2)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")) + labs(title=ct) +
theme(aspect.ratio=1, legend.title = element_blank()) +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=celltype), color="black", size=3)

ggsave(paste0("single_celltype_colored_UMAP_",ct,".pdf"),plot=p,path="result_plots")

