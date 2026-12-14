# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Classify macrophages
# Code block : 10 of 12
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

#order the old_clusters by cluster ID
cluster_ID <- names(table(ct.vct))
tmp.df <- as.data.frame(matrix(
    unlist(strsplit(cluster_ID,'_')), byrow=T, ncol=2
))
tmp.df$V3 <- cluster_ID
tmp.df$V1 <- as.numeric(tmp.df$V1)
tmp.df$V2 <- as.numeric(tmp.df$V2)
tmp.df<- tmp.df[order(tmp.df$V1,tmp.df$V2),]
ct.vct <- factor(ct.vct, levels=tmp.df$V3)

umap$old_clusters <- ct.vct

umap <- umap[which(umap$old_clusters %in% c('366_2','366_8','366_10','366_11','395_4','395_5','395_8')),]

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$old_clusters))){
    sub_umap <- umap[which(umap$old_clusters==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "old_clusters")
rownames(center_coord) <- center_coord$old_clusters
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=old_clusters)) + geom_point(size=0.5, alpha=0.5) +
scale_color_manual(values=c("#64ac48","#a361c7","#a8943f","#6587cd","#cb6242","#4aac8d","#c75a87")) + 
xlim(-8,1) + ylim(0,9) +
theme(aspect.ratio=1, legend.title = element_blank(), legend.position="bottom") +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=old_clusters), color="black", size=3)

ggsave(paste0("single_cluster_colored_UMAP_Macrophage.pdf"),plot=p,path="result_plots")

#plot sample sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(-8,1) + ylim(0,9) + scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1, legend.position="bottom")

ggsave("macrophage_cell_sources_UMAP.pdf",plot=p,path="result_plots")

#plot tissue sources
umap$sources <- substr(umap$sources,4,4)
umap$sources <- factor(umap$sources, levels=c("P","M"))
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(-8,1) + ylim(0,9) + scale_color_manual(values=c("firebrick3","navy" )) + 
theme(aspect.ratio=1, legend.position="bottom")

ggsave("macrophage_tissue_sources_UMAP.pdf",plot=p,path="result_plots")


#external marker list
markers = 
c('Itgam','Itgax','Fcgr1','Clec4f','Cx3cr1','Adgre1','Ly6c1','Ly6g','H2-Oa','H2-K1','Timd4')
#MHCII
markers = c("H2-DMa", "H2-DMb2", "H2-Oa", "H2-Ob", "H2-Ab1", "H2-Aa", "H2-Eb1")

title = "Resident_Liver_Macro"

combined.proj@active.assay = "RNA"
RNA <- combined.proj$RNA@data

library(ggplot2)
library(gridExtra)

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,rownames(umap)])
            colnames(plot.df)[5] <- "norm.exp"
            upper <- quantile(plot.df[,"norm.exp"],0.99)
            lower <- quantile(plot.df[,"norm.exp"],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="UMAP_1", y="UMAP_2", color="norm.exp")) + 
            geom_point(size=0.5) +
            scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) + xlim(-8,1) + ylim(0,9) +
            ggtitle(g) +
            theme(aspect.ratio=1)
}

ggsave(
    filename = paste0(title,"_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, layout_matrix = matrix(1:4,  nrow = 2, ncol=2, byrow=TRUE)),
    path = "result_plots/macrophages"
)


p <- list()

for(g in markers){
    exp.df <- data.frame(norm.exp=RNA[g,rownames(umap)])
    exp.df$clusters <- umap$old_clusters
    exp.df$norm.exp <- as.numeric(exp.df$norm.exp)
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#64ac48","#a361c7","#a8943f","#6587cd","#cb6242","#4aac8d","#c75a87")) +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(title,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/macrophages"
)

