# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Classify mesenchymal cells
# Code block : 9 of 12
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

umap <- umap[which(umap$old_clusters %in% c('366_6','366_12','366_16','366_21','366_22','395_2','395_3','395_11','395_12')),]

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

#adjust coordinate
center_coord["366_21",1] <- center_coord["366_21",1]+.5
center_coord["366_21",2] <- center_coord["366_21",2]+.5
center_coord["395_12",1] <- center_coord["395_12",1]-.5
center_coord["395_12",2] <- center_coord["395_12",2]-.5

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=old_clusters)) + geom_point(size=0.5, alpha=0.5) +
scale_color_manual(values=c("#5cb851","#b85ebc","#a4a63f","#7277cb","#c0833f","#4db0cf","#cd5444","#589762","#c75980")) + xlim(2,10) + ylim(9,17) +
theme(aspect.ratio=1, legend.title = element_blank(), legend.position="bottom") +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=old_clusters), color="black", size=3)

ggsave(paste0("single_cluster_colored_UMAP_Mesenchymal.pdf"),plot=p,path="result_plots/mesenchymals")

#plot sample sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(2,10) + ylim(9,17) + scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1, legend.position="bottom") + theme_bw()

ggsave("Mesenchymal_cell_sources_UMAP.pdf",plot=p,path="result_plots/mesenchymals")

#plot tissue sources
umap$sources <- substr(umap$sources,4,4)
umap$sources <- factor(umap$sources, levels=c("P","M"))
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=1, alpha=0.5) + xlim(2,10) + ylim(9,17) + scale_color_manual(values=c("firebrick3","navy" )) +
theme_bw() + theme(aspect.ratio=1, legend.position="bottom", text = element_text(size = 20))

ggsave("Mesenchymal_tissue_sources_UMAP.pdf",plot=p,path="result_plots/mesenchymals")

#external marker list
markers <- c("Il6", "Cxcl12", "Dpt", "Ndufa4l2", "Acta2", "Myl9", "Cd74", "H2-Ab1", "Slpi")
markers <- c("Vegfa", "Tgfb1", "Fap", "C5ar2", "Mme","Ccl2","Hgf","Rgs5","Pdgfra","Cxcl12","Il6","Cxcl14","Cxcl1","Cxcl2")
markers <- c("Fgf5", "Hgf", "Rgs5", "Gdf15")
markers <- c("Pou5f1", "Nes", "Prom1", "Pdgfrb", "Fcna", "Angptl6", "Colec11", "Tmem56", "Plvap")
#SSL
markers <- c("Pi16", "Dpp4", "Dpt", "Cd34", "Ly6a", "Ly6c1", "Bmp1", "Bmp3", "Wnt2")
#MR
markers <- c("Mgp", "Gas6", "Postn", "Fosb", "Lrrc15", "Spp1", "Thbs2", "Atl1", "Col6a1", "Cdh11")
#IM
markers <- c("Il1r1", "Myd88", "Il6st", "Cxcl1", "Ifngr1", "B2m", "Cd74", "H2-D1", "H2-K1", "Cxcl12")

title = "MR"

combined.proj@active.assay = "RNA"
RNA <- combined.proj$RNA@data

library(ggplot2)
library(gridExtra)
library(viridis)

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,rownames(umap)])
            colnames(plot.df)[5] <- "norm.exp"
            upper <- quantile(plot.df[,"norm.exp"],0.99)
            lower <- quantile(plot.df[,"norm.exp"],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="UMAP_1", y="UMAP_2", color="norm.exp")) + 
            geom_point(size=1, alpha=0.75) +
    		scale_color_viridis(limit = c(lower,upper), oob=scales::squish) +
            # scale_colour_gradient2(low="navy", mid = "grey", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
    		xlim(2,10) + ylim(9,17) +
            ggtitle(g) +
    		theme_bw() +
            theme(aspect.ratio=1, text = element_text(size = 20))
}

ggsave(
    filename = paste0(title,"_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, layout_matrix = matrix(1:4,  nrow = 1, ncol=1, byrow=TRUE)),
    path = "result_plots/mesenchymals"
)

p <- list()

for(g in markers){
    exp.df <- data.frame(norm.exp=RNA[g,rownames(umap)])
    exp.df$clusters <- umap$old_clusters
    exp.df$norm.exp <- as.numeric(exp.df$norm.exp)
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#5cb851","#b85ebc","#a4a63f","#7277cb","#c0833f","#4db0cf","#cd5444","#589762","#c75980")) +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(title,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/mesenchymals"
)

