# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : scatter plot of external marker genes lists
# Code block : 12 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(ggplot2)
library(gridExtra)

combined.proj@active.assay = "RNA"
umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
RNA <- combined.proj$RNA@data

#human genes
Hmarkers.li = list(ductal)
names(Hmarkers.li) <- c('ductal')

#transfer human genes to mouse genes
homo <- read.table("/project/zanglab_project/hz9fq/annotations/homology/human_and_mouse_homology.txt", header=TRUE, sep='\t')

for(liname in names(Hmarkers.li)){
    Hmarkers <- Hmarkers.li[[liname]]
    markers = c()
    for(g in Hmarkers){
        if(g%in%homo$Symbol==FALSE){
            print(paste("skip", g))
            next
        }
        key <- homo$DB.Class.Key[which(homo$Symbol==g)]
        mouse_Symbol <- homo$Symbol[which(homo$DB.Class.Key == key & homo$NCBI.Taxon.ID == "10090")]
        markers <- c(markers, mouse_Symbol)
    }

    #use top 20 markers
    markers <- markers[1:min(length(markers),20)]

    print(markers%in%rownames(combined.proj))
    markers <- markers[which(markers%in%rownames(combined.proj))]

    #get UMAP coordinates
    umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)

    #plot UMAP
    library(ggplot2)
    library(gridExtra)

    p <- list()
    for(g in markers){
                plot.df <- cbind(umap, RNA[g,])
                colnames(plot.df)[3] <- "norm.exp"
		        plot.df <- plot.df[order(plot.df$norm.exp, decreasing = FALSE), ] # reorder by exp
                upper <- quantile(plot.df[,3],0.99)
                lower <- quantile(plot.df[,3],0)
                p[[g]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="norm.exp")) + 
                geom_point(size=0.1) +
                scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
                ggtitle(g) +
                theme(aspect.ratio=1)
    }

    dir.create("result_plots/RNA_marker_UMAP")
    ggsave(
        filename = paste0(liname,"_markers_UMAP.pdf"), 
        plot = marrangeGrob(p, nrow=2, ncol=2),
        path = "result_plots/RNA_marker_UMAP"
    )
}


#mouse genes
#fibroblast
markers = c('Col1a1', 'Col1a2', 'Col5a1', 'Loxl1', 'Lum', 'Fbln1', 'Fbln2', 'Cd34', 'Pdgfra', 'S100a4')
#mural cells
markers = c('Des', 'Mcam', 'Tagln', 'Notch3', 'Pdgfrb', 'Anpep')
#candidate
markers = cand

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,])
            colnames(plot.df)[3] <- "norm.exp"
        	plot.df <- plot.df[order(plot.df$norm.exp, decreasing = FALSE), ] # reorder by exp
            upper <- quantile(plot.df[,3],0.99)
            lower <- quantile(plot.df[,3],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="norm.exp")) + 
            geom_point(size=0.5) +
            scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
            ggtitle(g) +
            theme(aspect.ratio=1)
}

dir.create("result_plots/RNA_marker_UMAP")
ggsave(
    filename = paste0("Dnm1l","_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/RNA_marker_UMAP"
)

