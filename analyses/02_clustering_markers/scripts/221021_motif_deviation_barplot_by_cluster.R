# ============================================================
# Source     : scripts/221021_motif_deviation_barplot_by_cluster.R
# Analysis   : 02_clustering_markers
# Manuscript : Supp Fig 1 - Motif deviation barplots
# ============================================================
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")

proj <- readRDS("multimodal_366_human_combined.rds")

#convert motif name to gene name
chromvar.df <- as.data.frame(as.matrix(proj@assays$chromvar@data))

#convert motif ID to motif name
rownames(chromvar.df) <- ConvertMotifID(proj, id = rownames(chromvar.df))

#plot
library(ggplot2)

for(plot_motif in c("HNF4A", "HNF4A(var.2)", "HNF4G", "HNF1A", "HNF1B")){
    plot.df = data.frame(dev=t(chromvar.df[plot_motif,]), proj[[]]$renamed_clusters)
    colnames(plot.df) <- c("deviation_score", "cluster")

    plot.df$cluster <- factor(plot.df$cluster, levels=c(2,5,7,8,3,9,4,6,1))

    p <- ggplot(data=plot.df, aes(x=cluster, y=deviation_score)) +
        geom_boxplot(width=0.3, outlier.alpha = 0.5) +
        ggtitle(plot_motif) +
        theme_light() +
        theme(aspect.ratio=1/4,)

    dir.create("result_plots/TF_ChromVAR_box")
    ggsave(
        filename = paste0(plot_motif,"_ChromVAR_box.pdf"), 
        plot = p,
        path = "result_plots/TF_ChromVAR_box"
    )
}

