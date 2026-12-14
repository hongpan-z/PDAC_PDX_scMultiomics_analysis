# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : scatter plot of external marker genes lists
# Code block : 9 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
filename = "DNM1L_366_human"

proj@active.assay = "RNA"

RNA <- proj$RNA@data
#get UMAP coordinates
umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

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
            geom_point(size=0.5) +
            scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
            ggtitle(g) +
            theme(aspect.ratio=1)
}

dir.create("result_plots/RNA_marker_UMAP")
ggsave(
    filename = paste0(filename,"_UMAP.pdf"), 
    plot = marrangeGrob(p, nrow=2, ncol=2),
    path = "result_plots/RNA_marker_UMAP"
)

