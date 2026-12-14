# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : scatter plot of top marker genes expression
# Code block : 12 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#use patchwork to assemble plots
#use ggplot2 functions to adjust plot parameters
library(patchwork)

for(i in labels){
    print(i)
    plist <- list()
    for(j in 1:9){
        plist[[j]] <- FeaturePlot(R395P_mouse, features = Marker[[i]][j],reduction="ref.umap", pt.size=0.1)+
        theme(aspect.ratio=1,
              plot.title=element_text(size=10),
              axis.text=element_text(size=8),
              axis.title=element_blank(),
              legend.title=element_text(size=10),
              legend.text=element_text(size=8),
              legend.key.width=unit(10,"pt"))+
        labs(colour = "RNA.norm")
    }
    
    pdf(paste0("result_plots/RNA_marker_UMAP/RNA_marker_UMAP_",i,".pdf"))
    print(patchwork::wrap_plots(plist, ncol=3, byrow=TRUE, guides="keep", tag_level="keep"))
    dev.off()    
}

