# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : scatter plot of external marker genes lists
# Code block : 13 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(ggplot2)

dir.create("result_plots/RNA_marker_UMAP")

marker.scBasal <- c("KRT6A","S100A2","KRT13","KRT17","LY6D","KRT7","KRT5","FAM83A","CD109")
marker.scClassical <- c("LGALS4","CTSE","TFF1","AGR2","TSPAN8","CEACAM6","LYZ","CDH17","TFF2")
marker.IC <- c("VCAM1","MALAT1","IGFBP3","SYNE2","TIMP2","TNFAIP2","NFAT5","SERPINA1","CXCL14")

gene_lists <- list(scBasal=marker.scBasal,
                   scClassical=marker.scClassical,
                   IC=marker.IC)

for(i in c("scBasal","scClassical","IC")){
    print(i)
    plist <- list()
    for(j in 1:9){
        plist[[j]] <- FeaturePlot(R395P_mouse, features = gene_lists[[i]][j],reduction="umap", pt.size=0.1)+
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

