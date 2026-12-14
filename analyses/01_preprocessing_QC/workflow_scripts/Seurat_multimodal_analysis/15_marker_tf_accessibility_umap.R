# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Marker TF accessibility UMAP
# Code block : 15 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
library(Seurat)
library(Signac)
library(ggplot2)
library(gridExtra)

filename = "hypoxia_TF_human_366"
proj <- readRDS("multimodal_366_human_combined.rds")

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

#extract chromvar matrix
chromvar <- proj$chromvar@data

#convert motif ID to motif name
motif.name <- ConvertMotifID(proj, id = rownames(chromvar))

#note that rownames are motif names, not tf symbols
rownames(chromvar) <- motif.name

#plot marker gene expression
#cluster marker TF
markers = c("HNF","FOS","JUN","BATF","FOX","POU5F","TP63")
#CSC TF
markers = c("SOX2", "POU5F1", "STAT", "TP63", "KLF4", "MYC", "TWIST")
#EMT TF
markers = c("SMAD", "TWIST", "ZEB", "SNAI")
#hypoxia
markers = c("HIF1A", "ARNT")

#get corresponding motif names of a given TF symbol
retrieveNames <- function(symbol,name_list){
    names <- c()
    for(i in name_list){
        if(grepl(symbol, i)){
            names <- c(names, i)
        }
    }
    return(names)
}

#get UMAP coordinates
umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

#plot UMAP
library(ggplot2)
library(gridExtra)

motifs_matched <- c()
for(g in markers){
   	motifs_matched <- c(motifs_matched, retrieveNames(g, rownames(chromvar)))
}
motifs_matched <- unique(motifs_matched)

p <- list()
for(N in motifs_matched){
    plot.df <- cbind(umap, chromvar[N,])
    colnames(plot.df)[3] <- "deviation"
    upper <- quantile(plot.df[,3],1)
    lower <- quantile(plot.df[,3],0)
    p[[N]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="deviation")) + 
    		  geom_point(size=0.5) +
    		  scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
    		  ggtitle(N) +
    		  theme(aspect.ratio=1)
}

dir.create("result_plots/TF_ChromVAR_UMAP")
ggsave(
    #"EMT-TF_UMAP.pdf"
    #"Cluster_markerTF_UMAP.pdf"
    filename = paste0(filename, ".pdf"), 
    plot = marrangeGrob(p, nrow=2, ncol=2),
    path = "result_plots/TF_ChromVAR_UMAP"
)

