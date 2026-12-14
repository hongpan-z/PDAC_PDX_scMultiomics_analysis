# ============================================================
# Source     : scripts/220914_cluster_pairwise_venn_plot.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2D-I - Pairwise Venn (genes/TFs)
# ============================================================
#366_8 395_4
#366_11 395_5
#366_2 395_8
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_mouse_cells_multimodal_combined")
cluster_pair <- c("366_2","395_8")

library(VennDiagram)
library(grid)
library(gridExtra)

sig1 <- read.table("../366_mouse_multimodal/macrophage_cluster_DEG/cluster_2_marker_genelist.txt")$V1
sig2 <- read.table("../395_mouse_multimodal/macrophage_cluster_DEG/cluster_8_marker_genelist.txt")$V1

pdf("result_plots/clusters_venn_kupffer_macro.pdf")
grid <- venn.diagram(
    x = list(sig1, sig2),
    category.names = c("",""),
    output=F,
    filename=NULL,
    cex=2,
)

grid.draw(grid)
dev.off()

#write out intersection of highlighted clusters
core_int<- intersect(sig1, sig2)

dir.create("gene_list")
write.table(core_int, "gene_list/kupffer_macro_common_signature.txt", row.names=F, col.names=F, sep="\t", quote=F)

