# ============================================================
# Source     : scripts/220414_2genelists_overlap.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2D - Gene overlap/Venn
# ============================================================
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_multimodal_combined")

vipclusters <- c("366_7","395_7")

sample1 <- strsplit(vipclusters[1],"_")[[1]][1]
cluster1 <- strsplit(vipclusters[1],"_")[[1]][2]
sample2 <- strsplit(vipclusters[2],"_")[[1]][1]
cluster2 <- strsplit(vipclusters[2],"_")[[1]][2]

glist1 <- read.table(paste0("../",sample1,"_human_multimodal/cluster_DEG/cluster_",cluster1,"_marker_genelist.txt"),header=F)$V1
glist2 <- read.table(paste0("../",sample2,"_human_multimodal/cluster_DEG/cluster_",cluster2,"_marker_genelist.txt"),header=F)$V1

commonlist <- intersect(glist1,glist2)

write.table(commonlist, paste0("gene_list/",vipclusters[1],"_",vipclusters[2],"_common_signature.txt"), row.names=F, col.names=F, quote=F, sep="\t")

library(VennDiagram)
library(grid)

pdf(paste0("result_plots/",vipclusters[1],"_",vipclusters[2],"_clusters_venn.pdf"))
grid <- venn.diagram(
    x = list(glist1, glist2),
    cat.pos = 180,
    cex = 2,
    cat.cex = 2,
    category.names = vipclusters,
    output=F,
    filename=NULL
)
grid.draw(grid)
dev.off()

