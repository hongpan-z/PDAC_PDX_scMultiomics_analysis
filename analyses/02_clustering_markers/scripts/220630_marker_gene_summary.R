# ============================================================
# Source     : scripts/220630_marker_gene_summary.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1H-I - Signature gene summary
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220630_marker_gene_summary_395.R
# Branch overrides: setwd/readRDS -> 395_human_multimodal; cluster <- paste0('cluster_', c(1:9,11:12)); output prefix 395.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
#this script write out several matrix covering marker gene information of each cluster
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_DEG")

#marker gene binary matrix
cluster <- paste0("cluster_",1:8)
marker.li <- list()
marker_collect <- c()

for(c in cluster){
    marker.li[[c]] <- read.table(paste0(c,"_marker_genelist.txt"), header=F)$V1

    marker_collect <- unique(c(marker_collect, marker.li[[c]]))
}

bin.df <- as.data.frame(matrix(0, nrow=length(marker_collect),ncol=(length(cluster)+1)))
rownames(bin.df) <- marker_collect
colnames(bin.df) <- c("gene",cluster)

bin.df$gene <- marker_collect

for(c in cluster){
    for(g in marker.li[[c]]){
        bin.df[g,c] <- 1
    }
}

dir.create("summary_matrix")
write.table(bin.df, "summary_matrix/366clusterMarker_binaryMatrix.txt", row.names=T, sep="\t", quote=F)

#gene expression matrix
library(Seurat)
proj <- readRDS("../multimodal_366_human_combined.rds")

RNA <- GetAssay(proj,"RNA")
norm.exp <- as.matrix(proj[["RNA"]]@data)

norm.exp.use <- norm.exp[marker_collect,]

#contruct cluster-average expression matrix
res.vct <- c()

for(c in levels(Idents(proj))){
    print(c)
    cell.use <- colnames(proj)[which(Idents(proj) == c)]
    avg.exp <- apply(norm.exp.use[,cell.use],1,mean)
    res.vct <- c(res.vct, avg.exp)
}

res.df <- as.data.frame(matrix(res.vct, nrow=length(marker_collect)))
rownames(res.df) <- marker_collect
colnames(res.df) <- paste0("cluster_",levels(Idents(proj)))

write.table(res.df, "summary_matrix/366clusterMarker_expressionMatrix.txt", sep="\t",quote=F)