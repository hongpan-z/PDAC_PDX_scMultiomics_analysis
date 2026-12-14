# ============================================================
# Source     : scripts/220630_marker_motif_summary.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1J-K, Supp Fig 1 - Marker TF summary
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220630_marker_motif_summary_395.R
# Branch overrides: setwd/readRDS -> 395_human_multimodal; cluster <- paste0('cluster_', 1:12); output prefix 395.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
#this script write out several matrix covering marker motif(TF) information of each cluster
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_marker_TF")

#deviation matrix
library(Seurat)
proj <- readRDS("../multimodal_366_human_combined.rds")

cell.dev.mtx <- proj[["chromvar"]]@data

#contruct cluster-average deviation matrix
res.vct <- c()

for(c in levels(Idents(proj))){
    print(c)
    cell.use <- colnames(proj)[which(Idents(proj) == c)]
    avg.dev <- apply(cell.dev.mtx[,cell.use],1,mean)
    res.vct <- c(res.vct, avg.dev)
}

res.df <- as.data.frame(matrix(res.vct, nrow=nrow(cell.dev.mtx)))
rownames(res.df) <- rownames(cell.dev.mtx)
colnames(res.df) <- paste0("cluster_",levels(Idents(proj)))

rownames(res.df) <- ConvertMotifID(proj, id = rownames(res.df))

dir.create("summary_matrix")

write.table(res.df, "summary_matrix/366clusterMarkerTF_deviationMatrix.txt", row.names=T, sep="\t", quote=F)


#marker TF motif binary matrix
bin.df <- as.data.frame(matrix(0,nrow=nrow(res.df),ncol=(ncol(res.df))+1))
colnames(bin.df) <- c("name", colnames(res.df))
rownames(bin.df) <- rownames(res.df)
bin.df$name <-  rownames(res.df)

cluster <- paste0("cluster_",1:9)
marker.li <- list()

for(c in cluster){
    marker.li[[c]] <- read.table(paste0(c,"_marker_TF.txt"), header=T)
    for( motif in marker.li[[c]]$motif.name ){
        bin.df[motif,c] <- 1
    }
}

write.table(bin.df, "summary_matrix/366clusterMarkerTF_binaryMatrix.txt", row.names=F, sep="\t", quote=F)
