# ============================================================
# Source     : scripts/trajectory_analysis/230510_tradeSeq_lineage.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3B/G, Supp Fig 5 - tradeSeq lineage association
# ------------------------------------------------------------
# Collapsed branch: scripts/trajectory_analysis/branches/230510_tradeSeq_lineage_395.R
# Branch overrides: setwd/proj -> 395_human; sce_file='sce_startCluster1.rds'; 12-color palette; lineage 2/Lineage2; sub_dir dynamic_genes_association_startCluster1; K <- 7.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(Seurat)
library(slingshot)
library(mclust)
library(ggplot2)
library(gridExtra)
library(RColorBrewer)
library(magrittr)
library(tradeSeq) # Identifying temporally dynamic genes
library(pheatmap)
library(viridis)
set.seed(2023)

setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human")
proj <- readRDS("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")
sce_file <- "sce_startCluster2.rds"
# colors for seurat clusters
pallete <- c("#7ea342", "#c35abc", "#4aab83", "#cf416d", "#678ecd", "#c18c40", "#7a65cb", "#ca5b3f", "#bf7096")
names(pallete) <- 1:9

# get count matrix
counts <- proj@assays$RNA@counts
meta_df <- proj@meta.data

# get slingshot result
sce <- readRDS(sce_file)
pto <- sce$slingshot

# use highly variable genes found by seurat
# https://github.com/statOmics/tradeSeq/issues/64
DefaultAssay(proj) <- "RNA" # use log normalized RNA
# proj <- FindVariableFeatures(proj, selection.method = "vst", nfeatures = 2000)
variable_genes <- VariableFeatures(proj)
# saveRDS(proj, "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")

# fit negative binomial GAM
evaluateK(counts = counts[variable_genes, ], sds = pto, nGenes = 100) # evaluate number of knots

sce <- fitGAM(sce, genes = variable_genes, nknots = 8)
saveRDS(sce, sce_file)

sce <- readRDS(sce_file)

# # associaton test for lineage dynamic expression
# LineageTestRes <- associationTest(sce, lineages = TRUE)

# write.table(LineageTestRes, "lineage_association_test.txt", row.names = T, col.names = T, quote = F, sep = "\t")

# LineageTestRes <- read.table("lineage_association_test.txt", header = TRUE)
# pseudotime.df <- as.data.frame(pto@assays@data$pseudotime)
# oStart <- order(LineageTestRes$waldStat, decreasing = TRUE)
# sigGeneStart <- names(sce)[oStart[11]]
# plotSmoothers(sce, counts, gene = sigGeneStart)

# # set intereseted lineage
# lineage_name <- "4"
# Lineage_name <- "Lineage4"
# sub_dir <- "dynamic_genes_association_startCluster2"

# pseudotime_subset <- pseudotime.df[!is.na(pseudotime.df[, Lineage_name]), ]
# lineage_cells <- row.names(pseudotime_subset) # get cells involved in the given lineage
# lineage_dGenes <- rownames(LineageTestRes)[which(LineageTestRes[, paste0("pvalue_", lineage_name)] < 0.05)] # get lineage dynamic genes

# # get expression submatrix
# col_anno <- meta_df[lineage_cells, "renamed_clusters", drop = FALSE]
# colnames(col_anno)[1] <- "cell_cluster"
# col_anno <- col_anno[order(pseudotime_subset[, Lineage_name]), , drop = FALSE] # order cells by pseudotime
# submtx <- proj@assays$RNA@data[lineage_dGenes, row.names(col_anno)] # reorder cells
# submtx <- as.matrix(submtx)

# # startVSEnd test
# LineageTestRes <- startVsEndTest(sce, lineages = TRUE)

# write.table(LineageTestRes, "lineage_StartVsEnd_test.txt", row.names = T, col.names = T, quote = F, sep = "\t")

LineageTestRes <- read.table("lineage_association_test.txt", header = T)

pseudotime.df <- as.data.frame(pto@assays@data$pseudotime)

# set intereseted lineage
lineage_name <- "1"
Lineage_name <- "Lineage1"
sub_dir <- "dynamic_genes_association_startCluster2"

pseudotime_subset <- pseudotime.df[!is.na(pseudotime.df[, Lineage_name]), ]
lineage_cells <- row.names(pseudotime_subset) # get cells involved in the given lineage
lineage_dGenes <- rownames(LineageTestRes)[which(LineageTestRes[, paste0("pvalue_", lineage_name)] < 0.05)] # get lineage dynamic genes

# get expression submatrix
col_anno <- meta_df[lineage_cells, "renamed_clusters", drop = FALSE]
colnames(col_anno)[1] <- "cell_cluster"
col_anno <- col_anno[order(pseudotime_subset[, Lineage_name]), , drop = FALSE] # order cells by pseudotime
submtx <- proj@assays$RNA@data[lineage_dGenes, row.names(col_anno)] # reorder cells
submtx <- as.matrix(submtx)

set.seed(2023)

# group cells into M bins along pseudotime
M <- 50
binsize <- ncol(submtx) %/% M
n <- 1
avg_exp <- c()
while (n <= M) {
    start <- binsize * (n - 1) + 1
    if (n != M) {
        end <- binsize * n
    } else {
        end <- ncol(submtx)
    }
    avg_exp <- c(avg_exp, apply(submtx[, start:end], 1, mean))
    n <- n + 1
}
clustermtx <- matrix(avg_exp, ncol = M, byrow = FALSE)
rownames(clustermtx) <- rownames(submtx)

# indices to determine cluster number
# factoextra::fviz_nbclust(submtx, kmeans, method = "silhouette")+ theme_classic()
# factoextra::fviz_nbclust(submtx, kmeans, method = "gap_stat")+ theme_classic()

# clusternum <- NbClust::NbClust(submtx, distance="euclidean", method="kmeans", min.nc = 2, max.nc = 10)

# selected <- c( "kl", "ch", "hartigan",  "cindex", "db", "silhouette", "duda", "pseudot2", "beale", "ratkowsky", "ball", "ptbiserial", "gap", "frey", "mcclain", "gamma", "gplus", "tau", "dunn", "hubert", "sdindex", "dindex", "sdbw")
# results = list()
# for (i in 1:length(selected)) {
#     results[[i]] <- try(NbClust::NbClust(clustermtx, min.nc=2, max.nc=10, method="kmeans", index=selected[i]))
#     print(results[[i]]$Best.nc)
# }

# sdbw_res <- NbClust::NbClust(clustermtx, min.nc=2, max.nc=10, method="kmeans", index="sdbw")
# sdbw_res$Best.nc

K <- 6
set.seed(2023)

pam_res <- cluster::pam(clustermtx, k = K)
table(pam_res$clustering)
medoids <- rownames(clustermtx)[pam_res$id.med]

# kmeans_res <- kmeans(submtx, centers = K, nstart = 25, algorithm = "Hartigan-Wong")
# table(kmeans_res$cluster)

row_anno <- data.frame(gene_cluster = pam_res$clustering, row.names = names(pam_res$clustering))
row_anno$gene_cluster <- factor(row_anno$gene_cluster, levels = 1:K)
row_anno <- row_anno[order(row_anno$gene_cluster), , drop = FALSE]

submtx <- submtx[row.names(row_anno), ] # reorder genes

gene_cluster_pallete <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
gene_cluster_pallete <- gene_cluster_pallete[1:K]
names(gene_cluster_pallete) <- 1:K

ann_colors <- list(
    cell_cluster = pallete,
    gene_cluster = gene_cluster_pallete
)

row_gap <- cumsum(table(row_anno$gene_cluster))
row_gap <- row_gap[-length(row_gap)]

upper <- quantile(submtx, 0.99)
lower <- quantile(submtx, 0.01)

pdf(paste0("plots/", sub_dir, "/", Lineage_name, "_kmedoids_clustering_heatmap.pdf"))
pheatmap(submtx,
    color = viridis(101),
    breaks = seq(lower, upper, length.out = 101),
    cluster_cols = FALSE, cluster_rows = FALSE,
    show_rownames = FALSE, show_colnames = FALSE,
    annotation_col = col_anno,
    annotation_row = row_anno,
    annotation_colors = ann_colors,
    annotation_names_row = FALSE, annotation_names_col = FALSE,
    gaps_row = row_gap
)
dev.off()

out.df <- LineageTestRes[rownames(row_anno), c(paste0("waldStat_", lineage_name), paste0("pvalue_", lineage_name))]
out.df$gene_cluster <- row_anno$gene_cluster

write.table(out.df, paste0("tables/", sub_dir, "/", Lineage_name, "_kmedoids_clustering_table.txt"), sep = "\t", quote = F)

medoids.df <- out.df[medoids, ]
write.table(medoids.df, paste0("tables/", sub_dir, "/", Lineage_name, "_kmedoids_medoids.txt"), sep = "\t", quote = F)

# a global clustering method used by tradeSeq
# library(clusterExperiment)
# nPointsClus <- 20
# clusPat <- clusterExpressionPatterns(sce, nPoints = nPointsClus,
#                                      genes = lineage_dGenes)

# clusterLabels <- primaryCluster(clusPat$rsec)

# cUniq <- unique(clusterLabels)
# cUniq <- cUniq[!cUniq == -1] # remove unclustered genes

# for (xx in cUniq) {
#   cId <- which(clusterLabels == xx)
#   p <- ggplot(data = data.frame(x = 1:nPointsClus,
#                                 y = rep(range(clusPat$yhatScaled[cId, ]),
#                                         nPointsClus / 2)),
#               aes(x = x, y = y)) +
#     geom_point(alpha = 0) +
#     labs(title = paste0("Cluster ", xx),  x = "Pseudotime", y = "Normalized expression") +
#     theme_classic() +
#     theme(plot.title = element_text(hjust = 0.5))
#   for (ii in 1:length(cId)) {
#     geneId <- rownames(clusPat$yhatScaled)[cId[ii]]
#     p <- p +
#       geom_line(data = data.frame(x = rep(1:nPointsClus, 4),
#                                   y = clusPat$yhatScaled[geneId, ],
#                                   lineage = rep(0:3, each = nPointsClus)),
#                 aes(col = as.character(lineage), group = lineage), lwd = 1.5)
#   }
#   p <- p + guides(color = FALSE)
#   print(p)
# }
