# ============================================================
# Source     : scripts/trajectory_analysis/230824_tradeSeq_lineage_with_ChromVAR.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Supp Fig 6 - tradeSeq + chromVAR
# ------------------------------------------------------------
# Collapsed branch: scripts/trajectory_analysis/branches/230824_tradeSeq_lineage_with_ChromVAR_395.R
# Branch overrides: setwd/proj -> 395_human; sce_file='sce_startCluster1.rds'; out_file='sce_chromvar_startCluster1.rds'; 12-color palette.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(Seurat)
library(Signac)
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

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human")
proj <- readRDS("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")
sce_file <- "sce_startCluster2.rds"
out_file <- "sce_chromvar_startCluster2.rds"
# colors for seurat clusters
pallete <- c("#7ea342", "#c35abc", "#4aab83", "#cf416d", "#678ecd", "#c18c40", "#7a65cb", "#ca5b3f", "#bf7096")
names(pallete) <- 1:9

# get chromvar matrix
chromvar <- proj@assays$chromvar@data
rownames(chromvar) <- ConvertMotifID(object = proj[["ATAC"]], id = rownames(chromvar))
rescaled_chromvar <- apply(chromvar, 1, function(x) {
    tmp <- (x - min(x)) / (max(x) - min(x))
    return(tmp)
}) # rescale the motif activity to [0,1]
rescaled_chromvar <- t(rescaled_chromvar)

meta_df <- proj@meta.data

# get slingshot result
sce <- readRDS(sce_file)
pto <- sce$slingshot

# fit negative binomial GAM
evaluateK(counts = rescaled_chromvar, sds = pto, nGenes = 100, k = 10:15) # evaluate number of knots

pseudotime_mtx <- slingPseudotime(SlingshotDataSet(sce), na = FALSE)
cellweights_mtx <- slingCurveWeights(sce)

sce_chromvar <- fitGAM(rescaled_chromvar,
    pseudotime = pseudotime_mtx,
    cellWeights = cellweights_mtx
)

saveRDS(sce_chromvar, out_file)

# # associaton test for lineage dynamic expression
# LineageTestRes <- associationTest(sce_chromvar, lineages = TRUE)

# write.table(LineageTestRes, "lineage_chromvar_association_test.txt", row.names = T, col.names = T, quote = F, sep = "\t")

LineageTestRes <- read.table("lineage_chromvar_association_test.txt", header = TRUE)
pseudotime.df <- as.data.frame(pto@assays@data$pseudotime)

# set intereseted lineage
lineage_name <- "4"
Lineage_name <- "Lineage4"
sub_dir <- "dynamic_motifs_association_startCluster2"

pseudotime_subset <- pseudotime.df[!is.na(pseudotime.df[, Lineage_name]), ]
lineage_cells <- row.names(pseudotime_subset) # get cells involved in the given lineage
lineage_dGenes <- rownames(LineageTestRes)[which(LineageTestRes[, paste0("pvalue_", lineage_name)] < 0.1)] # get lineage dynamic genes
lineage_dGenes

# # startVSEnd test
# LineageTestRes <- startVsEndTest(sce_chromvar, lineages = TRUE)

# write.table(LineageTestRes, "lineage_chromvar_StartVsEnd_test.txt", row.names = T, col.names = T, quote = F, sep = "\t")

LineageTestRes <- read.table("lineage_chromvar_StartVsEnd_test.txt", header = T)

pseudotime.df <- as.data.frame(pto@assays@data$pseudotime)

# set intereseted lineage
lineage_name <- "lineage4"
Lineage_name <- "Lineage4"
sub_dir <- "dynamic_genes_startVsEnd_startCluster2"

pseudotime_subset <- pseudotime.df[!is.na(pseudotime.df[, Lineage_name]), ]
lineage_cells <- row.names(pseudotime_subset) # get cells involved in the given lineage
lineage_dGenes <- rownames(LineageTestRes)[which(LineageTestRes[, paste0("pvalue_", lineage_name)] < 0.1)] # get lineage dynamic genes

lineage_dGenes

# plot selected motifs
motif <- "FOXB1"
plot_df <- data.frame(rescaled_chromvar = rescaled_chromvar[motif, lineage_cells], pseudotime = pseudotime_subset[, Lineage_name])
plot_df$cluster <- proj@meta.data[rownames(plot_df), "renamed_clusters"]
pvalue <- LineageTestRes[motif, paste0("pvalue_", lineage_name)]

p1 <- ggplot(plot_df, aes(x = pseudotime, y = rescaled_chromvar, color = cluster)) +
    geom_point(alpha = 0.6) +
    scale_color_manual(values = pallete) +
    geom_smooth(method = "loess", formula = y ~ x, col = "firebrick2") +
    ggtitle(paste0(Lineage_name, ": ", motif, "\n", "pvalue = ", pvalue)) +
    ylim(0, 1) +
    theme_bw() +
    theme(aspect.ratio = 2 / 3, text = element_text(size = 15))

p1

# # cluster bar
# heatmap_df <- proj@meta.data[lineage_cells, "renamed_clusters", drop = FALSE]
# heatmap_df$pseudotime <- pseudotime_subset[, Lineage_name]
# heatmap_df <- heatmap_df[order(heatmap_df$pseudotime), ]
# heatmap_df$col <- 1:nrow(heatmap_df)
# heatmap_df$row <- 1

# p2 <- ggplot(heatmap_df, aes(x = col, y = row, fill = renamed_clusters)) +
#     geom_tile() +
#     scale_fill_manual(values = pallete) +
#     theme_bw() +
#     theme(
#         aspect.ratio = 1 / 8,
#         axis.title = element_blank(),
#         axis.text = element_blank(),
#         axis.ticks = element_blank()
#     )
