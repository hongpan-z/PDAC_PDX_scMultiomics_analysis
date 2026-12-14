# ============================================================
# Source     : scripts/trajectory_analysis/231115_tradeSeq_lineage_visualization.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3B-C/G-H, Supp Fig 5 - Lineage visualization
# ------------------------------------------------------------
# Collapsed branch: scripts/trajectory_analysis/branches/231115_tradeSeq_lineage_visualization_395.R
# Branch overrides: setwd/proj -> 395_human; sce_file='sce_startCluster1.rds'; 12-color palette.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(Seurat)
library(slingshot)
library(ggplot2)
library(gridExtra)
library(pheatmap)
library(viridis)
library(cowplot)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human")
proj <- readRDS("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")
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
pseudotime.df <- as.data.frame(pto@assays@data$pseudotime)
# get test result
LineageTestRes <- read.table("lineage_association_test.txt", header = T)
# set intereseted lineage
lineage_name <- "1"
Lineage_name <- "Lineage1"
sub_dir <- "dynamic_genes_association_startCluster2"


pseudotime_subset <- pseudotime.df[!is.na(pseudotime.df[, Lineage_name]), ]
lineage_cells <- row.names(pseudotime_subset) # get cells involved in the given lineage
lineage_dGenes <- rownames(LineageTestRes)[which(LineageTestRes[, paste0("pvalue_", lineage_name)] < 0.05)] # get lineage dynamic genes

# get expression submatrix
col_anno <- meta_df[lineage_cells, c("renamed_clusters", "orig.ident")]
col_anno$orig.ident[which(col_anno$orig.ident == "R366M_human")] <- "Metastasis"
col_anno$orig.ident[which(col_anno$orig.ident == "R366P_human")] <- "Primary"
colnames(col_anno) <- c("cell cluster", "site")
col_anno <- col_anno[order(pseudotime_subset[, Lineage_name]), , drop = FALSE] # order cells by pseudotime
submtx <- proj@assays$RNA@data[lineage_dGenes, row.names(col_anno)] # reorder cells
submtx <- as.matrix(submtx)

cluster_df <- read.table(paste0("tables/", sub_dir, "/", Lineage_name, "_kmedoids_clustering_table.txt"))

if (nrow(cluster_df) != length(lineage_dGenes)) {
    stop("Gene count of cluster file doesn't match that of lineage file")
}

colnames(cluster_df)[3] <- "gene_group"

K <- max(cluster_df$"gene_group")
gene_cluster_pallete <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
gene_cluster_pallete <- gene_cluster_pallete[1:K]
names(gene_cluster_pallete) <- 1:K

# plot heatmap
row_anno <- data.frame(cluster_df$"gene_group", row.names = rownames(cluster_df))
colnames(row_anno)[1] <- "gene_group"
row_anno$"gene_group" <- factor(row_anno$"gene_group", levels = 1:K)
row_anno <- row_anno[order(row_anno$"gene_group"), , drop = FALSE]

submtx <- submtx[row.names(row_anno), ] # reorder genes

ann_colors <- list(
    "cell cluster" = pallete,
    "gene_group" = gene_cluster_pallete,
    site = c(Primary = "#ca0020", Metastasis = "#0571b0")
)

row_gap <- cumsum(table(row_anno$"gene_group"))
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

png(paste0("plots/", sub_dir, "/", Lineage_name, "_kmedoids_clustering_heatmap.png"),
res = 600, width = 7.5, height = 6, units = "in")
pheatmap(submtx,
    color = viridis(101),
    breaks = seq(lower, upper, length.out = 101),
    cluster_cols = FALSE, cluster_rows = FALSE,
    show_rownames = FALSE, show_colnames = FALSE,
    fontsize = 11,
    annotation_col = col_anno,
    annotation_row = row_anno,
    annotation_colors = ann_colors,
    annotation_names_row = FALSE, annotation_names_col = FALSE,
    gaps_row = row_gap
)
dev.off()


# plot smooth curve of all clusters
plot_df <- expand.grid(gene = rownames(submtx), cell = colnames(submtx))
plot_df$exp <- apply(plot_df, 1, function(x) {
    return(submtx[x[1], x[2]])
})
plot_df$"gene_group" <- plot_df$gene
levels(plot_df$"gene_group") <- cluster_df[levels(plot_df$gene), "gene_group"]
plot_df$pseudotime <- plot_df$cell
levels(plot_df$pseudotime) <- pseudotime_subset[levels(plot_df$cell), Lineage_name]
plot_df$pseudotime <- as.numeric(as.character(plot_df$pseudotime))

p1 <- ggplot(plot_df, aes(x = pseudotime, y = exp, group = gene, color = "gene_group")) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.5) +
    scale_colour_manual(values = gene_cluster_pallete) +
    ylim(0, max(plot_df$exp)) +
    theme_bw() +
    theme(aspect.ratio = 2 / 3, text = element_text(size = 15))

# plot smooth curve of a chosen clusters
plist <- list()

for (chosen in 1:K) {
    curve_color <- unname(gene_cluster_pallete[chosen])
    plot_df2 <- plot_df[which(plot_df$"gene group" == chosen), ]

    plot_df2_normal <- plot_df2[which(!plot_df2$gene %in% c("STIL", "AFAP1", "DCBLD2")), ]
    plot_df2_highlight <- plot_df2[which(plot_df2$gene %in% c("STIL", "AFAP1", "DCBLD2")), ]

    p2 <- ggplot(plot_df2_normal, aes(x = pseudotime, y = exp, group = gene)) +
        geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.5, color = curve_color) +
        geom_smooth(data = plot_df2_highlight, method = "loess", formula = y ~ x, se = FALSE, linewidth = 1, color = "black") +
        theme_bw() +
        theme(aspect.ratio = 2 / 3, text = element_text(size = 14), legend.position = "none")

    plist[[chosen]] <- p2
}

p_joint <- plot_grid(plist[[1]], plist[[2]], plist[[3]], plist[[4]], plist[[5]], plist[[6]], ncol = 2, align = "vh")

ggsave(
    filename = paste0(Lineage_name, "_smooth_curve.pdf"),
    plot = p_joint,
    path = paste0("plots/", sub_dir)
)

# facet grid
plot_df_highlight <- plot_df[which(plot_df$gene %in% c("STIL", "AFAP1", "DCBLD2")), ]
p3 <- ggplot(plot_df, aes(x = pseudotime, y = exp, group = gene, color = gene_group)) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.3) +
    geom_smooth(data = plot_df_highlight, method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.5, color = "black") +
    scale_colour_manual(values = gene_cluster_pallete) +
    # ylim(0, max(plot_df$exp)) +
    ylab("expression") +
    theme_bw() +
    theme(text = element_text(size = 16), legend.position = "none",)

p3 <- p3 + facet_grid(gene_group ~ ., scales = "free_y")

ggsave(
    filename = paste0(Lineage_name, "_smooth_curve.png"),
    plot = p3,
    path = paste0("plots/", sub_dir),
    width = 6, height = 6, unit = "in",
    dpi = 600
)


# highlight top genes of each cluster
plist <- list()

for (chosen in 1:K) {
    sub_df <- cluster_df[which(cluster_df$"gene_group" == chosen), ]
    top_genes <- rownames(sub_df)[order(sub_df[, 2], decreasing = F)][1:10]

    curve_color <- gene_cluster_pallete[chosen]
    plot_df2 <- plot_df[which(plot_df$"gene_group" == chosen), ]

    for (i in top_genes) {
        plot_df2.1 <- plot_df2[which(plot_df2$gene == i), ] # select top genes

        p2 <- ggplot(plot_df2.1, aes(x = pseudotime, y = exp, group = gene)) +
            geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.5, color = curve_color) +
            # scale_colour_manual(values = c(curve_color)) +
            ggtitle(paste0("cluster", chosen, ": ", i)) +
            theme_bw() +
            theme(aspect.ratio = 2 / 3, text = element_text(size = 25))

        plist[[paste0(chosen, ":", i)]] <- p2
    }
}

ggsave(
    filename = paste0(Lineage_name, "_smooth_curve_highlight.pdf"),
    plot = marrangeGrob(plist, nrow = 1, ncol = 1),
    path = paste0("plots/", sub_dir)
)
