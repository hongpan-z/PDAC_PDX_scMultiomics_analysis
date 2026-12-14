# ============================================================
# Source     : scripts/220624_cluster_pairwise_signature_gene_jaccard_index.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Supp Fig 2A - Jaccard index
# ============================================================
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_multimodal_combined")

library(Seurat)

combined.proj <- readRDS("all_human_multimodal_combined.rds")
clusters <- combined.proj@meta.data$renamed_clusters

labels <- levels(clusters)

signature <- list()

for (i in labels) {
    sampleID <- strsplit(i, "_")[[1]][1]
    cID <- strsplit(i, "_")[[1]][2]

    flag <- tryCatch(
        {
            df <- read.table(paste0("../", sampleID, "_human_multimodal/cluster_DEG/cluster_", cID, "_marker_genelist.txt"))
            print(paste0(i, " : ", nrow(df)))
            signature[[i]] <- df$V1
        },
        # process the exception that the file is empty
        error = function(e) {
            print(paste0(i, " : ", 0))
            signature[[i]] <- c()
            return(0)
        },
        warning = function(cond) {
            print(paste0(i, " : ", 0))
            signature[[i]] <- c()
            # Choose a return value in case of warning
            return(0)
        }
    )
}

Jaccard <- matrix(0, nrow = length(labels), ncol = length(labels))
rownames(Jaccard) <- labels
colnames(Jaccard) <- labels

for (i in labels) {
    for (j in labels) {
        intersection <- intersect(signature[[i]], signature[[j]])
        union <- union(signature[[i]], signature[[j]])
        Jaccard[i, j] <- length(intersection) / length(union)
    }
}

Jaccard[is.nan(Jaccard)] <- 0

# code in ggplot_heatmap.R
library(ggplot2)
library(viridis)

make_heatmap <- function(plot_mtx, title, decimal = 2, fontsize = 14, tile_fontsize = 2) {
    plot_df <- expand.grid(rows = rownames(plot_mtx), cols = colnames(plot_mtx))
    plot_df$intensity <- 0
    for (i in 1:nrow(plot_df)) {
        row_ct <- as.character(plot_df[i, "rows"])
        col_ct <- as.character(plot_df[i, "cols"])
        plot_df$intensity[i] <- plot_mtx[row_ct, col_ct]
    }
    plot_df$keep <- round(plot_df$intensity, decimal)

    plot_df$rows <- factor(
        plot_df$rows,
        levels = c(
            "366_7", "395_7", "366_3", "395_5", "366_2", "395_1",
            "366_1", "366_4", "366_5", "366_6", "366_8", "366_9",
            "395_10", "395_11", "395_12", "395_2", "395_3", "395_4",
            "395_6", "395_8", "395_9"
        )
    )

    plot_df$cols <- factor(
        plot_df$cols,
        levels = c(
            "366_7", "395_7", "366_3", "395_5", "366_2", "395_1",
            "366_1", "366_4", "366_5", "366_6", "366_8", "366_9",
            "395_10", "395_11", "395_12", "395_2", "395_3", "395_4",
            "395_6", "395_8", "395_9"
        )
    )

    # heatmap
    p <- ggplot(plot_df, aes(x = cols, y = rows, fill = intensity)) +
        scale_fill_viridis(direction = -1) +
        # scale_fill_gradient2(low = "#01665e", high = "#8c510a", mid = 0, name = "Deviation Ratio") +
        geom_tile(width = .9, height = .9) +
        scale_x_discrete(guide = guide_axis(angle = 45)) +
        scale_y_discrete(guide = guide_axis(angle = 45)) +
        ggtitle(title) +
        theme_bw() +
        theme(
            # panel.border = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            text = element_text(size = fontsize),
            plot.title = element_text(hjust = 0.5),
            axis.title = element_blank(),
            aspect.ratio = 1
        )

    # display the value
    p <- p + geom_text(aes(x = cols, y = rows, label = keep), color = "black", size = tile_fontsize)

    return(p)
}

p <- make_heatmap(Jaccard, "Marker gene Jaccard Index")

ggsave(
    filename = "Jaccard_index_heatmap.pdf",
    plot = p,
    path = "result_plots"
)

# plot by pheatmap
library(pheatmap)

pdf("result_plots/Jaccard_index_heatmap_reorder.pdf") # re-order
Jaccard_reorder <- Jaccard

second_highest <- apply(Jaccard_reorder, 1, function(x) sort(x, decreasing = TRUE)[2])
Jaccard_reorder <- Jaccard_reorder[order(second_highest, decreasing = T), order(second_highest, decreasing = T)]

pheatmap(Jaccard_reorder, display_numbers = T, number_format = "%.2f", fontsize_number = 5, cluster_rows = FALSE, cluster_cols = FALSE)
dev.off()

# histograms
library(ggplot2)

# 366
clusters_366 <- grep("366", rownames(Jaccard), value = T)
sub_Jaccard <- Jaccard[clusters_366, clusters_366]

coef_vec_1 <- c()
for(i in 1:(nrow(sub_Jaccard)-1)){
    coef_vec_1 <- c(coef_vec_1, sub_Jaccard[i, (i+1):ncol(sub_Jaccard)])
}
coef_vec_1 <- unname(coef_vec_1)

# 395
clusters_395 <- grep("395", rownames(Jaccard), value = T)
sub_Jaccard <- Jaccard[clusters_395, clusters_395]

coef_vec_2 <- c()
for(i in 1:(nrow(sub_Jaccard)-1)){
    coef_vec_2 <- c(coef_vec_2, sub_Jaccard[i, (i+1):ncol(sub_Jaccard)])
}
coef_vec_2 <- unname(coef_vec_2)

# cross_sample
sub_Jaccard <- Jaccard[clusters_366, clusters_395]

coef_vec_3 <- c()
for(i in 1:nrow(sub_Jaccard)){
    coef_vec_3 <- c(coef_vec_3, sub_Jaccard[i, 1:ncol(sub_Jaccard)])
}
coef_vec_3 <- unname(coef_vec_3)

plot_df <- data.frame(
    coef = c(coef_vec_1, coef_vec_2, coef_vec_3),
    treatment = c(
        rep("within 366", length(coef_vec_1)),
        rep("within 395", length(coef_vec_2)),
        rep("cross_sample", length(coef_vec_3))
    )
)

df_used <- plot_df[which(plot_df$treatment == "within 366"), ]
p1 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="#0073C2FF", binwidth = 0.01)+
    xlim(-0.01, 0.5) +
    xlab("Jaccard Index") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )

df_used <- plot_df[which(plot_df$treatment == "within 395"), ]
p2 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="#EFC000FF", binwidth = 0.01)+
    xlim(-0.01, 0.5) +
    xlab("Jaccard Index") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )


df_used <- plot_df[which(plot_df$treatment == "cross_sample"), ]
p3 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="purple", binwidth = 0.01)+
    xlim(-0.01, 0.5) +
    xlab("Jaccard Index") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )

ggsave("Jaccard_histogram_366.pdf", p1, path = "result_plots")
ggsave("Jaccard_histogram_395.pdf", p2, path = "result_plots")
ggsave("Jaccard_histogram_cross_samples.pdf", p3, path = "result_plots")
