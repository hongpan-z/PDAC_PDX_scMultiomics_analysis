# ============================================================
# Source     : scripts/251210_tumor_cluster_composition.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1C-D/F-G - Cluster composition
# ============================================================
library(Seurat)
library(ggplot2)
library(magrittr)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")
proj <- readRDS("multimodal_366_human_combined.rds")

meta.df <- proj@meta.data
meta.df$orig.ident <- factor(meta.df$orig.ident, levels = c("R366P_human", "R366M_human"))
levels(meta.df$orig.ident) <- c("primary", "metastasis")

plot.df <- as.data.frame(matrix(nrow = 0, ncol = 3))

for (ct in levels(meta.df$renamed_clusters)) {
    for (site in c("primary", "metastasis")) {
        cell_count <- which(meta.df$renamed_clusters == ct &
            meta.df$orig.ident == site) %>%
            length()
        plot.df <- rbind(plot.df, c(ct, site, cell_count))
    }
}

colnames(plot.df) <- c("cell_type", "site", "cell_count")
plot.df$cell_count <- as.integer(plot.df$cell_count)
plot.df$cell_type <- factor(plot.df$cell_type, levels = levels(meta.df$renamed_clusters))
plot.df$site <- factor(plot.df$site, levels = c("metastasis", "primary"))

# count total number of each cell type
total_count <- c()
for (ct in levels(meta.df$renamed_clusters)) {
    tc <- plot.df$cell_count[which(plot.df$cell_type == ct)] %>%
        sum()
    total_count <- c(total_count, tc)
}
names(total_count) <- levels(meta.df$renamed_clusters)

# calculate percentage
percentage <- c()
for (i in 1:nrow(plot.df)) {
    pct <- 100 * plot.df[i, "cell_count"] / total_count[[plot.df[i, "cell_type"]]]
    percentage <- c(percentage, pct)
}
plot.df$percentage <- round(percentage, 1)

plot.df$label <- paste0(plot.df$percentage, "%")
label.df.1 <- plot.df[which(plot.df$site == "primary"), ]
label.df.2 <- plot.df[which(plot.df$site == "metastasis"), ]

# percentage stacked bar plot
p <- ggplot(plot.df, aes(x = cell_type, y = percentage, fill = site)) +
    geom_bar(position = "stack", stat = "identity", width = 0.9, alpha = 0.75) +
    scale_fill_manual(values = c("primary" = "firebrick3", "metastasis" = "navy")) +
    scale_x_discrete(guide = guide_axis(angle = 30)) +
    xlab("cluster") +
    geom_text(
        data = label.df.1, angle = 0, hjust = 0.5, vjust = 1.2, size = 4, color = "white",
        aes(x = cell_type, y = percentage, label = label)
    ) +
    geom_text(
        data = label.df.2, angle = 0, hjust = 0.5, vjust = -0.2, size = 4, color = "white",
        aes(x = cell_type, y = 100 - percentage, label = label)
    ) +
    # geom_hline(yintercept = 47.4, color = "blue") +
    theme_bw() +
    theme(
        aspect.ratio = 1 / 2.5,
        legend.position = "none",
        text = element_text(size = 16),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "grey80")
    )

ggsave("366_cluster_PvsM_composition.pdf",
    plot = p,
    path = "result_plots"
)
