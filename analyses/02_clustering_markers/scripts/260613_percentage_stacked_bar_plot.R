# ============================================================
# Source     : scripts/260613_percentage_stacked_bar_plot.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1C-D/F-G - Cluster composition
# ============================================================
library(Seurat)
library(ggplot2)
library(magrittr)

plot_path = "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_multimodal_combined/result_plots/"
plot_name = "366_7_395_7_site_composition.pdf"

percentage_list = c(50.6, 49.4, 50.6, 49.4)

plot.df <- data.frame(
    cell_type = c(rep("366_7", 2), rep("395_7", 2)),
    site = c(rep(c("primary", "metastasis"), 2)),
    percentage = percentage_list,
    label = paste0(percentage_list, "%")
)

label.df.1 <- plot.df[which(plot.df$site == "primary"), ]
label.df.2 <- plot.df[which(plot.df$site == "metastasis"), ]

# percentage stacked bar plot
p <- ggplot(plot.df, aes(x = cell_type, y = percentage, fill = site)) +
    geom_bar(position = "stack", stat = "identity", width = 0.8, alpha = 0.75) +
    scale_fill_manual(values = c("primary" = "firebrick3", "metastasis" = "navy")) +
    scale_x_discrete(guide = guide_axis(angle = 30)) +
    xlab("cluster") +
    geom_text(
        data = label.df.1, angle = 0, hjust = 0.5, vjust = 1.2, size = 10, color = "white",
        aes(x = cell_type, y = percentage, label = label)
    ) +
    geom_text(
        data = label.df.2, angle = 0, hjust = 0.5, vjust = -0.2, size = 10, color = "white",
        aes(x = cell_type, y = 100 - percentage, label = label)
    ) +
    # geom_hline(yintercept = 47.4, color = "blue") +
    theme_bw() +
    theme(
        aspect.ratio = 1.4,
        legend.position = "none",
        text = element_text(size = 32),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "grey80")
    )

ggsave(plot_name,
    plot = p,
    path = plot_path
)
