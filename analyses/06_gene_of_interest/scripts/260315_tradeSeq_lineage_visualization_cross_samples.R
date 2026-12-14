# ============================================================
# Source     : scripts/trajectory_analysis/260315_tradeSeq_lineage_visualization_cross_samples.R
# Analysis   : 06_gene_of_interest
# Manuscript : Fig 4A-C - Gene-of-interest pseudotime
# ============================================================
library(ggplot2)
library(gridExtra)
library(cowplot)
library(extrafont)
font_import("/project/zanglab_project/hz9fq/fonts", prompt = FALSE)

# construct the plot_df for 366 (check 231115_tradeSeq_lineage_visualization.R)
plot_df_366 <- plot_df

# construct the mirro plot_df for 395 (check branches/231115_tradeSeq_lineage_visualization_395.R)
plot_df_395 <- plot_df

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/cross_samples/plots")

p_list <- list()

for(target_gene in c("STIL", "DCBLD2", "AFAP1")){
    plot_df_366_use <- plot_df_366[which(plot_df_366$gene == target_gene),]
    plot_df_366_use$sample <- "366"

    plot_df_395_use <- plot_df_395[which(plot_df_395$gene == target_gene),]
    plot_df_395_use$sample <- "395"

    plot_df_use <- rbind(plot_df_366_use, plot_df_395_use)
    plot_df_use$sample <- factor(plot_df_use$sample, levels = c("366", "395"))

    p <- ggplot(plot_df_use, aes(x = pseudotime, y = exp, group = sample, color = sample)) +
        geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.5) +
        scale_colour_manual(values = c("366" = "#0080FE", "395" = "#DAA520")) +
        ggtitle(target_gene) +
        labs(x = "pseudotime", y = "expression") +
        theme_bw() +
        theme(
            text = element_text(size = 9, family = "Arial"),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            plot.title = element_text(hjust = 0.5),
            legend.position = "none"
        )

    p_list[[target_gene]] <- p
}

p_joint <- plot_grid(p_list[[1]], p_list[[2]], p_list[[3]], nrow = 1, align = "h")

ggsave(
    filename = "cross_sample_smooth_curve_main_figure.png",
    width = 7.5, height = 1.6, unit = "in",
    plot = p_joint
)
