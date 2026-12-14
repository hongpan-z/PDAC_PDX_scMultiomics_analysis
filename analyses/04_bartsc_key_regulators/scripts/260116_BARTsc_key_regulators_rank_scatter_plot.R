# ============================================================
# Source     : scripts/260116_BARTsc_key_regulators_rank_scatter_plot.R
# Analysis   : 04_bartsc_key_regulators
# Manuscript : Supp Fig 4A - Key regulator rank scatter
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/260116_BARTsc_key_regulators_rank_scatter_plot_395.R
# Branch overrides: test_dir/plot_dir -> 395_human_multimodal; readRDS 395_human_bartsc.rds; title prefix 395_c.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(BARTsc)
library(magrittr)
library(ggplot2)
library(ggrepel)
library(gridExtra)
library(extrafont)
font_import("/project/zanglab_project/hz9fq/fonts", prompt = FALSE)

# path
test_dir <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/366_human_multimodal/"
plot_dir <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/366_human_multimodal/plots/"

bartsc_proj <- readRDS(paste0(test_dir, "366_human_bartsc.rds"))

title_names <- paste0("366_c", bartsc_proj@meta$cell_types_used)
names(title_names) <- bartsc_proj@meta$cell_types_used

# run key regulator analysis
bartsc_proj <- find_key_regulators(bartsc_proj, mod = "bimodal", min.N.profile = 1)
results_list <- get_result(bartsc_proj, analysis = "Key regs ident", mod = "bimodal")

# key regulator scatter plot with other top TRs
for (ct in names(title_names)) {
    plot.df <- results_list[[ct]]
    plot.df$mlog10pvalue <- -log10(plot.df$final_pvalue)
    plot.df <- plot.df[order(plot.df$final_rank), ] # reorder
    rownames(plot.df) <- 1:nrow(plot.df) # rename

    plot.df$Role <- "unknown"
    # plot.df$Role[which(plot.df$TF %in% marker_list[[ct]])] <- "marker"
    plot.df$Role[intersect(which(plot.df$Role != "marker"), 1:10)] <- "other_top"

    label.df <- plot.df[which(plot.df$Role %in% c("marker", "other_top")), ]
    label.df$label <- paste0(label.df$TF, "(", label.df$final_rank, ")")
    y_max <- max(plot.df$mlog10pvalue)
    y_min <- min(plot.df$mlog10pvalue)
    label.df$y_coord <- seq(y_max, by = (y_min - y_max) / 15, length.out = nrow(label.df))

    # plot a frame for key regulators
    key_len <- length(which(plot.df$final_pvalue < 0.05))
    x_min <- -10
    x_max <- mean(plot.df[key_len:(key_len + 1), "final_rank"])
    y_min <- mean(plot.df[key_len:(key_len + 1), "mlog10pvalue"])
    y_max <- max(plot.df$mlog10pvalue) + 0.05

    p1 <- ggplot(plot.df, aes(x = final_rank, y = mlog10pvalue, color = Role, size = Role)) +
        geom_point(shape = 16, alpha = 0.6) +
        scale_color_manual(values = c("marker" = "purple", "other_top" = "orange", "unknown" = "grey")) +
        scale_size_manual(values = c("marker" = 0.5, "other_top" = 0.5, "unknown" = 0.3)) +
        geom_rect(
            xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max,
            fill = NA, color = "purple", linetype = "dashed", linewidth = 0.3
        ) +
        geom_text(
            data = label.df, aes(y = y_coord, label = label), x = 250,
            color = "black", hjust = 0,
            size = 2
        ) +
        geom_segment(
            data = label.df, aes(x = final_rank, y = mlog10pvalue, yend = y_coord),
            xend = 249.5, linewidth = 0.3
        ) +
        ggtitle(title_names[ct]) +
        theme_bw() +
        xlab("TR Final Rank") +
        ylab("BARTsc Score") +
        theme(
            aspect.ratio = 1 / 1,
            legend.position = "none",
            text = element_text(size = 8),
            # text = element_text(size = 8, family = "Arial"),
            axis.text = element_text(color = "black"),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(linewidth = 1),
            plot.margin = unit(c(0.05, 0.05, 0, 0.05), "in")
        )

    # ggsave(
    #     filename = paste0("key_regulator_Rank_plot_withTopTRs_c", ct, ".png"),
    #     plot = p1,
    #     path = plot_dir,
    #     units = "in",
    #     dpi = 600,
    #     width = 2.2,
    #     height = 2.2
    # )

    ggsave(
        filename = paste0("key_regulator_Rank_plot_withTopTRs_c", ct, ".pdf"),
        plot = p1,
        path = plot_dir,
        units = "in",
        width = 2.5,
        height = 2.5
    )

}
