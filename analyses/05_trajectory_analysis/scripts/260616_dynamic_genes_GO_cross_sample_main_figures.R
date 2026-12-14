# ============================================================
# Source     : scripts/trajectory_analysis/260616_dynamic_genes_GO_cross_sample_main_figures.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3D-E/I-J - Cross-sample GO main figures
# ============================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(gridExtra)
library(cowplot)
font_import("/project/zanglab_project/hz9fq/fonts", prompt = FALSE)

plot_dir = "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/cross_samples/plots/"

## 366
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/")

## read in data
ego_366_1 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/tables/GOterm_association_startCluster2/Lineage1_cluster_1_GO.txt", header = TRUE, sep = "\t", quote = "")
ego_395_1 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/395_human/tables/GOterm_association_startCluster1/Lineage2_cluster_1_GO.txt", header = TRUE, sep = "\t", quote = "")
rownames(ego_366_1) <- ego_366_1$ID
rownames(ego_395_1) <- ego_395_1$ID

ego_366_2 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/tables/GOterm_association_startCluster2/Lineage1_group_2_3_5_GO.txt", header = TRUE, sep = "\t", quote = "")
ego_395_2 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/395_human/tables/GOterm_association_startCluster1/Lineage2_group_3_4_5_GO.txt", header = TRUE, sep = "\t", quote = "")
rownames(ego_366_2) <- ego_366_2$ID
rownames(ego_395_2) <- ego_395_2$ID

## get top overlapped go terms

overlapped_terms <- intersect(rownames(ego_366_1[1:20,]), rownames(ego_395_1[1:20,]))

selected_terms_366_1 <- overlapped_terms[1:10]
selected_terms_395_1 <- overlapped_terms[1:10]

overlapped_terms <- intersect(rownames(ego_366_2[1:50,]), rownames(ego_395_2[1:22,]))

selected_terms_366_2 <- unique(c(rownames(ego_366_2)[1:9], overlapped_terms))
selected_terms_395_2 <- unique(c(rownames(ego_395_2)[1:7], overlapped_terms))

## bar plot
plot_df <- ego_366_1[selected_terms_366_1, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_366_1 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(25)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("366 tr.1 group 1 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "Arial"),
        legend.position = "right",
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.height = unit(0.2, "in"),
        legend.key.width = unit(0.1, "in"),
        axis.text = element_text(color = "black"),
        axis.text.y = element_text(angle = 0),
        axis.title.y = element_blank(),
        panel.border = element_rect(linewidth = 1),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "in"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    )


plot_df <- ego_395_1[selected_terms_395_1, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_395_1 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(30)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("395 tr.2 group 1 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "Arial"),
        legend.position = "right",
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.height = unit(0.2, "in"),
        legend.key.width = unit(0.1, "in"),
        axis.text = element_text(color = "black"),
        axis.text.y = element_text(angle = 0),
        axis.title.y = element_blank(),
        panel.border = element_rect(linewidth = 1),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "in"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    )


plot_df <- ego_366_2[selected_terms_366_2, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_366_2 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(25)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("366 tr.1 group 2/3/5 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "Arial"),
        legend.position = "right",
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.height = unit(0.2, "in"),
        legend.key.width = unit(0.1, "in"),
        axis.text = element_text(color = "black"),
        axis.text.y = element_text(angle = 0),
        axis.title.y = element_blank(),
        panel.border = element_rect(linewidth = 1),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "in"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    )


plot_df <- ego_395_2[selected_terms_395_2, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_395_2 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(30)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("395 tr.2 group 3/4/5 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "Arial"),
        legend.position = "right",
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.height = unit(0.2, "in"),
        legend.key.width = unit(0.1, "in"),
        axis.text = element_text(color = "black"),
        axis.text.y = element_text(angle = 0),
        axis.title.y = element_blank(),
        panel.border = element_rect(linewidth = 1),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "in"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    )

p_joint <- plot_grid(p_366_1, p_366_2, p_395_1, p_395_2, align = "vh")

ggsave(
  filename = paste0("main_figure_GO_top_pathways.png"),
  width = 7.5, height = 5, unit = "in",
  dpi = 600, path = plot_dir,
  plot = p_joint
)
