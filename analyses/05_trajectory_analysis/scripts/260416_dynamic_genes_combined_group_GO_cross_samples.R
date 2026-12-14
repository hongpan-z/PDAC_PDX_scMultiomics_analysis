# ============================================================
# Source     : scripts/trajectory_analysis/260416_dynamic_genes_combined_group_GO_cross_samples.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3D-E/I-J - Combined group GO
# ============================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(gridExtra)

plot_dir = "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/cross_samples/plots/"

## 366
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/")

in_dir <- "tables/dynamic_genes_association_startCluster2/"
out_dir <- paste0("tables/GOterm_association_startCluster2/")
dir.create(out_dir)
lineage <- "Lineage1"

cluster_df <- read.table(paste0(in_dir, lineage, "_kmedoids_clustering_table.txt"))

cluster_id <- unique(cluster_df$gene_cluster)

print(cluster_df[c("DCBLD2", "STIL", "AFAP1"),])

genelist <- rownames(cluster_df[which(cluster_df$gene_cluster%in%c(2, 3, 5)),])

ego <- enrichGO(
    gene = genelist,
    keyType = "SYMBOL",
    OrgDb = org.Hs.eg.db,
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 1, # no cutoff
    qvalueCutoff = 1, # no cutoff
    readable = FALSE
)

ego <- ego[order(ego$p.adjust, decreasing = FALSE),]

ego_366 <- ego

write.table(ego_366,
    paste0(out_dir, lineage, "_group_2_3_5_GO.txt"),
    row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t"
)

## 395
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/395_human/")

in_dir <- "tables/dynamic_genes_association_startCluster1/"
out_dir <- paste0("tables/GOterm_association_startCluster1/")
dir.create(out_dir)
lineage <- "Lineage2"

cluster_df <- read.table(paste0(in_dir, lineage, "_kmedoids_clustering_table.txt"))

cluster_id <- unique(cluster_df$gene_cluster)

print(cluster_df[c("DCBLD2", "STIL", "AFAP1"),])

genelist <- rownames(cluster_df[which(cluster_df$gene_cluster%in%c(3, 4, 5)),])

ego <- enrichGO(
    gene = genelist,
    keyType = "SYMBOL",
    OrgDb = org.Hs.eg.db,
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 1, # no cutoff
    qvalueCutoff = 1, # no cutoff
    readable = FALSE
)

ego <- ego[order(ego$p.adjust, decreasing = FALSE),]

ego_395 <- ego

write.table(ego_395,
    paste0(out_dir, lineage, "_group_3_4_5_GO.txt"),
    row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t"
)

## get top overlapped go terms
ego_366 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/tables/GOterm_association_startCluster2/Lineage1_group_2_3_5_GO.txt", header = TRUE, sep = "\t", quote = "")
ego_395 <- read.table("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/395_human/tables/GOterm_association_startCluster1/Lineage2_group_3_4_5_GO.txt", header = TRUE, sep = "\t", quote = "")

rownames(ego_366) <- ego_366$ID
rownames(ego_395) <- ego_395$ID

overlapped_terms <- intersect(rownames(ego_366[1:50,]), rownames(ego_395[1:22,]))

selected_terms_366 <- unique(c(rownames(ego_366)[1:9], overlapped_terms))

selected_terms_395 <- unique(c(rownames(ego_395)[1:7], overlapped_terms))

## bar plot
plot_df <- ego_366[selected_terms_366, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_366 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(25)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("366 tr.1 group 2/3/5 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "ArialMT"),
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

ggsave(
  filename = paste0("366_Lineage1_combined_group_GO_top_pathways.png"),
  width = 3.7, height = 2.5, unit = "in",
  dpi = 600, 
  path = plot_dir,
  plot = p_366
)


plot_df <- ego_395[selected_terms_395, ]
plot_df$nlogp <- -log10(plot_df$p.adjust)
plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

p_395 <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
    scale_y_discrete(labels = scales::label_wrap(30)) +
    labs(fill = "-log10(p.adj)") +
    ggtitle("395 tr.2 group 3/4/5 GO") +
    theme_bw() +
    theme(
        # aspect.ratio = 1.5,
        text = element_text(size = 7, family = "ArialMT"),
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

ggsave(
  filename = paste0("395_Lineage2_combined_group_GO_top_pathways.png"),
  width = 3.7, height = 2.5, unit = "in",
  dpi = 600, 
  path = plot_dir,
  plot = p_395
)
