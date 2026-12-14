# ============================================================
# Source     : scripts/trajectory_analysis/230705_dynamic_genes_clusterProfilter_GO_term.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3D-E/I-J - Dynamic gene GO
# ============================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(gridExtra)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human/")

in_dir <- "tables/dynamic_genes_association_startCluster2/"
out_dir <- paste0("tables/GOterm_association_startCluster2/")
plot_dir <- "plots"
dir.create(out_dir)
lineage <- "Lineage1"

cluster_df <- read.table(paste0(in_dir, lineage, "_kmedoids_clustering_table.txt"))

cluster_id <- unique(cluster_df$gene_cluster)

# qvalueCutoff is the cut off for p.adjust
for (c in cluster_id) {
    print(paste(lineage, c))
    genelist <- rownames(cluster_df)[which(cluster_df$gene_cluster == c)]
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

    print(c(length(genelist), nrow(ego)))

    ego <- ego[order(ego$p.adjust, decreasing = FALSE),]

    write.table(ego,
        paste0(out_dir, lineage, "_cluster_", c, "_GO.txt"),
        row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t"
    )
}

## bar plot
p_list = list()
for(cluster in cluster_id){
    go_results <- read.table(paste0(out_dir, lineage, "_cluster_", cluster, "_GO.txt"), sep = "\t", quote = "", header = TRUE)

    selected_ptws <- go_results[which(go_results$p.adjust < 0.1),"Description", drop = TRUE][1:10]
    selected_ptws <- selected_ptws[which(!is.na(selected_ptws))]

    if(length(selected_ptws) == 0){
        print(paste0("No significant pathways for ", lineage, " - cluster", cluster))
        next
    }
    
    row_ids <- c()

    for(ptw in selected_ptws){
        tryCatch(
            row_ids <- c(row_ids, grep(paste0("^",ptw,"$"), go_results$Description, ignore.case = TRUE)),
            error = function(e){
                stop("Unmatched pathway")
            }
        )
    }

    # print(selected_ptws)
    # print(go_results$Description[row_ids])
    
    plot_df <- go_results[row_ids, ]
    plot_df$nlogp <- -log10(plot_df$p.adjust)
    plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
    plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

    p_list[[as.character(cluster)]] <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
        geom_bar(stat = "identity", width = 0.7) +
        scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
        scale_y_discrete(labels = scales::label_wrap(30)) +
        labs(fill = "-log10(p.adj)") +
        ggtitle(paste(lineage, " group", cluster, " GO")) +
        theme_bw() +
        theme(
            # aspect.ratio = 1.5,
            text = element_text(size = 16, family = "ArialMT"),
            legend.position = "right",
            legend.title = element_text(size = 12),
            legend.text = element_text(size = 12),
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
}

ggsave(
  filename = paste0("366_", lineage, "_", "GO_top_pathways.pdf"),
  path = plot_dir,
  plot = marrangeGrob(p_list, nrow = 1, ncol = 1), # Arrange 2x2 per page
)
