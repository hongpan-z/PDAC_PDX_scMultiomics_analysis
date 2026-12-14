# ============================================================
# Source     : scripts/260204_TF_based_functional_enrichment_366.R
# Analysis   : 04_bartsc_key_regulators
# Manuscript : Supp Fig 4B-M - TF-target GO/KEGG (366)
# ============================================================
library(dorothea) # 1.18.0
library(clusterProfiler) # 4.10.0
library(DOSE) # 3.28.2
library(org.Hs.eg.db) # 3.18.0
library(ggplot2) # 3.5.0
library(gridExtra)
library(viridis)
library(DOSE)
library(cowplot)
library(writexl)
library(extrafont)
font_import("/project/zanglab_project/hz9fq/fonts", prompt = FALSE)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/366_human_multimodal/")
data_dir <- "key_regs/"
plot_dir <- "plots/functional_enrichment/"
out_dir <- paste0(data_dir, "tf_based_funEnrich/")

dir.create(plot_dir)
dir.create(out_dir)

data_files = list.files(data_dir, pattern = "*key_regs.txt")

get_target_list <- function(tfs, target_df, min_conf) {
    # this function finds target genes that meet specific confidence level for an input tf list
    # only keep activation relationship (mor>0)
    confidence_mapping <- c("A" = 1, "B" = 2, "C" = 3, "D" = 4, "E" = 5)

    target_df$confidence <- factor(target_df$confidence, levels = c("A", "B", "C", "D", "E"))

    message(paste("  tfs with downstream genes:", length(which(tfs %in% target_df$tf))))

    res_df <- target_df[which(target_df$tf %in% tfs), ]
    message(paste("  target genes:", nrow(res_df)))

    res_df <- res_df[which(as.numeric(res_df$confidence) <= confidence_mapping[min_conf]), ]
    res_df <- res_df[which(res_df$mor > 0), ]
    message(paste("  target genes meet min confidence:", nrow(res_df)))

    return(res_df$target)
}

kegg_df_list = list()
go_df_list = list()

for(f in data_files){
    key_tf_df <- read.table(paste0(data_dir, f), header = T)
    name_tag = sub("_key.*$", "", f)

    message(paste0(name_tag, " starting..."))

    tfs = key_tf_df$TF[1:50]

    targets <- get_target_list(tfs, dorothea_hs, "C")

    ## combine tfs and targets for functional enrichment analysis
    gene_list <- c(tfs, targets)
    gene_list <- unique(gene_list) # keep unique genes, opitonal
    write.table(gene_list, paste0(out_dir, name_tag, "_input.txt"), quote = F, row.names = F, col.names = F)

    hs <- org.Hs.eg.db

    tmptable <- select(hs,
        keys = gene_list, columns = c("ENTREZID", "SYMBOL"),
        keytype = "SYMBOL"
    ) # map gene symbol to Entrez ID
    entrez_ids <- tmptable$ENTREZID[!is.na(tmptable$ENTREZID)]


    # KEGG
    message(paste0(name_tag, " KEGG analysis..."))
    kk <- enrichKEGG(
        gene = entrez_ids,
        organism = "hsa",
        pvalueCutoff = 1, # no cutoff
        qvalueCutoff = 1, # no cutoff
    )

    kk <- setReadable(kk, "org.Hs.eg.db", keyType = "ENTREZID")

    # simplify Description
    kk@result$Description <- gsub(" \\- Mus musculus \\(house mouse\\)", "", kk@result$Description)

    kegg_df_list[[name_tag]] <- kk@result

    # # individual dot plot
    # p <- dotplot(kk, showCategory = 30, label_format = 100, font.size = 10)
    # ggsave(paste0(name_tag, "_KEGG_dot.pdf"), plot = p, path = plot_dir)

    # p <- barplot(kk, showCategory = 30, label_format = 100, font.size = 10)
    # ggsave(paste0(name_tag, "_KEGG_bar.pdf"), plot = p, path = plot_dir)

    write.table(kk@result, paste0(out_dir, name_tag, "_KEGG.txt"), sep = "\t", row.names = F, quote = F)

    
    # GO
    message(paste0(name_tag, " GO analysis..."))
    ego <- enrichGO(
        gene = entrez_ids,
        OrgDb = org.Hs.eg.db,
        ont = "ALL",
        pAdjustMethod = "BH",
        pvalueCutoff = 1, # no cutoff
        qvalueCutoff = 1, # no cutoff
        readable = TRUE
    )

    go_df_list[[name_tag]] <- ego@result

    # # individual dot plot
    # p <- dotplot(ego, showCategory = 30, label_format = 100, font.size = 10) + ggtitle(paste0(name_tag, " GO")) +
    #     scale_y_discrete(labels = scales::label_wrap(40)) +
    #     theme(axis.text.y = element_text(size = 8))
    # ggsave(paste0(name_tag, "_GO_dot.pdf"), plot = p, path = plot_dir)

    write.table(ego@result, paste0(out_dir, name_tag, "_GO.txt"), sep = "\t", row.names = F, quote = F)
}


write_xlsx(kegg_df_list, paste0(out_dir, "366_Top50KeyRegs_And_DnstrmGenes_KEGG.xlsx"))

write_xlsx(go_df_list, paste0(out_dir, "366_Top50KeyRegs_And_DnstrmGenes_GO.xlsx"))


## plot selected pathways and terms
# plot KEGG pathways
kegg_pathways <- list(
  "366_c2" = c(
    "Transcriptional misregulation in cancer",
    "ATP-dependent chromatin remodeling",
    "Cellular senescence",
    "cell cycle",
    "PI3K-Akt signaling pathway"
  ),
  "366_c3" = c(
    "Hif-1 signaling pathway",
    "Jak-STAT signaling pathway",
    "Cellular senescence",
    "microRNAs in cancer",
    "PD-L1 expression and PD-1 checkpoint pathway in cancer"
  ),
  "366_c7" = c(
    "Cellular senescence",
    "Cell Cycle",
    "DNA replication",
    "Genetic information processing",
    "microRNAs in cancer",
    "fanconi anemia pathway"
  )
)

p_list = list()
for(cluster in names(kegg_pathways)){
    selected_ptws <- kegg_pathways[[cluster]]
    kegg_results <- read.table(paste0(out_dir, cluster, "_KEGG.txt"), sep = "\t", quote = "", header = TRUE)

    row_ids <- c()

    for(ptw in selected_ptws){
        tryCatch(
            row_ids <- c(row_ids, grep(paste0("^",ptw,"$"), kegg_results$Description, ignore.case = TRUE)),
            error = function(e){
                stop("Unmatched pathway")
            }
        )
    }
    
    plot_df <- kegg_results[row_ids, ]
    plot_df$nlogp <- -log10(plot_df$p.adjust)
    plot_df <- plot_df[order(plot_df$Count, decreasing = TRUE),]
    plot_df$Description <- factor(plot_df$Description, levels = rev(plot_df$Description))

    p_list[[cluster]] <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
        geom_bar(stat = "identity", width = 0.7) +
        scale_fill_gradientn(colours = c("#EFF3FF", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#084594")) +
        scale_y_discrete(labels = scales::label_wrap(30)) +
        labs(fill = "-log10(p.adj)") +
        ggtitle(paste(sub("_", ":", cluster), "KEGG")) +
        theme_bw() +
        theme(
            aspect.ratio = 1.5,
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
  filename = "366_KEGG_selected_pathways.pdf",
  path = plot_dir,
  plot = marrangeGrob(p_list, nrow = 1, ncol = 1), # Arrange 2x2 per page
)

# plot GO pathways
go_pathways <- list(
  "366_c2" = c(
    "positive regulation of DNA metabolic process",
    "transcription initiation at RNA polymerase II promoter",
    "maintenance of cell number",
    "epigenetic regulation of gene expression",
    "positive regulation of cell adhesion"
  ),
  "366_c3" = c(
    "response to hypoxia",
    "regulation of apoptotic signaling pathway",
    "positive regulation of epithelial cell migration",
    "positive regulation of growth",
    "epithelial cell proliferation"
  ),
  "366_c7" = c(
    "regulation of cell cycle phase transition",
    "DNA replication initiation",
    "cell cycle DNA replication",
    "miRNA transcription",
    "DNA integrity checkpoint signaling"
  )
)


p_list = list()
for(cluster in names(go_pathways)){
    selected_ptws <- go_pathways[[cluster]]
    go_results <- read.table(paste0(out_dir, cluster, "_GO.txt"), sep = "\t", quote = "", header = TRUE)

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

    p_list[[cluster]] <- ggplot(data = plot_df, aes(x = Count, y = Description, fill = nlogp)) +
        geom_bar(stat = "identity", width = 0.7) +
        scale_fill_gradientn(colours = c("#FEEDDE", "#FDD0A2", "#FDAE6B", "#FD8D3C", "#F16913", "#D94801", "#8C2D04")) +
        scale_y_discrete(labels = scales::label_wrap(30)) +
        labs(fill = "-log10(p.adj)") +
        ggtitle(paste(sub("_", ":", cluster), "GO")) +
        theme_bw() +
        theme(
            aspect.ratio = 1.5,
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
  filename = "366_GO_selected_pathways.pdf",
  path = plot_dir,
  plot = marrangeGrob(p_list, nrow = 1, ncol = 1), # Arrange 2x2 per page
)
