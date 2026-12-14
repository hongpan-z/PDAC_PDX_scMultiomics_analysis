# ============================================================
# Source     : scripts/241216_clusterProfiler_multiple_gene_lists.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2B-C, Supp Fig 3 - GO/KEGG multiple gene lists
# ============================================================
# This script performs functional enrichment analysis on a set of specified
# gene lists individually and summarizes results together.
# Individual dot plots and summarized dot plots are generated for visualization

library(clusterProfiler) # 4.10.0
library(DOSE) # 3.28.2
library(org.Hs.eg.db) # 3.18.0
library(ggplot2) # 3.5.0

hs <- org.Hs.eg.db

# set input and output directory
data_dir <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_DEG/"
file_tag <- "_marker_genelist" # file tag, a standard file name should be  {file_id} + {file_tag}.txt

setwd(data_dir)
genefiles <- list.files()[which(grepl(file_tag, list.files()))]
file_id <- substring(genefiles, 1, regexpr("_marker_genelist", genefiles) - 1)
print(file_id) # print file ids

plot_dir <- paste0(data_dir, "plots/") # default plot directory
out_dir <- paste0(data_dir, "table/") # default output table directory
dir.create(plot_dir)
dir.create(out_dir)

## section 1: Run ClusterProfiler and generate individual dot plots
## output summarized tables for pathways enriched in at least one cluster
entrez_id_li <- list()

for (c in file_id) {
    res <- tryCatch(
        {
            gene_list <- read.table(paste0(c, file_tag, ".txt"), header = F)$V1
        },
        error = function(e) {
            return(NULL)
        }
    )

    if (is.null(res)) {
        next
    }

    # map gene symbol to Entrez ID
    tmptable <- select(hs,
        keys = gene_list, columns = c("ENTREZID", "SYMBOL"),
        keytype = "SYMBOL"
    )
    entrez_ids <- tmptable$ENTREZID[!is.na(tmptable$ENTREZID)]
    entrez_id_li[[c]] <- entrez_ids
}

# KEGG
res_df_li <- list()
enriched_ids_li <- list()
enriched_ids_all <- c()

for (c in file_id) {
    print(c)

    kk <- enrichKEGG(
        gene = entrez_id_li[[c]],
        organism = "hsa",
        pvalueCutoff = 1, # not cutoff
        qvalueCutoff = 1, # not cutoff
    )

    kk <- setReadable(kk, "org.Hs.eg.db", keyType = "ENTREZID")

    if (nrow(kk) == 0) {
        print(paste0(c, " no enriched pathway"))
        next
    }

    # simplify Description
    kk@result$Description <- gsub(" \\- Mus musculus \\(house mouse\\)", "", kk@result$Description)

    # individual dot plot
    p <- dotplot(kk, showCategory = 30, label_format = 100, font.size = 10) + ggtitle(paste0(c, " KEGG"))

    ggsave(paste0(c, "_KEGG.pdf"), plot = p, path = plot_dir)

    # prepare summarized output
    kk_df <- kk@result
    print(nrow(kk_df))

    enriched_ids <- kk_df$ID[which(kk_df$pvalue < 0.05 & kk_df$p.adjust < 0.2 & kk_df$qvalue < 0.2)] # get all enriched pathways
    names(enriched_ids) <- kk_df[enriched_ids, "Description"]
    print(length(enriched_ids))

    enriched_ids_all <- c(enriched_ids_all, enriched_ids)

    res_df_li[[c]] <- kk_df
    enriched_ids_li[[c]] <- enriched_ids
}

enriched_ids_all <- enriched_ids_all[unique(names(enriched_ids_all))]

# prepare one df for each entry to output
pvalue_df <- as.data.frame(matrix("null", nrow = length(enriched_ids_all), ncol = (length(file_id) + 2)))
colnames(pvalue_df) <- c("ID", "Description", file_id)
rownames(pvalue_df) <- enriched_ids_all
pvalue_df$Description <- names(enriched_ids_all)
pvalue_df$ID <- enriched_ids_all

padj_df <- pvalue_df
gene_df <- pvalue_df
count_df <- pvalue_df

kk_out_dir <- paste0(out_dir, "ClusterProfiler_KEGG_table/")

for (c in file_id) {
    kk_df <- res_df_li[[c]]
    write.table(kk_df, paste0(kk_out_dir, c, "_summary.txt"), sep = "\t", row.names = F, quote = F)

    for (id in enriched_ids_all) {
        if (id %in% rownames(kk_df)) {
            pvalue_df[id, c] <- kk_df[id, "pvalue"]
            padj_df[id, c] <- kk_df[id, "p.adjust"]
            count_df[id, c] <- kk_df[id, "Count"]
            gene_df[id, c] <- kk_df[id, "geneID"]
        } else {
            pvalue_df[id, c] <- 1
            padj_df[id, c] <- 1
            count_df[id, c] <- 0
            gene_df[id, c] <- NA
        }
    }
}

dir.create(kk_out_dir)
write.table(pvalue_df, paste0(kk_out_dir, "pvalue.txt"), sep = "\t", row.names = F, quote = F)
write.table(padj_df, paste0(kk_out_dir, "padj.txt"), sep = "\t", row.names = F, quote = F)
write.table(count_df, paste0(kk_out_dir, "count.txt"), sep = "\t", row.names = F, quote = F)
write.table(gene_df, paste0(kk_out_dir, "gene.txt"), sep = "\t", row.names = F, quote = F)

# GO
res_df_li <- list()
enriched_ids_li <- list()
enriched_ids_all <- c()

for (c in file_id) {
    print(c)

    ego <- enrichGO(
        gene = entrez_id_li[[c]],
        OrgDb = org.Hs.eg.db,
        ont = "ALL",
        pAdjustMethod = "BH",
        pvalueCutoff = 1, # not cutoff
        qvalueCutoff = 1, # not cutoff
        readable = TRUE
    )

    if (nrow(ego) == 0) {
        print(paste0(c, " no enriched pathway"))
        next
    }

    p <- dotplot(ego, showCategory = 30, label_format = 100, font.size = 10) + ggtitle(paste0(c, " GO")) + theme(axis.text.y = element_text(size = 8))

    ggsave(paste0(c, "_GO.pdf"), plot = p, path = plot_dir)

    # prepare summarized output
    ego_df <- ego@result
    print(nrow(ego_df))

    enriched_ids <- ego_df$ID[which(ego_df$pvalue < 0.05 & ego_df$p.adjust < 0.2 & ego_df$qvalue < 0.2)] # get all enriched pathways
    names(enriched_ids) <- ego_df[enriched_ids, "Description"]
    print(length(enriched_ids))

    enriched_ids_all <- c(enriched_ids_all, enriched_ids)

    res_df_li[[c]] <- ego_df
    enriched_ids_li[[c]] <- enriched_ids
}

enriched_ids_all <- enriched_ids_all[unique(names(enriched_ids_all))]

# prepare one df for each entry to output
pvalue_df <- as.data.frame(matrix("null", nrow = length(enriched_ids_all), ncol = (length(file_id) + 2)))
colnames(pvalue_df) <- c("ID", "Description", file_id)
rownames(pvalue_df) <- enriched_ids_all
pvalue_df$Description <- names(enriched_ids_all)
pvalue_df$ID <- enriched_ids_all

padj_df <- pvalue_df
gene_df <- pvalue_df
count_df <- pvalue_df

ego_out_dir <- paste0(out_dir, "ClusterProfiler_GO_table/")

for (c in file_id) {
    ego_df <- res_df_li[[c]]

    write.table(ego_df, paste0(ego_out_dir, c, "_summary.txt"), sep = "\t", row.names = F, quote = F)
    
    for (id in enriched_ids_all) {
        if (id %in% rownames(ego_df)) {
            pvalue_df[id, c] <- ego_df[id, "pvalue"]
            padj_df[id, c] <- ego_df[id, "p.adjust"]
            count_df[id, c] <- ego_df[id, "Count"]
            gene_df[id, c] <- ego_df[id, "geneID"]
        } else {
            pvalue_df[id, c] <- 1
            padj_df[id, c] <- 1
            count_df[id, c] <- 0
            gene_df[id, c] <- NA
        }
    }
}

dir.create(ego_out_dir)
write.table(pvalue_df, paste0(ego_out_dir, "pvalue.txt"), sep = "\t", row.names = F, quote = F)
write.table(padj_df, paste0(ego_out_dir, "padj.txt"), sep = "\t", row.names = F, quote = F)
write.table(count_df, paste0(ego_out_dir, "count.txt"), sep = "\t", row.names = F, quote = F)
write.table(gene_df, paste0(ego_out_dir, "gene.txt"), sep = "\t", row.names = F, quote = F)


## section 2: Generate summarized plot
## dot plot for selected pathway and selected clusters
library(data.table)
library(ggplot2)
library(viridis)

res_list <- list(
    count = read.table(paste0(out_dir, "ClusterProfiler_GO_table/", "count.txt"), header = T, sep = "\t", row.names = "ID"),
    gene = read.table(paste0(out_dir, "ClusterProfiler_GO_table/", "gene.txt"), header = T, sep = "\t", row.names = "ID"),
    padj = read.table(paste0(out_dir, "ClusterProfiler_GO_table/", "padj.txt"), header = T, sep = "\t", row.names = "ID")
)

print(dim(res_list[["count"]])) # make sure all rows are read in

# select top pathways for selected clusters
clusters_selected <- c("cluster_2", "cluster_3", "cluster_7")
names_display <- c("395_1", "395_5", "395_7")
names(names_display) <- clusters_selected

selected_id <- c()
for (c in clusters_selected) {
    top_df <- res_list[["padj"]][order(res_list[["padj"]][[c]], decreasing = F), ][1:5, ] # choose top N pathways
    tmp_id <- rownames(top_df)
    names(tmp_id) <- top_df$Description
    selected_id <- c(selected_id, tmp_id)
}
selected_id <- selected_id[unique(names(selected_id))]

# construct plot data frame
construct_plot_df <- function(res_list, clusters_selected, names_display) {
    padj_df <- res_list[["padj"]]

    plot_df_template <- as.data.frame(matrix(nrow = length(selected_id), ncol = 5))
    colnames(plot_df_template) <- c("ID", "pathway", "cluster", "Nlog10P", "count")

    plot_df_template$ID <- selected_id
    rownames(plot_df_template) <- plot_df_template$ID
    plot_df_template$pathway <- names(selected_id)
    plot_df_template$pathway <- gsub("\\s+-.*", "", plot_df_template$pathway) # remove species name

    plot_df_list <- lapply(clusters_selected, function(x) {
        plot_df_0 <- plot_df_template
        plot_df_0$cluster <- names_display[x]
        for (id in rownames(plot_df_0)) {
            if (id %in% rownames(padj_df)) {
                plot_df_0[id, "Nlog10P"] <- -log10(padj_df[id, x])
                plot_df_0[id, "count"] <- res_list[["count"]][id, x]
            } else {
                # assign 0 if id is not in the result table
                plot_df_0[id, "Nlog10P"] <- 0
                plot_df_0[id, "count"] <- 0
            }
        }
        return(plot_df_0)
    })

    plot_df <- rbindlist(plot_df_list)
    plot_df$pathway <- factor(plot_df$pathway, levels = rev(unique(plot_df$pathway)))

    return(plot_df)
}

plot_df <- construct_plot_df(res_list, clusters_selected, names_display)

# make dot plot
dot_plot <- function(plot_df) {
    p <- ggplot(plot_df, aes(x = cluster, y = pathway)) +
        geom_point(aes(size = count, color = Nlog10P)) +
        scale_color_gradientn(colors = rev(plasma(7)), limits = c(0, 5), oob = scales::squish) +
        scale_size_area(max_size = 5, limits = c(0, 20), breaks = c(5, 10, 20), oob = scales::squish) +
        labs(color = "-log10(P.adjust)") +
        scale_x_discrete(guide = guide_axis(angle = 0, n.dodge = 2)) +
        scale_y_discrete(labels = scales::label_wrap(30)) +
        theme_bw() +
        theme(
            axis.title = element_blank(), panel.grid.minor = element_blank(),
            text = element_text(size = 12),
            axis.text.x = element_text(size = 12),
            plot.margin = margin(5, 20, 5, 20, unit = "pt")
        ) +
        coord_fixed(ratio = 1 / 2)

    return(p)
}

p <- dot_plot(plot_df)

ggsave("top_GO_summary_dot.pdf", plot = p, path = plot_dir)


## section 3: Generate cross-sample summarized plot
## dot plot for selected pathway and selected clusters
library(data.table)
library(ggplot2)
library(viridis)
library(stringr)

out_dir_1 <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_DEG/table/"
out_dir_2 <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395_human_multimodal/cluster_DEG/table/"
plot_dir_1 <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_DEG/plots/"
plot_dir_2 <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395_human_multimodal/cluster_DEG/plots/"

res_list_1 <- list(
    count = read.table(paste0(out_dir_1, "ClusterProfiler_KEGG_table/", "count.txt"), quote="", header = T, sep = "\t", row.names = "ID"),
    gene = read.table(paste0(out_dir_1, "ClusterProfiler_KEGG_table/", "gene.txt"), quote="", header = T, sep = "\t", row.names = "ID"),
    padj = read.table(paste0(out_dir_1, "ClusterProfiler_KEGG_table/", "padj.txt"), quote="", header = T, sep = "\t", row.names = "ID")
)

res_list_2 <- list(
    count = read.table(paste0(out_dir_2, "ClusterProfiler_KEGG_table/", "count.txt"), quote="", header = T, sep = "\t", row.names = "ID"),
    gene = read.table(paste0(out_dir_2, "ClusterProfiler_KEGG_table/", "gene.txt"), quote="", header = T, sep = "\t", row.names = "ID"),
    padj = read.table(paste0(out_dir_2, "ClusterProfiler_KEGG_table/", "padj.txt"), quote="", header = T, sep = "\t", row.names = "ID")
)

# select top pathways for selected clusters across samples
# pairs: 366_2 and 395_1, 366_3 and 395_5, 366_7 and 395_7
cluster_pairs <- list(c("cluster_2", "cluster_1"), c("cluster_3", "cluster_5"), c("cluster_7", "cluster_7"))
clusters_selected <- list(c("cluster_2", "cluster_3", "cluster_7"), c("cluster_1", "cluster_5", "cluster_7"))
names_display <- list(c("366_2", "366_3", "366_7"), c("395_1", "395_5", "395_7"))
names(names_display[[1]]) <- clusters_selected[[1]]
names(names_display[[2]]) <- clusters_selected[[2]]

selected_id <- c()
for (p in cluster_pairs) {
    top_df <- res_list_1[["padj"]][order(res_list_1[["padj"]][[p[1]]], decreasing = F), ][1:5, ]
    tmp_id <- rownames(top_df)
    names(tmp_id) <- top_df$Description
    selected_id <- c(selected_id, tmp_id)
    top_df <- res_list_2[["padj"]][order(res_list_2[["padj"]][[p[2]]], decreasing = F), ][1:5, ]
    tmp_id <- rownames(top_df)
    names(tmp_id) <- top_df$Description
    selected_id <- c(selected_id, tmp_id)
}
selected_id <- selected_id[unique(names(selected_id))]

# construct plot data frame
plot_df_1 <- construct_plot_df(res_list_1, clusters_selected[[1]], names_display[[1]])
plot_df_2 <- construct_plot_df(res_list_2, clusters_selected[[2]], names_display[[2]])

# make dot plot
p1 <- dot_plot(plot_df_1)
p2 <- dot_plot(plot_df_2)

ggsave("cross_sample_top_KEGG_summary_dot_366.pdf", plot = p1, path = plot_dir_1)
ggsave("cross_sample_top_KEGG_summary_dot_395.pdf", plot = p2, path = plot_dir_2)

plot_df_3 <- rbind(plot_df_1, plot_df_2)
plot_df_3$cluster <- factor(
    plot_df_3$cluster,
    rev(c("366_7", "395_7", "366_3", "395_5", "366_2", "395_1"))
)
p3 <- dot_plot(plot_df_3) + theme(plot.margin = unit(c(0, 0, 0, 1), "in"))

ggsave("cross_sample_top_KEGG_summary_dot.pdf", plot = p3, path = plot_dir_1)
