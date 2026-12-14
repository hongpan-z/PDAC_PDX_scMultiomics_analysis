# ============================================================
# Source     : scripts/220602_functional_enrichment_singature_gene.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2B-C, Supp Fig 3 - Functional enrichment signature genes
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220602_clusterProfiler_singature_gene_395.R
# Branch overrides: setwd/readRDS -> 395_human_multimodal; add library(stringr); scale_y_discrete(labels=function(x) str_wrap(x,width=35)); plot titles 395.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")
hs <- org.Hs.eg.db

genefiles <- list.files("cluster_DEG")[which(grepl("genelist", list.files("cluster_DEG")))]

clusternames <- regmatches(genefiles, regexpr("(?<=cluster_)\\d+", genefiles, perl = TRUE))

Eid_li <- list()

for (c in clusternames) {
    res <- tryCatch(
        {
            gene_list <- read.table(paste0("cluster_DEG/cluster_", c, "_marker_genelist.txt"), header = F)$V1
        },
        error = function(e) {
            return(NULL)
        }
    )

    if (is.null(res)) {
        next
    }

    tmptable <- select(hs, keys = gene_list, columns = c("ENTREZID", "SYMBOL"), keytype = "SYMBOL")
    Eid_list <- tmptable$ENTREZID[!is.na(tmptable$ENTREZID)]
    Eid_li[[c]] <- Eid_list
}

dir.create("result_plots/functional_enrichment")

# KEGG
for (c in names(Eid_li)) {
    print(c)

    kk <- enrichKEGG(
        gene = Eid_li[[c]],
        organism = "hsa",
        pvalueCutoff = 0.05
    )

    if (nrow(kk) == 0) {
        print(paste0(c, " no enriched pathway"))
        next
    }

    p1 <- dotplot(kk, showCategory = 20) + ggtitle(paste0("KEGG for 366 c", c))

    ggsave(paste0("366_c", c, "_KEGG.pdf"), plot = p1, path = "result_plots/functional_enrichment")
}


# GO
for (c in names(Eid_li)) {
    print(c)

    ego <- enrichGO(
        gene = Eid_li[[c]],
        OrgDb = org.Hs.eg.db,
        ont = "ALL",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        readable = TRUE
    )

    if (nrow(ego) == 0) {
        print(paste0(c, " no enriched pathway"))
        next
    }

    p2 <- dotplot(ego, showCategory = 20) + ggtitle(paste0("GO for 366 c", c))

    ggsave(paste0("366_c", c, "_GO.pdf"), plot = p2, path = "result_plots/functional_enrichment")
}

# KEGG summerized table
# this table includes all the KEGG terms enriched for any cluster and p.adjust value of all
# GO summerized table
# this table includes all the GO terms enriched for any cluster and p.adjust value of all
KEGG_list <- list()
ekegg_id.li <- list()
ekegg_id.collect <- c()
ekegg_description.collect <- c()

for (c in names(Eid_li)) {
    print(c)

    allkegg <- enrichKEGG(
        gene = Eid_li[[c]],
        organism = "hsa",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 0.2
    )

    allkegg <- setReadable(allkegg, "org.Hs.eg.db", keyType = "ENTREZID")

    keggdf <- allkegg@result
    print(nrow(keggdf))

    ekegg_id <- keggdf$ID[which(keggdf$pvalue < 0.05 & keggdf$p.adjust < 0.05 & keggdf$qvalue < 0.2)]
    print(length(ekegg_id))

    ekegg_id.collect <- c(ekegg_id.collect, ekegg_id)
    ekegg_description.collect <- c(ekegg_description.collect, keggdf$Description[which(keggdf$pvalue < 0.05 & keggdf$p.adjust < 0.05 & keggdf$qvalue < 0.2)])

    KEGG_list[[c]] <- keggdf
    ekegg_id.li[[c]] <- ekegg_id
}

ekegg_id.collect <- unique(ekegg_id.collect)
ekegg_description.collect <- unique(ekegg_description.collect)

p.adj.df <- as.data.frame(matrix("null", nrow = length(ekegg_id.collect), ncol = (length(Eid_li) + 2)))
colnames(p.adj.df) <- c("ID", "Description", names(Eid_li))
rownames(p.adj.df) <- ekegg_id.collect
p.adj.df$Description <- ekegg_description.collect
p.adj.df$ID <- ekegg_id.collect

gene.df <- p.adj.df
count.df <- p.adj.df

for (c in names(Eid_li)) {
    keggdf <- KEGG_list[[c]]
    id.use <- rownames(keggdf)[which(rownames(keggdf) %in% rownames(p.adj.df))]

    for (id in id.use) {
        p.adj.df[id, c] <- keggdf[id, "p.adjust"]
        count.df[id, c] <- keggdf[id, "Count"]
        gene.df[id, c] <- keggdf[id, "geneID"]
    }
}

dir.create("cluster_DEG/clusterprofiler_KEGG_table")

write.table(p.adj.df, "cluster_DEG/clusterprofiler_KEGG_table/padj.txt", sep = "\t", row.names = F, quote = F)

write.table(count.df, "cluster_DEG/clusterprofiler_KEGG_table/count.txt", sep = "\t", row.names = F, quote = F)

write.table(gene.df, "cluster_DEG/clusterprofiler_KEGG_table/gene.txt", sep = "\t", row.names = F, quote = F)


# GO summerized table
# this table includes all the GO terms enriched for any cluster and p.adjust value of all
GO_list <- list()
ego_id.li <- list()
ego_id.collect <- c()
ego_description.collect <- c()

for (c in names(Eid_li)) {
    print(c)

    allgo <- enrichGO(
        gene = Eid_li[[c]],
        OrgDb = org.Hs.eg.db,
        ont = "ALL",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 0.2,
        readable = TRUE
    )

    godf <- allgo@result
    print(nrow(godf))

    ego_id <- godf$ID[which(godf$pvalue < 0.05 & godf$p.adjust < 0.05 & godf$qvalue < 0.2)]
    print(length(ego_id))

    ego_id.collect <- c(ego_id.collect, ego_id)
    ego_description.collect <- c(ego_description.collect, godf$Description[which(godf$pvalue < 0.05 & godf$p.adjust < 0.05 & godf$qvalue < 0.2)])

    GO_list[[c]] <- godf
    ego_id.li[[c]] <- ego_id
}

ego_id.collect <- unique(ego_id.collect)
ego_description.collect <- unique(ego_description.collect)

p.adj.df <- as.data.frame(matrix("null", nrow = length(ego_id.collect), ncol = (length(Eid_li) + 2)))
colnames(p.adj.df) <- c("ID", "Description", names(Eid_li))
rownames(p.adj.df) <- ego_id.collect
p.adj.df$Description <- ego_description.collect
p.adj.df$ID <- ego_id.collect

gene.df <- p.adj.df
count.df <- p.adj.df

for (c in names(Eid_li)) {
    godf <- GO_list[[c]]
    id.use <- rownames(godf)[which(rownames(godf) %in% rownames(p.adj.df))]

    for (id in id.use) {
        p.adj.df[id, c] <- godf[id, "p.adjust"]
        count.df[id, c] <- godf[id, "Count"]
        gene.df[id, c] <- godf[id, "geneID"]
    }
}

dir.create("cluster_DEG/clusterprofiler_GO_table")

write.table(p.adj.df, "cluster_DEG/clusterprofiler_GO_table/padj.txt", sep = "\t", row.names = F, quote = F)

write.table(count.df, "cluster_DEG/clusterprofiler_GO_table/count.txt", sep = "\t", row.names = F, quote = F)

write.table(gene.df, "cluster_DEG/clusterprofiler_GO_table/gene.txt", sep = "\t", row.names = F, quote = F)
