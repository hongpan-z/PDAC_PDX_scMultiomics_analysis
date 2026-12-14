# ============================================================
# Source     : scripts/trajectory_analysis/230914_dynamic_genes_clusterProfilter_KEGG_reactome.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Supp Fig 3 - Dynamic gene KEGG/Reactome
# ============================================================
# use R/4.2.1 and clusterProfiler/4.6.2
# first create a local version of KEGG.db using KEGG pathways
# downloaded from online
# https://mp.weixin.qq.com/s/k24iLQ9mFFBtEDxQoQGE4g
setwd("/project/zanglab_project/hz9fq/annotations/KEGG")
remotes::install_github("YuLab-SMU/createKEGGdb")
createKEGGdb::create_kegg_db(species = "hsa")
install.packages("KEGG.db_1.0.tar.gz", type = "source")

# start
library(clusterProfiler)
library(org.Hs.eg.db)
library(KEGG.db)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/395_human/")

in_dir <- "tables/dynamic_genes_association_startCluster1/"
out_dir1 <- paste0("tables/KEGG_association_startCluster1/")
dir.create(out_dir1)
out_dir2 <- paste0("tables/REACTOME_association_startCluster1/")
dir.create(out_dir2)
lineage <- "Lineage4"

cluster_df <- read.table(paste0(in_dir, lineage, "_kmedoids_clustering_table.txt"))

cluster_id <- unique(cluster_df$gene_cluster)

search_kegg_organism("hsa", by = "kegg_code")

# qvalueCutoff is the cut off for p.adjust
for (c in cluster_id) {
    print(paste(lineage, c))
    genelist <- rownames(cluster_df)[which(cluster_df$gene_cluster == c)]

    # keytypes(org.Hs.eg.db) # list all supported keytypes

    # enrichKEGG Input ID type can be kegg, ncbi-geneid, ncbi-proteinid or uniprot.
    ids <- bitr(genelist, fromType = "SYMBOL", toType = c("UNIPROT", "ENTREZID"), OrgDb = "org.Hs.eg.db")

    kk <- enrichKEGG(
        gene = unique(ids$ENTREZID),
        organism = "hsa",
        pAdjustMethod = "BH",
        pvalueCutoff = 1, # no cutoff
        qvalueCutoff = 1, # no cutoff
    )

    kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

    out_df <- kk@result

    write.table(out_df,
        paste0(out_dir1, lineage, "_cluster_", c, "_KEGG", ".txt"),
        row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t"
    )
}


# Reactome
library(ReactomePA)

# qvalueCutoff is the cut off for p.adjust
for (c in cluster_id) {
    print(paste(lineage, c))
    genelist <- rownames(cluster_df)[which(cluster_df$gene_cluster == c)]

    # keytypes(org.Hs.eg.db) # list all supported keytypes

    # enrichKEGG Input ID type can be kegg, ncbi-geneid, ncbi-proteinid or uniprot.
    ids <- bitr(genelist, fromType = "SYMBOL", toType = c("UNIPROT", "ENTREZID"), OrgDb = "org.Hs.eg.db")

    x <- enrichPathway(
        gene = unique(ids$ENTREZID),
        organism = "human",
        pAdjustMethod = "BH",
        pvalueCutoff = 1, # no cutoff
        qvalueCutoff = 1, # no cutoff
        readable = TRUE
    )

    out_df <- x@result

    write.table(out_df,
        paste0(out_dir2, lineage, "_cluster_", c, "_reactome", ".txt"),
        row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t"
    )
}
