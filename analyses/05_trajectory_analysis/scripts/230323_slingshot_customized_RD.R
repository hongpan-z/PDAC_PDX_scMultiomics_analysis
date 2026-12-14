# ============================================================
# Source     : scripts/trajectory_analysis/230323_slingshot_customized_RD.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Fig 3A/F - Slingshot trajectories
# ------------------------------------------------------------
# Collapsed branch: scripts/trajectory_analysis/branches/230323_slingshot_customized_RD_395.R
# Branch overrides: setwd/proj -> 395_human; start_cluster <- 1; 12-color palette; loop for (i in seq_along(metadata(pto)$curves)).
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(Seurat)
library(slingshot)
library(mclust)
library(ggplot2)
library(gridExtra)
library(RColorBrewer)
library(magrittr)
set.seed(2023)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human")
proj <- readRDS("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")
start_cluster <- 2
# colors for seurat clusters
pallete <- c("#7ea342", "#c35abc", "#4aab83", "#cf416d", "#678ecd", "#c18c40", "#7a65cb", "#ca5b3f", "#bf7096")

# get count matrix
counts <- proj@assays$RNA@counts
# create a SingleCellExperiment object
sce <- SingleCellExperiment(assays = List(counts = counts))

# get embeddings
rd <- as.matrix(proj@reductions$wnn.umap@cell.embeddings)
reducedDims(sce) <- SimpleList(UMAP = rd)
meta_df <- proj@meta.data

rd <- as.data.frame(rd) # df for ggplot input
rd$seurat_cluster <- meta_df$renamed_clusters
rd$source <- meta_df$orig.ident

colData(sce)$renamed_clusters <-
    as.integer(meta_df$renamed_clusters) %>%
    setNames(rownames(meta_df))


# color by cluster
p <- ggplot(rd, aes(x = wnnUMAP_1, y = wnnUMAP_2, color = seurat_cluster)) +
    geom_point(size = 0.8) +
    scale_color_manual(values = pallete) +
    theme_bw() +
    theme(aspect.ratio = 1)
ggsave("seurat_cluster_umap.pdf", plot = p, path = "plots")

p <- ggplot(rd, aes(x = wnnUMAP_1, y = wnnUMAP_2, color = source)) +
    geom_point(size = 0.8) +
    scale_color_manual(values = c("navy", "firebrick3")) +
    theme_bw() +
    theme(aspect.ratio = 1)
ggsave("source_umap.pdf", plot = p, path = "plots")


# run slingshot by seurat cluster
sce <- slingshot(
    data = sce,
    clusterLabels = "renamed_clusters",
    reducedDim = "UMAP",
    start.clus = start_cluster
)
# sce <- slingshot(
#     data = rd[, 1:2],
#     clusterLabels = rd[, "seurat_cluster"]
# )

saveRDS(sce, paste0("sce_startCluster", start_cluster, ".rds"))

# extract slingshot original output 'PseudotimeOrdering'
pto <- sce$slingshot

head(assay(pto, "pseudotime"))
metadata(pto)$lineages

# draw the plot with curves
# color by cluster assignment
p <- ggplot(rd, aes(x = wnnUMAP_1, y = wnnUMAP_2)) +
    geom_point(aes(color = seurat_cluster), size = 1, stroke = 0.1) +
    scale_color_manual(values = pallete) +
    labs(color='Cluster') +
    guides(colour = guide_legend(override.aes = list(size=8))) + # change legend point size
    theme_bw() +
    theme(
        aspect.ratio = 1,
        text = element_text(size = 18)
    )

for (i in c(1,2,3,4)) { # seq_along(metadata(pto)$curves)
    curve <- metadata(pto)$curves[[i]]$s %>% as.data.frame()
    if(i == 1){
        p <- p + geom_path(data = curve, linewidth = 1)
    } else {
        p <- p + geom_path(data = curve, linewidth = 0.8, color = "grey50")
    }
}

ggsave(paste0("plots/slingshot_byseuratCluster_startCluster", start_cluster, "_trajectory_umap.pdf"), plot = p)

# color by treatment
rd$loc <- meta_df$orig.ident
rd$loc[which(rd$loc == "R366M_human")] <- "Metastasis"
rd$loc[which(rd$loc == "R366P_human")] <- "Primary"

p <- ggplot(rd, aes(x = wnnUMAP_1, y = wnnUMAP_2)) +
    geom_point(aes(color = loc), size = 1, stroke = 0.1) +
    scale_color_manual(values = c(Primary = "#018571", Metastasis = "#a6611a")) +
    labs(color='') +
    guides(colour = guide_legend(override.aes = list(size=8))) + # change legend point size
    theme_bw() +
    theme(
        aspect.ratio = 1,
        text = element_text(size = 20),
        panel.border = element_rect(linewidth = 1.5)
    )

for (i in c(1,3,4)) { # seq_along(metadata(pto)$curves)
    curve <- metadata(pto)$curves[[i]]$s %>% as.data.frame()
    p <- p + geom_path(data = curve)
}

ggsave(paste0("plots/slingshot_byseuratCluster_startCluster", start_cluster, "_trajectory_umap2.pdf"), plot = p)

# color by pseudotime
p_li <- list()
for (i in seq_along(metadata(pto)$curves)) {
    rd_tmp <- rd
    rd_tmp$pseudotime <- assay(pto, "pseudotime")[, i]
    p <- ggplot(rd_tmp, aes(x = wnnUMAP_1, y = wnnUMAP_2)) +
        geom_point(aes(color = pseudotime), size = 0.8) +
        scale_color_gradientn(colors = brewer.pal(11, "Spectral")[-6]) +
        theme_bw() +
        theme(
            aspect.ratio = 1,
            text = element_text(size = 18),
            legend.title = element_text(size=14),
            legend.text = element_text(size=14)
        )

    curve <- metadata(pto)$curves[[i]]$s %>% as.data.frame()
    p <- p + geom_path(data = curve)
    p_li[[i]] <- p
}

ggsave(
    filename = paste0("plots/slingshot_byseuratCluster_startCluster", start_cluster, "_pseudotime_umap.pdf"),
    plot = marrangeGrob(p_li, nrow = 1, ncol = 1),
)
