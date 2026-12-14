# ============================================================
# Source     : scripts/trajectory_analysis/230510_tradeSeq_global.R
# Analysis   : 05_trajectory_analysis
# Manuscript : Methods - tradeSeq global test
# ============================================================
library(Seurat)
library(slingshot)
library(mclust)
library(ggplot2)
library(gridExtra)
library(RColorBrewer)
library(magrittr)
library(tradeSeq) # Identifying temporally dynamic genes
library(pheatmap)
set.seed(2023)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/slingshot_workspace/start_from_embeddings/366_human")
proj <- readRDS("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")
# colors for seurat clusters
pallete <- c("#7ea342", "#c35abc", "#4aab83", "#cf416d", "#678ecd", "#c18c40", "#7a65cb", "#ca5b3f", "#bf7096")
names(pallete) <- 1:9

# get count matrix
counts <- proj@assays$RNA@counts
meta_df <- proj@meta.data

# get slingshot result
sce <- readRDS("sce.rds")
pto <- sce$slingshot

# use highly variable genes found by seurat
# https://github.com/statOmics/tradeSeq/issues/64
DefaultAssay(proj) <- "RNA" # use log normalized RNA
proj <- FindVariableFeatures(proj, selection.method = "vst", nfeatures = 2000)
variable_genes <- VariableFeatures(proj)
# saveRDS(proj, "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")

# fit negative binomial GAM
evaluateK(counts = counts[variable_genes, ], sds = pto, nGenes = 100) # evaluate number of knots

sce <- fitGAM(sce, genes = variable_genes, nknots = 8)
saveRDS(sce, "sce.rds")

sce <- readRDS("sce.rds")
