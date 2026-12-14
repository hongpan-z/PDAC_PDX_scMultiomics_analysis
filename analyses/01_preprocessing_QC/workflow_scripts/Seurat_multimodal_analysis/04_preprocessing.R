# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Preprocessing
# Code block : 4 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
proj <- readRDS("multimodal_366_human_combined.rds")
#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(proj) <- "RNA"
proj <- SCTransform(proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

#log normalization for marker finding
DefaultAssay(proj) <- "RNA"
proj <- NormalizeData(proj, normalization.method = "LogNormalize", scale.factor = 10000)

#ATAC-seq preprocessing
# We exclude the first dimension as this is typically correlated with sequencing depth
DefaultAssay(proj) <- "ATAC"
proj <- RunTFIDF(proj)
proj <- FindTopFeatures(proj, min.cutoff = 'q0')
proj <- RunSVD(proj)
proj <- RunUMAP(proj, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

saveRDS(proj,"multimodal_366_human_combined.rds")
