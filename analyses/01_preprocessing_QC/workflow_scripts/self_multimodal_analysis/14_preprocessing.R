# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Preprocessing
# Code block : 14 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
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
