# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Preprocessing
# Code block : 4 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
combined.proj <- readRDS("all_mouse_multimodal_combined.rds")
#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(combined.proj) <- "RNA"
combined.proj <- SCTransform(combined.proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

#log normalization for marker finding
DefaultAssay(combined.proj) <- "RNA"
combined.proj <- NormalizeData(combined.proj, normalization.method = "LogNormalize", scale.factor = 10000)

#ATAC-seq preprocessing
# We exclude the first dimension as this is typically correlated with sequencing depth
DefaultAssay(combined.proj) <- "ATAC"
combined.proj <- RunTFIDF(combined.proj)
combined.proj <- FindTopFeatures(combined.proj, min.cutoff = 'q0')
combined.proj <- RunSVD(combined.proj)
combined.proj <- RunUMAP(combined.proj, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")
