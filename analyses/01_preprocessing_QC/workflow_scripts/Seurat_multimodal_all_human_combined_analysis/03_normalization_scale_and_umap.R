# ============================================================
# Source doc : workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md
# Section    : Normalization, scale and UMAP
# Code block : 3 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
set.seed(1)

#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(proj) <- "RNA"
proj <- SCTransform(proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

saveRDS(proj,"all_human_multimodal_combined.rds")
