# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Merge RNA and ATAC projects
# Code block : 3 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
proj_RNA[["ATAC"]] <- proj_ATAC[["ATAC"]]

saveRDS(proj_RNA,"multimodal_366_human_combined.rds")
