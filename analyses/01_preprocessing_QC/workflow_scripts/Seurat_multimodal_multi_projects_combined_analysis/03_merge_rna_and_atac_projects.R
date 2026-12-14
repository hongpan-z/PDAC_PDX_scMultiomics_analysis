# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Merge RNA and ATAC projects
# Code block : 3 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
combined.proj[["ATAC"]] <- proj_ATAC[["ATAC"]]

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")

