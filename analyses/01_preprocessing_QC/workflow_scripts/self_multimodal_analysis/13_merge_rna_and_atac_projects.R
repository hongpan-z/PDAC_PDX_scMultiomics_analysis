# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Merge RNA and ATAC projects
# Code block : 13 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
proj_RNA[["ATAC"]] <- proj_ATAC[["ATAC"]]

saveRDS(proj_RNA,"multimodal_366_human_combined.rds")
