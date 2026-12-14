# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : normalize the data
# Code block : 4 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_human <- NormalizeData(R366M_human, normalization.method = "LogNormalize", scale.factor = 10000)
