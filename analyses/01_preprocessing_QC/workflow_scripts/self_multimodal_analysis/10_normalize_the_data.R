# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : normalize the data
# Code block : 10 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_human <- NormalizeData(R366M_human, normalization.method = "LogNormalize", scale.factor = 10000)
