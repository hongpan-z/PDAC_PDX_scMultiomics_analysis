# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Inferring doublets
# Code block : 4 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
doubScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search.
  LSIMethod = 1
)

