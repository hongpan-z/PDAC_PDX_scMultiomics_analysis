# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : scale the data
# Code block : 6 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
all.genes <- rownames(R395P_mouse)
R395P_mouse <- ScaleData(R395P_mouse, features = all.genes)

