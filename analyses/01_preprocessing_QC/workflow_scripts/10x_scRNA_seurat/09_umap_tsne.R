# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : UMAP / tSNE
# Code block : 9 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
R395P_mouse <- RunUMAP(R395P_mouse, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

pdf("result_plots/UMAP.pdf")
DimPlot(R395P_mouse, reduction = "umap")
dev.off()

saveRDS(R395P_mouse,"R395P_mouse.rds")
