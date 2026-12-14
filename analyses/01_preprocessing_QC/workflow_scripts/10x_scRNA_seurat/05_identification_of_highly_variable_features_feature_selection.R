# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : Identification of highly variable features (feature selection)
# Code block : 5 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_human <- FindVariableFeatures(R366M_human, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(R366M_human), 10)

# plot variable features with and without labels
pdf("QC_plots/variableFeatures.pdf")
plot1 <- VariableFeaturePlot(R366M_human)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
print(plot1)
print(plot2)
dev.off()

