# ============================================================
# Source doc : workflow/Seurat_RNA_multi_projects_combined_analysis.md
# Section    : 2. Normalization, scale and UMAP
# Code block : 2 of 7
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
set.seed(1)

#normalize
combined.proj <- NormalizeData(combined.proj, normalization.method = "LogNormalize", scale.factor = 10000)

#Identification of highly variable features
combined.proj <- FindVariableFeatures(combined.proj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(combined.proj), 10)

# plot variable features with and without labels
dir.create("QC_plots")
pdf("QC_plots/variableFeatures.pdf")
plot1 <- VariableFeaturePlot(combined.proj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
print(plot1)
print(plot2)
dev.off()

#scale the data
all.genes <- rownames(combined.proj)
combined.proj <- ScaleData(combined.proj, features = all.genes)

#dimensional reduction
combined.proj <- RunPCA(combined.proj, features = VariableFeatures(object = combined.proj))

#approximate dimensionality estimate
pdf("QC_plots/Elbow.pdf")
ElbowPlot(combined.proj,ndims = 20)
dev.off()

#umap
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
combined.proj <- RunUMAP(combined.proj, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

#umap
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
combined.proj <- RunUMAP(combined.proj, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

pdf("result_plots/UMAP.pdf")
DimPlot(combined.proj, reduction = "umap")
dev.off()

