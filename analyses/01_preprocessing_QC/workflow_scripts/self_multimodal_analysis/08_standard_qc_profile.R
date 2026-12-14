# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : standard QC profile
# Code block : 8 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R395P_mouse[["percent.mt"]] <- PercentageFeatureSet(R395P_mouse, pattern = "^MT-")

pdf("QC_plots/matrixQC1.pdf")
par(mar=c(6,2,6,2))
#mt for mitochondrial counts
VlnPlot(R395P_mouse, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

pdf("QC_plots/matrixQC2.pdf")
plot1 <- FeatureScatter(R395P_mouse, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(R395P_mouse, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
print(plot1)
print(plot2)
dev.off()

#GEX+ATAC data seem to have high mt percentage and features covered
R395P_mouse <- subset(R395P_mouse, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 5)

R395P_mouse
summary(R395P_mouse@meta.data$nCount_RNA)

saveRDS(R395P_mouse,"R395P_mouse.rds")
