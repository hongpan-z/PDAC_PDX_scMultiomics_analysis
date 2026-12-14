# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : perform linear dimensional reduction
# Code block : 7 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
R366M_human <- RunPCA(R366M_human, features = VariableFeatures(object = R366M_human))

# NOTE: This process can take a long time for big datasets, comment out for expediency. More
# approximate techniques such as those implemented in ElbowPlot() can be used to reduce
# computation time
R366M_human <- JackStraw(R366M_human, num.replicate = 100, dims = 20)
R366M_human <- ScoreJackStraw(R366M_human, dims = 1:20)

pdf("QC_plots/JackStraw.pdf")
JackStrawPlot(R366M_human, dims = 1:20)
dev.off()

pdf("QC_plots/Elbow.pdf")
ElbowPlot(R366M_human,ndims = 20)
dev.off()

