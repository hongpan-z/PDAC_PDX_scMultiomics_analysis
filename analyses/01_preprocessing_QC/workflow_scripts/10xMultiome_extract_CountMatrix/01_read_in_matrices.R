# ============================================================
# Source doc : workflow/10xMultiome_extract_CountMatrix.md
# Section    : read in matrices
# Code block : 1 of 3
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#go to the 'filtered_feature_bc_matrix' directory
library(Matrix)
barcode.path <- "barcodes.tsv"
features.path <- "features.tsv"
matrix.path <- "matrix.mtx"
mat <- readMM(file = matrix.path)
feature.names = read.delim(features.path, 
                           header = FALSE,
                           stringsAsFactors = FALSE)
barcode.names = read.delim(barcode.path, 
                           header = FALSE,
                           stringsAsFactors = FALSE)
colnames(mat) = barcode.names$V1
rownames(mat) = feature.names$V1

