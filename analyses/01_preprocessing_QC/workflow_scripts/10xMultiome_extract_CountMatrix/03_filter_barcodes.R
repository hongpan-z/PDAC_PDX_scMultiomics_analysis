# ============================================================
# Source doc : workflow/10xMultiome_extract_CountMatrix.md
# Section    : filter barcodes
# Code block : 3 of 3
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
bc <- read.csv("barcodes_filtered_mm10.csv",header=F)
bc <- bc$V1

exp.mtx.f <- exp.mtx[,bc]

dim(exp.mtx.f)

write.table(exp.mtx.f, "expression_matrix_bcfiltered.txt", row.names=T,col.names=T,quote=F,sep='\t')

