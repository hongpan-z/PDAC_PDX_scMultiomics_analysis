# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Cellranger-arc reanalyze
# Code block : 7 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
barcodes <- read.table("barcodes.tsv",header=F)
barcodes <- barcodes$V1

#directory of corresponding cellranger output
cellranger_dir="/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger_output/395P/outs/"
ref_uniq_barcodes <- read.table(paste0(cellranger_dir,"mm10_uniq_barcodes.txt"),header=F)
ref_uniq_barcodes <- ref_uniq_barcodes$V1
ref_uniq_barcodes <- paste0(ref_uniq_barcodes,"-1")

barcodes_f <- barcodes[which(barcodes%in%ref_uniq_barcodes)]

fsummary <- data.frame(multiomic_barcodes=length(barcodes),ref_unique_transcriptomic_barcodes=length(ref_uniq_barcodes), filtered_barcodes=length(barcodes_f))
fsummary

write.table(fsummary,"barcodes_filtering_summary.txt",sep="\t",quote=F,row.names=F)
write.table(barcodes_f,"barcodes_filtered_mm10.csv",sep=",",quote=F,row.names=F,col.names=F)

