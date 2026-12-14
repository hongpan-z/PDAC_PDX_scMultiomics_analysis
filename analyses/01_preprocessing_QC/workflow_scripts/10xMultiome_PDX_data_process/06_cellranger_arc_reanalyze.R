# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Cellranger-arc reanalyze
# Code block : 6 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(rhdf5)
h5ls("molecule_info.h5")

barcode_info <- h5read("molecule_info.h5","/barcode_info")
barcodes <- h5read("molecule_info.h5","/barcodes")

barcode_info$genomes

#1st column is barcode id (0-based index)
#3rd column indicates genome the barcode assigned to
pf.mtx <- t(barcode_info$pass_filter)

tablesum <- table(pf.mtx[,1])
genome_uniq_id <- names(tablesum)[which(tablesum==1)]

genome_uniq_pf.mtx <- pf.mtx[which(pf.mtx[,1]%in%genome_uniq_id),]

GRCh38_uniq_barcodes <- barcodes[genome_uniq_pf.mtx[which(genome_uniq_pf.mtx[,3]==0),1]+1]
mm10_uniq_barcodes <- barcodes[genome_uniq_pf.mtx[which(genome_uniq_pf.mtx[,3]==1),1]+1]

length(GRCh38_uniq_barcodes)
length(mm10_uniq_barcodes)

write.table(GRCh38_uniq_barcodes,"GRCh38_uniq_barcodes.txt",quote=F,sep='\t',row.names=F,col.names=F)
write.table(mm10_uniq_barcodes,"mm10_uniq_barcodes.txt",quote=F,sep='\t',row.names=F,col.names=F)
