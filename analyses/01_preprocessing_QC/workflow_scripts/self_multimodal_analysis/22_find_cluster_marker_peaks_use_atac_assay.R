# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Find cluster marker peaks (use ATAC assay)
# Code block : 22 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#add cellranger-arc meta data to proj
#this step could be done when creating proj
meta1 <- read.csv("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/per_barcode_metrics.csv")
meta2 <- read.csv("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/per_barcode_metrics.csv")

rownames(meta1) <- paste0("366M_human_", gsub("-","\\.",meta1$barcode))
meta1 <- meta1[which(rownames(meta1)%in%rownames(proj[[]])),]

rownames(meta2) <- paste0("366P_human_", gsub("-","\\.",meta2$barcode))
meta2 <- meta2[which(rownames(meta2)%in%rownames(proj[[]])),]

CRmeta <- rbind(meta1,meta2)[rownames(proj[[]]),]
meta.vct <- CRmeta$atac_peak_region_fragments

proj <- AddMetaData(
  object = proj,
  metadata = meta.vct,
  col.name = 'atac_peak_region_fragments'
)

saveRDS(proj,"multimodal_366_human_combined.rds")

#call marker peaks for each identity
levels(proj@active.ident)

proj@active.assay <- 'ATAC'

DAP <- list()
labels <- levels(proj@active.ident)

for(i in labels){
    print(i)
    DAP[[i]] <- FindMarkers(proj, ident.1 = i, min.pct = 0.05, only.pos = TRUE, test.use = 'LR', latent.vars = 'atac_peak_region_fragments')
    print(nrow(DAP[[i]]))
}

dir.create("cluster_DAP")
setwd("cluster_DAP")

saveRDS(DAP,"pos_DAP_list.rds")

Marker <- list()
for(i in labels){
    print(i)
    df <- DAP[[i]]
    marker <- rownames(df)[which(df$avg_log2FC>log2(1.5) & df$p_val_adj<0.05)]
    print(length(marker))
    Marker[[i]] <- marker
}

for(i in labels){
    if(length(Marker[[i]])==0){
        next
    }
    
    peak.vct <- c()
    for(j in 1:length(Marker[[i]])){
        peak.vct <- c(peak.vct, strsplit(Marker[[i]][j],"-")[[1]])
    }
    
    peak.df <- as.data.frame(matrix(peak.vct,ncol=3,byrow=T))

    write.table(peak.df, paste0("cluster_",i,"_marker_peak_test.bed"), col.names=F, row.names=F, sep="\t", quote=F)
}

