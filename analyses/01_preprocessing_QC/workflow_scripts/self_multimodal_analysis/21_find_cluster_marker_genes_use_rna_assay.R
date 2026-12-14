# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Find cluster marker genes (use RNA assay)
# Code block : 21 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
levels(proj@active.ident)

#call marker genes for each identity
proj@active.assay = "RNA"

DEG <- list()
labels <- levels(proj@active.ident)
for(i in labels){
    print(i)
    DEG[[i]] <- FindMarkers(proj, ident.1 = i, min.pct = 0.25, only.pos = TRUE)
}

dir.create("cluster_DEG")
setwd("cluster_DEG")

saveRDS(DEG,"pos_DEG_list.rds")
#DEG <- readRDS("pos_DEG_list.rds")

Marker <- list()
for(i in labels){
    print(i)
    df <- DEG[[i]]
    marker <- rownames(df)[which(df$avg_log2FC>log2(1.5) & df$p_val_adj<0.05)]
    print(length(marker))
    Marker[[i]] <- marker
}

for(i in labels){
    write.table(Marker[[i]], paste0("cluster_",i,"_marker_genelist.txt"), col.names=F, row.names=F, sep="\t", quote=F)
    Marker.tab <- DEG[[i]][Marker[[i]],c(2,5)]
    Marker.tab$symbol <- rownames(Marker.tab)
    Marker.tab <- Marker.tab[,c(3,1,2)]
    write.table(Marker.tab, paste0("cluster_",i,"_marker_genetable.txt"), col.names=T, row.names=T, sep="\t", quote=F)
}

