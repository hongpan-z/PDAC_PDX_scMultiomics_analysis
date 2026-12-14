# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : call marker genes
# Code block : 11 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library("Seurat")

setwd("395P_human")

proj <- readRDS("R395P_human.rds")
proj <- SetIdent(proj, value = "renamed_clusters")
saveRDS(proj,"R395P_human.rds")
levels(proj@active.ident)


#call marker genes for each identity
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
}

