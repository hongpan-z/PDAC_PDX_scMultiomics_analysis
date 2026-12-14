# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Find marker TFs
# Code block : 14 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#function to convert motif name to gene name
name2Symbol <- function(df, nameCol){
    #process motif name with 'var.x'
    df$gene <- df[,nameCol]
    for(i in 1:nrow(df)){
        if(grepl("\\(var..\\)", df$gene[i])){
            df$gene[i] <- gsub("\\(var..\\)","",df$gene[i])
        }
    }

    #process dimer's motifs
    #for motifs with name like "MAX::MYC", separate it into 2 rows, labeled by "MAX" and "MYC" separately
    i = 1
    count = 0
    while(TRUE){
        if(grepl("::",df$gene[i])){
            gene1 <- strsplit(df$gene[i],"::")[[1]][1]
            gene2 <- strsplit(df$gene[i],"::")[[1]][2]
            df <- rbind(df[1:i,],df[i:nrow(df),])
            df$gene[i] <- gene1
            df$gene[i+1] <- gene2
            count = count+1
        }  
        i = i+1
        if(i > nrow(df)){
            break
        }
    }
    rownames(df) <- 1:nrow(df)
    
    return(df)
}

#get motif-enriched TF for each identity
dir.create("cluster_marker_TF")
for(c in levels(Idents(proj))){
    diff_tfs <- FindMarkers(
        object = proj,
        ident.1 = c,
        only.pos = TRUE,
        mean.fxn = rowMeans,
        fc.name = "avg_diff",
        assay = "chromvar",
    )
    avg_diff.df <- FoldChange(
        object = proj,
        ident.1 = c,
        only.pos = TRUE,
        mean.fxn = rowMeans,
        fc.name = "avg_diff",
        assay = "chromvar",
    )
    top_tfs <- diff_tfs[which(diff_tfs$avg_diff>0.25,diff_tfs$p_val_adj<0.05),c(1,2,5)]
    
    #convert motif ID to motif name
    #if ConvertMotifID reports error, try to use proj["ATAC"] instead of proj
    top_tfs$motif.name <- ConvertMotifID(proj, id = rownames(top_tfs))
    avg_diff.df$motif.name <- ConvertMotifID(proj, id = rownames(avg_diff.df))
    
    top_tfs <- name2Symbol(top_tfs, "motif.name")
    avg_diff.df <- name2Symbol(avg_diff.df, "motif.name")
    avg_diff.df <- avg_diff.df[,c(1,4,5)]
    
    print(paste(c,":",nrow(top_tfs)))
    write.table(top_tfs,paste0("cluster_marker_TF/cluster_",c,"_marker_TF.txt"), row.names=F, col.names=T, quote=F, sep="\t")
    write.table(avg_diff.df,paste0("cluster_marker_TF/cluster_",c,"_All_TF_avg_diff.txt"), row.names=F, col.names=T, quote=F, sep="\t")
}

#Run wilcoxon test on both assays
#select TF with upregulated accessibility and expression
markers_rna <- presto:::wilcoxauc.Seurat(X = proj, group_by = 'renamed_clusters', assay = 'data', seurat_assay = 'SCT')
markers_motifs <- presto:::wilcoxauc.Seurat(X = proj, group_by = 'renamed_clusters', assay = 'data', seurat_assay = 'chromvar')

colnames(markers_rna) <- paste0("RNA.", colnames(markers_rna))
markers_rna$gene <- markers_rna$RNA.feature

motif.names <- markers_motifs$feature
colnames(markers_motifs) <- paste0("motif.", colnames(markers_motifs))

#convert motif ID to motif name
markers_motifs$motif.name <- ConvertMotifID(proj, id = motif.names)
#process motif name with 'var.x'
markers_motifs$gene <- markers_motifs$motif.name
for(i in 1:nrow(markers_motifs)){
    if(grepl("\\(var..\\)", markers_motifs$gene[i])){
        markers_motifs$gene[i] <- gsub("\\(var..\\)","",markers_motifs$gene[i])
    }
}

#process dimer's motifs
#for motifs with name like "MAX::MYC", separate it into 2 rows, labeled by "MAX" and "MYC" separately
i = 1
count = 0
while(TRUE){
    if(grepl("::",markers_motifs$gene[i])){
        gene1 <- strsplit(markers_motifs$gene[i],"::")[[1]][1]
        gene2 <- strsplit(markers_motifs$gene[i],"::")[[1]][2]
        markers_motifs <- rbind(markers_motifs[1:i,],markers_motifs[i:nrow(markers_motifs),])
        markers_motifs$gene[i] <- gene1
        markers_motifs$gene[i+1] <- gene2
        count = count+1
    }  
    i = i+1
    if(i > nrow(markers_motifs)){
        break
    }
}
rownames(markers_motifs) <- 1:nrow(markers_motifs)

#Run wilcoxon test on both assays
#select common enriched TF, order by average AUC
topTFs <- function(celltype, padj.cutoff = 1e-2) {
  ctmarkers_rna <- dplyr::filter(
    markers_rna, RNA.group == celltype, RNA.padj < padj.cutoff, RNA.logFC > 0) %>% 
    arrange(-RNA.auc)
  ctmarkers_motif <- dplyr::filter(
    markers_motifs, motif.group == celltype, motif.padj < padj.cutoff, motif.logFC > 0) %>% 
    arrange(-motif.auc)
  top_tfs <- inner_join(
    x = ctmarkers_rna[, c(11, 6, 7)], 
    y = ctmarkers_motif[, c(1, 11, 12, 6, 7)], by = "gene"
  )
  top_tfs$avg_auc <- (top_tfs$RNA.auc + top_tfs$motif.auc) / 2
  top_tfs <- arrange(top_tfs, -avg_auc)
  return(top_tfs)
}

dir.create("cluster_marker_TF_up_expression")

for(i in levels(Idents(proj))){
    tfs.df <- topTFs(i, padj.cutoff = 0.05)
    print(paste(i,":",nrow(tfs.df)))
    write.table(tfs.df,paste0("cluster_marker_TF/cluster_",i,"_marker_TF.txt"), row.names=F, col.names=T, quote=F, sep="\t")
}

