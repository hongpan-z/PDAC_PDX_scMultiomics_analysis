# ============================================================
# Source doc : workflow/Seurat_RNA_multi_projects_combined_analysis.md
# Section    : 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap
# Code block : 6 of 7
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_combined")

library(Seurat)

combined.proj <- readRDS("all_human_combined.rds")
clusters <- combined.proj@meta.data$renamed_clusters

labels <- levels(clusters)

signature <- list()

for(i in labels){
    sampleID <- strsplit(i,"_")[[1]][1]
    cID <- strsplit(i,"_")[[1]][2]
    
    flag <- tryCatch({
        df <- read.table(paste0("../", sampleID, "_human/cluster_DEG/cluster_", cID, "_marker_genelist.txt"))}, 
             #process the exception that the file is empty
             error = function(e){
                 print(paste0(i," : ",0))
                 signature[[i]] <- c()
                 return(0)
             })
    
    if(flag != 0){
        print(paste0(i," : ",nrow(df)))
        signature[[i]] <- df$V1
    } 
}

Jaccard <- matrix(0,nrow=length(labels),ncol=length(labels))
rownames(Jaccard) <- labels
colnames(Jaccard) <- labels

for(i in labels){
    for(j in labels){
        intersection <- intersect(signature[[i]],signature[[j]])
        union <- union(signature[[i]],signature[[j]])
        Jaccard[i,j] <- length(intersection)/length(union)
    }
}

library(pheatmap)

pdf("result_plots/cluster_pairwise_JaccardIndex.pdf")
pheatmap(Jaccard, display_numbers = T, number_format = "%.2f", fontsize_number = 5)
dev.off()


#############Venn plot
vipclusters <- c("395M_5","395P_6","366M_7","366P_4")

library(VennDiagram)
library(grid)

pdf("result_plots/vip_clusters_venn.pdf")
grid <- venn.diagram(
    x = list(signature[["395M_5"]], signature[["395P_6"]], signature[["366M_7"]], signature[["366P_4"]]),
    category.names = c("395M_5" , "395P_6" , "366M_7" , "366P_4"),
    output=T,
    filename=NULL
)
grid.draw(grid)
dev.off()

#write out intersection of 4 clusters
core_int<- intersect(intersect(signature[["395M_5"]], signature[["395P_6"]]), intersect(signature[["366M_7"]], signature[["366P_4"]]))

dir.create("gene_list")
write.table(core_int, "gene_list/4vip_cluster_signature.txt", row.names=F, col.names=F, sep="\t", quote=F)


