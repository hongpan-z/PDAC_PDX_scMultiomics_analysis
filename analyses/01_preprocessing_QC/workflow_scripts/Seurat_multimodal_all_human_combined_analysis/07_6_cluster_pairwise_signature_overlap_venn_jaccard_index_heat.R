# ============================================================
# Source doc : workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md
# Section    : 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap
# Code block : 7 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)

clusters <- proj@meta.data$renamed_clusters

labels <- levels(clusters)

signature <- list()

for(i in labels){
    sampleID <- strsplit(i,"_")[[1]][1]
    cID <- strsplit(i,"_")[[1]][2]
    
    flag <- tryCatch({
        df <- read.table(paste0("../", sampleID, "_human_multimodal/cluster_DEG/cluster_", cID, "_marker_genelist.txt"))}, 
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
vipclusters <- c("366_7","395_7")

library(VennDiagram)
library(grid)

pdf("result_plots/vip_clusters_venn.pdf")
grid <- venn.diagram(
    x = list(signature[["366_7"]], signature[["395_7"]]),
    category.names = c("366_7" , "395_7"),
    output=T,
    filename=NULL
)
grid.draw(grid)
dev.off()

#write out intersection of highlighted clusters
core_int<- intersect(signature[["366_7"]], signature[["395_7"]])

dir.create("gene_list")
write.table(core_int, "gene_list/HLclusters_common_signature.txt", row.names=F, col.names=F, sep="\t", quote=F)


