# ============================================================
# Source     : scripts/220415_cluster_pairwise_tf_jaccard_index.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Supp Fig 2A - TF Jaccard
# ============================================================
labels <- c(paste0("366_",1:9),paste0("395_",1:12))

signature <- list()

for(i in labels){
    sampleID <- strsplit(i,"_")[[1]][1]
    cID <- strsplit(i,"_")[[1]][2]
    
    flag <- tryCatch({
        df <- read.table(paste0("../", sampleID, "_human_multimodal/cluster_marker_TF/cluster_", cID, "_marker_TF.txt"),header=T)}, 
             #process the exception that the file is empty
             error = function(e){
                 print(paste0(i," : ",0))
                 signature[[i]] <- c()
                 return(0)
             })
    
    if(flag != 0){
        print(paste0(i," : ",length(unique(df$motif.name))))
        signature[[i]] <- unique(df$motif.name)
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

