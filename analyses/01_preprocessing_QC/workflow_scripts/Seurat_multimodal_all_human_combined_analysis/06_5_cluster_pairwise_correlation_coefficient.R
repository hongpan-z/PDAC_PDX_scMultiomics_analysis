# ============================================================
# Source doc : workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md
# Section    : 5. Cluster pairwise correlation coefficient
# Code block : 6 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
exp <- proj@assays$SCT@scale.data

clusters <- proj@meta.data$renamed_clusters
labels <- levels(clusters)

cluster_avg_exp.vct <- c()

for(i in labels){
    cluster_exp <- exp[,which(clusters==i)]
    cluster_avg_exp <- apply(cluster_exp,1,mean)
    cluster_avg_exp.vct <- c(cluster_avg_exp.vct,cluster_avg_exp)
}

cluster_avg_exp.mtx <- matrix(cluster_avg_exp.vct, byrow=F, ncol=length(labels))
cluster_avg_exp.df  <- as.data.frame(cluster_avg_exp.mtx)
rownames(cluster_avg_exp.df) <- rownames(exp)
colnames(cluster_avg_exp.df) <- labels

coef <- matrix(0,nrow=length(labels),ncol=length(labels))
rownames(coef) <- labels
colnames(coef) <- labels

for(i in labels){
    for(j in labels){
        coef[i,j] <- cor(x=cluster_avg_exp.df[,i],y=cluster_avg_exp.df[,j],method="pearson")
    }
}

dir.create("result_plots")

library(pheatmap)

pdf("result_plots/cluster_pairwise_pearson_corrrelation.pdf")
pheatmap(coef,display_numbers = T,fontsize_number = 5)
dev.off()

