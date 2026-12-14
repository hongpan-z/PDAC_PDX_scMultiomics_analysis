# ============================================================
# Source     : scripts/220624_cluster_pairwise_expression_correlation.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2A - Pearson correlation
# ============================================================
setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_multimodal_combined")

library(Seurat)

combined.proj <- readRDS("all_human_multimodal_combined.rds")

exp <- combined.proj@assays$SCT@scale.data

clusters <- combined.proj@meta.data$renamed_clusters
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

# histograms
library(ggplot2)

# 366
clusters_366 <- grep("366", rownames(coef), value = T)
sub_coef <- coef[clusters_366, clusters_366]

coef_vec_1 <- c()
for(i in 1:(nrow(sub_coef)-1)){
    coef_vec_1 <- c(coef_vec_1, sub_coef[i, (i+1):ncol(sub_coef)])
}
coef_vec_1 <- unname(coef_vec_1)

# 395
clusters_395 <- grep("395", rownames(coef), value = T)
sub_coef <- coef[clusters_395, clusters_395]

coef_vec_2 <- c()
for(i in 1:(nrow(sub_coef)-1)){
    coef_vec_2 <- c(coef_vec_2, sub_coef[i, (i+1):ncol(sub_coef)])
}
coef_vec_2 <- unname(coef_vec_2)

# cross_sample
sub_coef <- coef[clusters_366, clusters_395]

coef_vec_3 <- c()
for(i in 1:nrow(sub_coef)){
    coef_vec_3 <- c(coef_vec_3, sub_coef[i, 1:ncol(sub_coef)])
}
coef_vec_3 <- unname(coef_vec_3)

plot_df <- data.frame(
    coef = c(coef_vec_1, coef_vec_2, coef_vec_3),
    treatment = c(
        rep("within 366", length(coef_vec_1)),
        rep("within 395", length(coef_vec_2)),
        rep("cross_sample", length(coef_vec_3))
    )
)

df_used <- plot_df[which(plot_df$treatment == "within 366"), ]
p1 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="#0073C2FF", binwidth = 0.02)+
    xlim(-0.6, 0.75) +
    xlab("Pearson Correlation") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )

df_used <- plot_df[which(plot_df$treatment == "within 395"), ]
p2 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="#EFC000FF", binwidth = 0.02)+
    xlim(-0.6, 0.75) +
    xlab("Pearson Correlation") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )


df_used <- plot_df[which(plot_df$treatment == "cross_sample"), ]
p3 <- ggplot(df_used, aes(x=coef)) +
    geom_histogram(fill="purple", binwidth = 0.02)+
    xlim(-0.6, 0.75) +
    xlab("Pearson Correlation") +
    theme_bw() +
    theme(
        aspect.ratio=1/2,
        legend.position="right",
        text = element_text(size = 20),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank()
    )

ggsave("cor_histogram_366.pdf", p1, path = "result_plots")
ggsave("cor_histogram_395.pdf", p2, path = "result_plots")
ggsave("cor_histogram_cross_samples.pdf", p3, path = "result_plots")
