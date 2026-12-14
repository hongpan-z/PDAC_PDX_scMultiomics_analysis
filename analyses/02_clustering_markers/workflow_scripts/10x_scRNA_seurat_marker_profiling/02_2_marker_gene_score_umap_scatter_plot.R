# ============================================================
# Source doc : workflow/10x_scRNA_seurat_marker_profiling.md
# Section    : 2. Marker gene score UMAP scatter plot
# Code block : 2 of 4
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(dplyr)
library(Matrix)

R366P_human <- readRDS("R366P_human.rds")

library(ggplot2)

marker_dir <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/reference_info/defined_gene_list/"
labels <- c("scBasal","scClassical","IC")

RNA.assay <- GetAssay(R366P_human, assay="RNA")
exp.norm <- RNA.assay@scale.data

#construct score matrix
score.vct <- c()

for(l in labels){
    markers <- read.table(paste0(marker_dir,l,".txt"),header=F)
    markers <- markers$V1
    
    if(all(markers%in%rownames(exp.norm))){
        print(paste0("All genes in ",l," list exist"))
    }else{
        print(l)
        output <- markers%in%rownames(exp.norm)
        names(output) <- markers
        print(output)
        break
    }
    
    exp.norm.markers <- exp.norm[markers,]
    score.vct <- c(score.vct,apply(exp.norm.markers,2,mean))
}

score.mtx <- matrix(score.vct,nrow=3,byrow=T)

rownames(score.mtx) <- labels
colnames(score.mtx) <- colnames(exp.norm)
score.df <- as.data.frame(t(score.mtx))

#get UMAP embeddings from seurat project
#umap <- R366P_human@reductions$umap@cell.embeddings
#umap <- as.data.frame(umap)

##get UMAP embeddings from scATAC
umap <- read.delim("366P_human_ATAC_umap_Embeddings_mod.txt",sep="\t",header=T,row.names=1)

plot.df <- cbind(umap,score.df)

#draw the plot for scClassical, scBasal and IC
library(ggplot2)

#limits of squishing range
upper <- quantile(plot.df$IC,0.95)
lower <- quantile(plot.df$IC,0.05)
#ggplot scatter plot
p <- ggplot(plot.df, aes(x=UMAP_1, y=UMAP_2, color=IC)) + geom_point() +
scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limits = c(lower, upper), oob=scales::squish) +
theme(aspect.ratio=1)

ggsave("IC_score_atacCluster_UMAP.pdf",plot=p,path="result_plots/marker_profiling")

#limits of squishing range
upper <- quantile(plot.df$scBasal,0.95)
lower <- quantile(plot.df$scBasal,0.05)
#ggplot scatter plot
p <- ggplot(plot.df, aes(x=UMAP_1, y=UMAP_2, color=scBasal)) + geom_point() +
scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limits = c(lower, upper), oob=scales::squish) +
theme(aspect.ratio=1)

ggsave("scBasal_score_atacCluster_UMAP.pdf",plot=p,path="result_plots/marker_profiling")

#limits of squishing range
upper <- quantile(plot.df$scClassical,0.95)
lower <- quantile(plot.df$scClassical,0.05)
#ggplot scatter plot
p <- ggplot(plot.df, aes(x=UMAP_1, y=UMAP_2, color=scClassical)) + geom_point() +
scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limits = c(lower, upper), oob=scales::squish) +
theme(aspect.ratio=1)

ggsave("scClassical_score_atacCluster_UMAP.pdf",plot=p,path="result_plots/marker_profiling")

