# ============================================================
# Source doc : workflow/10x_scRNA_seurat_marker_profiling.md
# Section    : 1. Marker gene score violin chart
# Code block : 1 of 4
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(Seurat)
library(dplyr)
library(Matrix)

R395M_human<- readRDS("R395M_human.rds")

marker_dir <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/reference_info/defined_gene_list/"
labels <- c("scBasal","scClassical","IC")

RNA.assay <- GetAssay(R395M_human, assay="RNA")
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

score.df$cluster <- Idents(R395M_human)

head(score.df)

sample_size <- table(score.df$cluster)

#Draw the violin plot with ggplot2
library(ggplot2)
library(dplyr)

dir.create("result_plots/marker_profiling")

# Plot
# color or fill
p<-ggplot(score.df, aes(x=cluster, y=scClassical, fill=cluster)) +
geom_violin(trim=FALSE) +
scale_fill_manual(values=c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")) + 
geom_boxplot(width=0.1) +
geom_hline(yintercept=0,color="brown") +
theme(aspect.ratio=1/2)

ggsave("scClassical_marker_atacCluster_violin.pdf",plot=p,path="result_plots/marker_profiling")

p<-ggplot(score.df, aes(x=cluster, y=scBasal, fill=cluster)) +
geom_violin(trim=FALSE) +
scale_fill_manual(values=c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")) + 
geom_boxplot(width=0.1) +
geom_hline(yintercept=0,color="brown") +
theme(aspect.ratio=1/2)

ggsave("scBasal_marker_atacCluster_violin.pdf",plot=p,path="result_plots/marker_profiling")

p<-ggplot(score.df, aes(x=cluster, y=IC, fill=cluster)) +
geom_violin(trim=FALSE) +
scale_fill_manual(values=c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")) + 
geom_boxplot(width=0.1) +
geom_hline(yintercept=0,color="brown") +
theme(aspect.ratio=1/2)

ggsave("IC_marker_atacCluster_violin.pdf",plot=p,path="result_plots/marker_profiling")

