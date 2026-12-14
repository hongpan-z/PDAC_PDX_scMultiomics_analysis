### 1. Marker gene score violin chart

```R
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

```

### 2. Marker gene score UMAP scatter plot

```R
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

```

### 3. Heatmap of all markers

```R
library(Seurat)
library(dplyr)
library(Matrix)

R395P_human <- readRDS("R395P_human.rds")
R395P_human <- SetIdent(R395P_human, value = "renamed_clusters")

marker_dir <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/reference_info/defined_gene_list/"
labels <- c("scBasal","scClassical","IC")

RNA.assay <- GetAssay(R395P_human, assay="RNA")
exp.norm <- RNA.assay@scale.data

#construct marker gene matrix
#construct score matrix
score.vct <- c()
marker.vct <- c()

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
    marker.vct <- c(marker.vct, markers)
}

score.mtx <- matrix(score.vct,nrow=3,byrow=T)

rownames(score.mtx) <- labels
colnames(score.mtx) <- colnames(exp.norm)
score.df <- as.data.frame(t(score.mtx))

score.df$cluster <- Idents(R395P_human)

score.df$relative <- score.df$scBasal-score.df$scClassical

#order by relative score
score.df <- score.df[order(score.df$relative,decreasing=T),]

#use the same cell order to construct expression matrix
marker.mtx <- exp.norm[marker.vct,rownames(score.df)]

#get limit
exp.vct <- as.vector(marker.mtx)
upper <- quantile(exp.vct,0.95)
print(upper)
lower <- quantile(exp.vct,0.05)
print(lower)

upper <- max(upper,abs(lower))
lower <- -upper

#draw heatmap
library(pheatmap)

cluster.df <- data.frame(cluster=score.df$cluster)
rownames(cluster.df) <- rownames(score.df)

annotation_pal = c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")
colors = annotation_pal[1:length(unique(score.df$cluster))]
names(colors) <- 1:length(unique(score.df$cluster))
colors_list = list(cluster=colors)


png("result_plots/marker_gene_score_heatmap.png", width=3500,height=2000, res=315, pointsize=12)
#pdf("result_plots/marker_gene_score_heatmap.pdf", width=7,height=5)
pheatmap(marker.mtx, 
         breaks = seq(lower,upper,length.out=99), 
         color = heatmaply::cool_warm(100),
         cluster_rows = F,
         cluster_cols = F,
         annotation_col = cluster.df,
         annotation_colors = colors_list,
         legend = T,
         show_rownames = F,
         show_colnames = F,
         gaps_row=c(30,60),
        )
dev.off()

```

### 4. Heatmap of selected markers

```R
library(Seurat)
library(dplyr)
library(Matrix)

R395P_human <- readRDS("R395P_human.rds")
R395P_human <- SetIdent(R395P_human, value = "renamed_clusters")

marker_dir <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/reference_info/defined_gene_list/"
labels <- c("scBasal","scClassical","IC")

RNA.assay <- GetAssay(R395P_human, assay="RNA")
exp.count <- RNA.assay@counts
exp.norm <- RNA.assay@scale.data

#construct marker gene matrix
#construct score matrix
score.vct <- c()
marker.vct <- c()
marker_counts <- c()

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
    
    #only select genes with count in more than 5% cells
    count.mtx <- exp.count[markers,]
    to_maintain <- c()
    for(g in rownames(count.mtx)){
        if(sum(count.mtx[g,]>0) > floor(ncol(count.mtx)*0.05)){
            to_maintain <- c(to_maintain,g)
        }
    }
    
    length(to_maintain)
    #length(setdiff(markers,to_maintain))

    marker.vct <- c(marker.vct, to_maintain)
    marker_counts <- c(marker_counts,length(to_maintain))
}

score.mtx <- matrix(score.vct,nrow=3,byrow=T)

rownames(score.mtx) <- labels
colnames(score.mtx) <- colnames(exp.norm)
score.df <- as.data.frame(t(score.mtx))

score.df$cluster <- Idents(R395P_human)

score.df$relative <- score.df$scBasal-score.df$scClassical

#order by relative score
score.df <- score.df[order(score.df$relative,decreasing=T),]

for(i in rownames(count.mtx)){
    sum(count.mtx[i,]>0)
}

#use the same cell order to construct expression matrix
marker.mtx <- exp.norm[marker.vct,rownames(score.df)]

#get limit
exp.vct <- as.vector(marker.mtx)
upper <- quantile(exp.vct,0.95)
print(upper)
lower <- quantile(exp.vct,0.05)
print(lower)

upper <- max(upper,abs(lower))
lower <- -upper

#draw heatmap
library(pheatmap)

cluster.df <- data.frame(cluster=score.df$cluster)
rownames(cluster.df) <- rownames(score.df)

annotation_pal = c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")
colors = annotation_pal[1:length(unique(score.df$cluster))]
names(colors) <- 1:length(unique(score.df$cluster))
colors_list = list(cluster=colors)


png("result_plots/selected_marker_gene_score_heatmap.png", width=3500,height=2000, res=315, pointsize=12)
pheatmap(marker.mtx, 
         breaks = seq(lower,upper,length.out=99), 
         color = heatmaply::cool_warm(100),
         cluster_rows = F,
         cluster_cols = F,
         annotation_col = cluster.df,
         annotation_colors = colors_list,
         legend = T,
         show_rownames = F,
         show_colnames = F,
         gaps_row=cumsum(marker_counts)[1:2],
        )
dev.off()

```



