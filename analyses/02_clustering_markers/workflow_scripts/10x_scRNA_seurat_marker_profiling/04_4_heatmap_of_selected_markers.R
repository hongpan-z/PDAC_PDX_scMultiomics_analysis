# ============================================================
# Source doc : workflow/10x_scRNA_seurat_marker_profiling.md
# Section    : 4. Heatmap of selected markers
# Code block : 4 of 4
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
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

