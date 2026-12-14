## 1. combine all projects as one

```R
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_combined")
library(Seurat)

R366M_human <- readRDS("../366M_human/R366M_human.rds")
R366P_human <- readRDS("../366P_human/R366P_human.rds")
R395M_human <- readRDS("../395M_human/R395M_human.rds")
R395P_human <- readRDS("../395P_human/R395P_human.rds")

#By default, merge() will combine the Seurat objects based on the raw count matrices, erasing any previously normalized and scaled data matrices. 
combined.proj <- merge(x = R366M_human, y = c(R366P_human,R395M_human,R395P_human), add.cell.ids = c("366M_human", "366P_human","395M_human","395P_human"), project = "all_human_combined")

saveRDS(combined.proj,"all_human_combined.rds")
#combined.proj <- readRDS("all_human_combined.rds")
```

## 2. Normalization, scale and UMAP

```R
set.seed(1)

#normalize
combined.proj <- NormalizeData(combined.proj, normalization.method = "LogNormalize", scale.factor = 10000)

#Identification of highly variable features
combined.proj <- FindVariableFeatures(combined.proj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(combined.proj), 10)

# plot variable features with and without labels
dir.create("QC_plots")
pdf("QC_plots/variableFeatures.pdf")
plot1 <- VariableFeaturePlot(combined.proj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
print(plot1)
print(plot2)
dev.off()

#scale the data
all.genes <- rownames(combined.proj)
combined.proj <- ScaleData(combined.proj, features = all.genes)

#dimensional reduction
combined.proj <- RunPCA(combined.proj, features = VariableFeatures(object = combined.proj))

#approximate dimensionality estimate
pdf("QC_plots/Elbow.pdf")
ElbowPlot(combined.proj,ndims = 20)
dev.off()

#umap
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
combined.proj <- RunUMAP(combined.proj, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

#umap
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
combined.proj <- RunUMAP(combined.proj, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

pdf("result_plots/UMAP.pdf")
DimPlot(combined.proj, reduction = "umap")
dev.off()

```

## 3. UMAP with sources labeled

```R
library(ggplot2)

umap <- as.data.frame(combined.proj@reductions$umap@cell.embeddings)
umap$clusters <- Idents(combined.proj)
umap$sources <- combined.proj@meta.data$orig.ident

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("#9671c3","#69a75f","#cc5366","#be883d")) + 
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")

```

## 4. copy cluster labels

```R
R366M_clusters <- paste0("366M_",R366M_human@meta.data$renamed_clusters)
R366P_clusters <- paste0("366P_",R366P_human@meta.data$renamed_clusters)
R395M_clusters <- paste0("395M_",R395M_human@meta.data$renamed_clusters)
R395P_clusters <- paste0("395P_",R395P_human@meta.data$renamed_clusters)

clusters <- c(R366M_clusters,R366P_clusters,R395M_clusters,R395P_clusters)

clusters <- factor(clusters,levels=names(table(clusters)))

combined.proj <- AddMetaData(combined.proj, metadata=clusters, col.name="renamed_clusters")

saveRDS(combined.proj,"all_human_combined.rds")

```

## 5. Cluster pairwise correlation coefficient

```R
exp <- combined.proj@assays$RNA@scale.data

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

library(pheatmap)

pdf("result_plots/cluster_pairwise_pearson_corrrelation.pdf")
pheatmap(coef,display_numbers = T,fontsize_number = 5)
dev.off()

```

## 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap

```R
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


```

## 7. label specific cluster on UMAP

```R
library(Seurat)
library(ggplot2)

combined.proj <- readRDS("all_human_combined.rds")

umap <- as.data.frame(combined.proj@reductions$umap@cell.embeddings)
highlight.vct <- as.vector(combined.proj@meta.data$renamed_clusters)

#vipclusters <- c("395M_5","395P_6","366M_7","366P_4")
vipclusters <- c("395P_4","366M_4","366P_3")

highlight.vct[which(!highlight.vct %in% vipclusters)] <- "other"
highlight.vct[which(highlight.vct %in% vipclusters)] <- "highlights"

umap$label <- factor(highlight.vct, levels=c("highlights","other"))

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=label)) + geom_point(size=0.5) +
scale_color_manual(values=c("blue","grey")) + 
theme(aspect.ratio=1)

ggsave("highlighted_clusters_UMAP2.pdf",plot=p,path="result_plots")

```

