This workflow is based on Seurat Version 4.0.5

## create seurat project

```R
library(Seurat)
library(dplyr)
library(Matrix)

set.seed(1)

#read in hdf5 file
## the 10x hdf5 file contains both data types. 
#inputdata.10x <- Read10X_h5("../data/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5")

# extract RNA and ATAC data
#rna_counts <- inputdata.10x$`Gene Expression`
#atac_counts <- inputdata.10x$Peaks

#read in pre-extracted count matrix
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/"
raw_counts<-read.table(file=paste0(path_to_raw_data,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#create seurat object without filtering
R366M_human <- CreateSeuratObject(counts = raw_counts, project = "R366M_human")

saveRDS(R366M_human,"R366M_human.rds")
#R366M_human<- readRDS("R366M_human.rds")
```

## standard QC profile

```R
R395P_mouse[["percent.mt"]] <- PercentageFeatureSet(R395P_mouse, pattern = "^MT-")

pdf("QC_plots/matrixQC1.pdf")
par(mar=c(6,2,6,2))
#mt for mitochondrial counts
VlnPlot(R395P_mouse, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

pdf("QC_plots/matrixQC2.pdf")
plot1 <- FeatureScatter(R395P_mouse, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(R395P_mouse, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
print(plot1)
print(plot2)
dev.off()

#GEX+ATAC data seem to have high mt percentage and features covered
R395P_mouse <- subset(R395P_mouse, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 5)

R395P_mouse
summary(R395P_mouse@meta.data$nCount_RNA)

saveRDS(R395P_mouse,"R395P_mouse.rds")
```

## second time filtering (simultaneous filter between RNA and ATAC)

```R
library(Seurat)
library(dplyr)
library(Matrix)

R395P_mouse<- readRDS("R395P_mouse.rds")

cellname <- Cells(R395P_mouse)

bc <- gsub("[.]","-",cellname)
length(bc)
write.table(bc,"barcodes_primary_filter.txt",row.names=F,col.names=F,sep="\t",quote=F)

ATAC_bc <- read.table("/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/395P_mouse/barcodes_primary_filter.txt",header=F)
ATAC_bc <- ATAC_bc$V1

bc_pf <- intersect(ATAC_bc,bc)
length(bc_pf)

write.table(bc_pf,"barcodes_passing_both_filters.txt",row.names=F,col.names=F,sep="\t",quote=F)

cellname_pf <- gsub("[-]",".",bc_pf)
R395P_mouse_pf <- subset(R395P_mouse,cells=cellname_pf)

saveRDS(R395P_mouse_pf,"R395P_mouse.rds")

R395P_mouse <- R395P_mouse_pf
```

## normalize the data

```R
R366M_human <- NormalizeData(R366M_human, normalization.method = "LogNormalize", scale.factor = 10000)
```

## Identification of highly variable features (feature selection)

```R
R366M_human <- FindVariableFeatures(R366M_human, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(R366M_human), 10)

# plot variable features with and without labels
pdf("QC_plots/variableFeatures.pdf")
plot1 <- VariableFeaturePlot(R366M_human)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
print(plot1)
print(plot2)
dev.off()

```

## scale the data

```R
all.genes <- rownames(R395P_mouse)
R395P_mouse <- ScaleData(R395P_mouse, features = all.genes)

```

## perform linear dimensional reduction

```R
R366M_human <- RunPCA(R366M_human, features = VariableFeatures(object = R366M_human))

# NOTE: This process can take a long time for big datasets, comment out for expediency. More
# approximate techniques such as those implemented in ElbowPlot() can be used to reduce
# computation time
R366M_human <- JackStraw(R366M_human, num.replicate = 100, dims = 20)
R366M_human <- ScoreJackStraw(R366M_human, dims = 1:20)

pdf("QC_plots/JackStraw.pdf")
JackStrawPlot(R366M_human, dims = 1:20)
dev.off()

pdf("QC_plots/Elbow.pdf")
ElbowPlot(R366M_human,ndims = 20)
dev.off()

```

## cluster the cells

```R
R366M_human <- FindNeighbors(R366M_human, dims = 1:15)
#Optimal resolution often increases for larger datasets. 
R366M_human <- FindClusters(R366M_human, resolution = 0.5)
# Look at cluster IDs of the first 5 cells
head(Idents(R366M_human), 5)

#rename the clusters
clusterCount <- length(levels(R366M_human@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(R366M_human@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
R366M_human <- AddMetaData(R366M_human,renamed_clusters,col.name = "renamed_clusters")
R366M_human <- SetIdent(R366M_human, value = "renamed_clusters")

saveRDS(R366M_human,"R366M_human.rds")
```

## UMAP / tSNE

```R
# If you haven't installed UMAP, you can do so via reticulate::py_install(packages =
# 'umap-learn')
R395P_mouse <- RunUMAP(R395P_mouse, dims = 1:15)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
dir.create("result_plots")

pdf("result_plots/UMAP.pdf")
DimPlot(R395P_mouse, reduction = "umap")
dev.off()

saveRDS(R395P_mouse,"R395P_mouse.rds")
```

## UMAP / tSNE with Rbase

```R
#colnames(mtx)<-gsub('\\.',"-",colnames(mtx))
umapmat<-R366M_human@reductions$umap@cell.embeddings

sevenCol<-c("#8f62ca","#7ea342","#c75d9c","#4aab83","#cc554f","#6b8cce","#c1883f")
color_use<-sevenCol[1:7]
colorV<-color_use[as.numeric(R366M_human@meta.data$seurat_clusters)]

pdf("result_plots/R366M_human_umap_cluster.pdf")
par(mar=c(8,4,6,10))
plot(umapmat,col=colorV,pch=16,cex=0.5)
legend(8,2,legend=levels(R366M_human@meta.data$renamed_clusters),fill=color_use,bty="n",xpd=TRUE)
dev.off()
```

## call marker genes

```R
library("Seurat")

setwd("395P_human")

proj <- readRDS("R395P_human.rds")
proj <- SetIdent(proj, value = "renamed_clusters")
saveRDS(proj,"R395P_human.rds")
levels(proj@active.ident)


#call marker genes for each identity
DEG <- list()
labels <- levels(proj@active.ident)
for(i in labels){
    print(i)
    DEG[[i]] <- FindMarkers(proj, ident.1 = i, min.pct = 0.25, only.pos = TRUE)
}

dir.create("cluster_DEG")
setwd("cluster_DEG")

saveRDS(DEG,"pos_DEG_list.rds")
#DEG <- readRDS("pos_DEG_list.rds")

Marker <- list()
for(i in labels){
    print(i)
    df <- DEG[[i]]
    marker <- rownames(df)[which(df$avg_log2FC>log2(1.5) & df$p_val_adj<0.05)]
    print(length(marker))
    Marker[[i]] <- marker
}

for(i in labels){
    write.table(Marker[[i]], paste0("cluster_",i,"_marker_genelist.txt"), col.names=F, row.names=F, sep="\t", quote=F)
}

```

## scatter plot of top marker genes expression

```R
#use patchwork to assemble plots
#use ggplot2 functions to adjust plot parameters
library(patchwork)

for(i in labels){
    print(i)
    plist <- list()
    for(j in 1:9){
        plist[[j]] <- FeaturePlot(R395P_mouse, features = Marker[[i]][j],reduction="ref.umap", pt.size=0.1)+
        theme(aspect.ratio=1,
              plot.title=element_text(size=10),
              axis.text=element_text(size=8),
              axis.title=element_blank(),
              legend.title=element_text(size=10),
              legend.text=element_text(size=8),
              legend.key.width=unit(10,"pt"))+
        labs(colour = "RNA.norm")
    }
    
    pdf(paste0("result_plots/RNA_marker_UMAP/RNA_marker_UMAP_",i,".pdf"))
    print(patchwork::wrap_plots(plist, ncol=3, byrow=TRUE, guides="keep", tag_level="keep"))
    dev.off()    
}

```

## scatter plot of external marker genes lists

```R
library(ggplot2)

dir.create("result_plots/RNA_marker_UMAP")

marker.scBasal <- c("KRT6A","S100A2","KRT13","KRT17","LY6D","KRT7","KRT5","FAM83A","CD109")
marker.scClassical <- c("LGALS4","CTSE","TFF1","AGR2","TSPAN8","CEACAM6","LYZ","CDH17","TFF2")
marker.IC <- c("VCAM1","MALAT1","IGFBP3","SYNE2","TIMP2","TNFAIP2","NFAT5","SERPINA1","CXCL14")

gene_lists <- list(scBasal=marker.scBasal,
                   scClassical=marker.scClassical,
                   IC=marker.IC)

for(i in c("scBasal","scClassical","IC")){
    print(i)
    plist <- list()
    for(j in 1:9){
        plist[[j]] <- FeaturePlot(R395P_mouse, features = gene_lists[[i]][j],reduction="umap", pt.size=0.1)+
        theme(aspect.ratio=1,
              plot.title=element_text(size=10),
              axis.text=element_text(size=8),
              axis.title=element_blank(),
              legend.title=element_text(size=10),
              legend.text=element_text(size=8),
              legend.key.width=unit(10,"pt"))+
        labs(colour = "RNA.norm")
    }

    pdf(paste0("result_plots/RNA_marker_UMAP/RNA_marker_UMAP_",i,".pdf"))
    print(patchwork::wrap_plots(plist, ncol=3, byrow=TRUE, guides="keep", tag_level="keep"))
    dev.off()
}

```

## import embeddings and cluster from scATAC

```R
library(Seurat)
library(dplyr)
library(Matrix)

R395P_human <- readRDS("R395P_human.rds")

cellnames <- rownames(R395P_human[[]])

ATAC_data <- read.delim("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/395P_human/395P_human_ATAC_umap_Embeddings.txt",header=T,row.names=1,sep="\t")

bc_ATAC <- sapply(rownames(ATAC_data),function(X){
    tmp <- strsplit(X,"#")
    return(tmp[[1]][2])
})

#change cell name format
bc_ATAC <- unname(bc_ATAC)
cellnames_ATAC <- gsub("-",".",bc_ATAC)
rownames(ATAC_data) <- cellnames_ATAC

#reorder ATAC cells according to the order in RNA
ATAC_data <- ATAC_data[cellnames,]

#write in cluter
ATAC_data$Clusters <- factor(ATAC_data$Clusters,levels=c(1:length(unique(ATAC_data$Clusters))))
R395P_human$ATAC_clusters <- ATAC_data$Clusters
R395P_human <- SetIdent(R395P_human, value = "ATAC_clusters")

#store the cell-name-changed embedding table
write.table(ATAC_data,"395P_human_ATAC_umap_Embeddings_mod.txt",row.names=T,col.names=T,quote=F,sep="\t")

saveRDS(R395P_human,"R395P_human.rds")

```

​	
