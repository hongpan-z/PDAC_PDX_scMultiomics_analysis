## Create a scRNA-seq object

```R
#Create an object with RNA-seq data first
#QC has been done using Seurat(RNA-seq) and ArchR(ATAC-seq)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(ggplot2)

setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395_human_multimodal")

path_to_raw_data_1 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_GRCh38/outs/"
raw_counts_1 <-read.table(file=paste0(path_to_raw_data_1,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395M_human/barcodes_passing_both_filters.txt")$V1
barcodes1 <- gsub('-','.',barcodes1)
all(barcodes1%in%colnames(raw_counts_1))

filtered_counts_1 <- raw_counts_1[,barcodes1]

#create seurat object without filtering
proj_RNA_1 <- CreateSeuratObject(counts = filtered_counts_1 , project = "R395M_human")
proj_RNA_1

#second RNA project
path_to_raw_data_2 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_GRCh38/outs/"
raw_counts_2 <-read.table(file=paste0(path_to_raw_data_2,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395P_human/barcodes_passing_both_filters.txt")$V1
barcodes2 <- gsub('-','.',barcodes2)
all(barcodes2%in%colnames(raw_counts_2))

filtered_counts_2 <- raw_counts_2[,barcodes2]

#create seurat object without filtering
proj_RNA_2 <- CreateSeuratObject(counts = filtered_counts_2 , project = "R395P_human")
proj_RNA_2

#merge objects
proj_RNA <- merge(
  x = proj_RNA_1,
  y = list(proj_RNA_2),
  add.cell.ids = c("395M_human", "395P_human")
)

```

## Create chromatin assay

```R
library(hdf5r)
#merge the peak sets of datasets
#read in peak sets
matrix_1 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_GRCh38/outs/filtered_feature_bc_matrix.h5")

atac_counts_1 <- matrix_1$Peaks

matrix_2 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_GRCh38/outs/filtered_feature_bc_matrix.h5")

atac_counts_2 <- matrix_2$Peaks

#map peak coordinates to a data frame
peakregion1.vct <- sapply(rownames(atac_counts_1),function(string){
    split_tmp = strsplit(string,":")[[1]]
    chr = split_tmp[1]
    return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
})

peakregion1.df <- as.data.frame(matrix(peakregion1.vct,ncol=3,byrow=T))
colnames(peakregion1.df) <- c("chr","start","end")

peakregion2.vct <- sapply(rownames(atac_counts_2),function(string){
    split_tmp = strsplit(string,":")[[1]]
    chr = split_tmp[1]
    return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
})

peakregion2.df <- as.data.frame(matrix(peakregion2.vct,ncol=3,byrow=T))
colnames(peakregion2.df) <- c("chr","start","end")

#convert df to gr object
peakregion1.gr <- makeGRangesFromDataFrame(peakregion1.df)
peakregion2.gr <- makeGRangesFromDataFrame(peakregion2.df)

#keep identified chromosomes
chr_keep <- seqlevels(peakregion1.gr)[1:24]
chr_keep
peakregion1.gr <- keepSeqlevels(peakregion1.gr, pruning.mode="coarse", chr_keep)
peakregion2.gr <- keepSeqlevels(peakregion2.gr, pruning.mode="coarse", chr_keep)

#merge peak sets
peakcombined.gr <- reduce(x = c(peakregion1.gr, peakregion2.gr))

#read in filtered bacodes list
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395M_human/barcodes_passing_both_filters.txt")$V1

barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395P_human/barcodes_passing_both_filters.txt")$V1

# create fragment objects
frags1 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_GRCh38/outs/atac_fragments.tsv.gz",
  cells = barcodes1
)

frags2 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_GRCh38/outs/atac_fragments.tsv.gz",
  cells = barcodes2
)

#Quantify peaks in each dataset
peakcount1 <- FeatureMatrix(
  fragments = frags1,
  features = peakcombined.gr,
  cells = barcodes1
)

colnames(peakcount1) <- gsub("-",".",colnames(peakcount1))

peakcount2 <- FeatureMatrix(
  fragments = frags2,
  features = peakcombined.gr,
  cells = barcodes2
)

colnames(peakcount2) <- gsub("-",".",colnames(peakcount2))

#create ATAC-seq assays and objects
proj1_assay <- CreateChromatinAssay(peakcount1, fragments = frags1)
proj1 <- CreateSeuratObject(proj1_assay, assay = "ATAC", project = "A395M_human")

proj2_assay <- CreateChromatinAssay(peakcount2, fragments = frags2)
proj2 <- CreateSeuratObject(proj2_assay, assay = "ATAC", project = "A395P_human")

#merge objects
proj_ATAC <- merge(
  x = proj1,
  y = list(proj2),
  add.cell.ids = c("395M_human", "395P_human")
)

```

## Normalization, scale and UMAP

```R
set.seed(1)

#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(proj) <- "RNA"
proj <- SCTransform(proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

saveRDS(proj,"all_human_multimodal_combined.rds")
```

## 3. UMAP with sources labeled

```R

```

## 4. Copy cluster labels

```R
proj_366 <- readRDS("../366_human_multimodal/multimodal_366_human_combined.rds")
proj_395 <- readRDS("../395_human_multimodal/multimodal_395_human_combined.rds")

P366_clusters <- paste0("366_",proj_366@meta.data$renamed_clusters)
P395_clusters <- paste0("395_",proj_395@meta.data$renamed_clusters)

clusters <- c(P366_clusters,P395_clusters)

order(names(table(clusters)))

clusters <- factor(clusters,levels=names(table(clusters)))

proj <- AddMetaData(proj, metadata=clusters, col.name="renamed_clusters")

saveRDS(proj,"all_human_multimodal_combined.rds")

```

## 5. Cluster pairwise correlation coefficient

```R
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

```

## 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap

```R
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


```

## 7. label specific cluster on UMAP

```R
library(Seurat)
library(ggplot2)

proj <- readRDS("all_human_combined.rds")

umap <- as.data.frame(proj@reductions$umap@cell.embeddings)
highlight.vct <- as.vector(proj@meta.data$renamed_clusters)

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

