## Process scATAC-seq with ArchR

### Install ArchR

截止5/29/2020, github上默认的版本有个bug，装最新版的

```R
devtools::install_github(
"GreenleafLab/ArchR",
ref="dev_053120",
repos = BiocManager::repositories()
)
library(ArchR)
ArchR::installExtraPackages()
```

### Set up

```R
library(ArchR)
library(parallel)
set.seed(1)

## Setting default number of Parallel threads
addArchRThreads(threads = 32)
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_GRCh38/outs/"

inputFiles <- paste0(path_to_raw_data,"atac_fragments.tsv.gz")
names(inputFiles)<-c("395M_human_ATAC")

addArchRGenome("hg38")

```

### Creating arrow files

```R
#read in barcode list
bc <- read.csv(paste0(path_to_raw_data,"filtered_feature_bc_matrix/barcodes_filtered_GRCh38.csv"),header=F)
bc <- bc$V1

#read in and calculate GeneScore at the same time
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 4, #Dont set this too high because you can always increase later;4 for human, 3 for mouse
  filterFrags = 1000, 
  addTileMat = TRUE,
  addGeneScoreMat = TRUE,
  validBarcodes = bc
)

ArrowFiles

```

### Inferring doublets

```R
doubScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search.
  LSIMethod = 1
)

```

### Creating an ArchRproject

```R
proj <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "395M_human_ATAC",
  copyArrows = TRUE #This is recommened so that you maintain an unaltered copy for later usage.
)

getAvailableMatrices(proj)

proj <- filterDoublets(ArchRProj = proj)

proj

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
summary(Cdata@listData$nFrags)

#save and load ArchRporject
#To easily save an ArchRProject for later use or for sharing with collaborators, we use the saveArchRProject() function. This copies the current ArchRProject object and all of the Arrow files to a specified directory. If we don’t specify an output directory (as below), saveArchRProject() uses the output directory that we specified upon creation of our ArchRProject. In this case that is the folder “HemeTutorial”.
proj <- saveArchRProject(ArchRProj = proj)
#When we are ready to load this saved ArchRProject we use the loadArchRProject() object and provide the path to the folder containing the saved ArchRProject object.
proj <- loadArchRProject(path = "395M_human_ATAC")
```

### Second time filtering (simultaneous filter between RNA and ATAC)

```R
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellname <- rownames(Cdata)

bc <- sapply(cellname,function(X){
    tmp <- strsplit(X,"#")
    return(tmp[[1]][2])
})

write.table(bc,"barcodes_primary_filter.txt",row.names=F,col.names=F,sep="\t",quote=F)

```

## Process scRNA-seq with Seurat

This workflow is based on Seurat Version 4.0.5

### create seurat project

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

### standard QC profile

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

### second time filtering (simultaneous filter between RNA and ATAC)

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

### normalize the data

```R
R366M_human <- NormalizeData(R366M_human, normalization.method = "LogNormalize", scale.factor = 10000)
```

## Multimodal analysis

*two samples are merged in this section

reference: 

Seurat 4 Vignette [[web site](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.html#wnn-analysis-of-10x-multiome-rna-atac)]

Merging ATAC-seq objects [[web site](https://satijalab.org/signac/articles/merging.html)]

### Create a scRNA-seq object

```R
#Create an object with RNA-seq data first
#QC has been done using Seurat(RNA-seq) and ArchR(ATAC-seq)
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(ggplot2)

setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")

path_to_raw_data_1 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/"
raw_counts_1 <-read.table(file=paste0(path_to_raw_data_1,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt")$V1
barcodes1 <- gsub('-','.',barcodes1)
all(barcodes1%in%colnames(raw_counts_1))

filtered_counts_1 <- raw_counts_1[,barcodes1]

#create seurat object without filtering
#recommend to add cellranger-arc metadata using parameter 'metadata' here
proj_RNA_1 <- CreateSeuratObject(counts = filtered_counts_1 , project = "R366M_human")

#second RNA project
path_to_raw_data_2 <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/"
raw_counts_2 <-read.table(file=paste0(path_to_raw_data_2,"filtered_feature_bc_matrix/expression_matrix_bcfiltered.txt"),sep="\t")

#filter by barcodes
barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt")$V1
barcodes2 <- gsub('-','.',barcodes2)
all(barcodes2%in%colnames(raw_counts_2))

filtered_counts_2 <- raw_counts_2[,barcodes2]

#create seurat object without filtering
#recommend to add cellranger-arc metadata using parameter 'metadata' here
proj_RNA_2 <- CreateSeuratObject(counts = filtered_counts_2 , project = "R366P_human")

#merge objects
proj_RNA <- merge(
  x = proj_RNA_1,
  y = list(proj_RNA_2),
  add.cell.ids = c("366M_human", "366P_human")
)

```

### Create chromatin assay

```R
library(hdf5r)
#merge the peak sets of datasets
#read in peak sets
matrix_1 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/filtered_feature_bc_matrix.h5")

atac_counts_1 <- matrix_1$Peaks

matrix_2 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/filtered_feature_bc_matrix.h5")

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
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt")$V1

barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt")$V1

# create fragment objects
frags1 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/atac_fragments.tsv.gz",
  cells = barcodes1
)

frags2 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/atac_fragments.tsv.gz",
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
proj1 <- CreateSeuratObject(proj1_assay, assay = "ATAC", project = "A366M_human")

proj2_assay <- CreateChromatinAssay(peakcount2, fragments = frags2)
proj2 <- CreateSeuratObject(proj2_assay, assay = "ATAC", project = "A366P_human")

#merge objects
proj_ATAC <- merge(
  x = proj1,
  y = list(proj2),
  add.cell.ids = c("366M_human", "366P_human")
)

```

### Merge RNA and ATAC projects

```R
proj_RNA[["ATAC"]] <- proj_ATAC[["ATAC"]]

saveRDS(proj_RNA,"multimodal_366_human_combined.rds")
```

### Preprocessing

```R
proj <- readRDS("multimodal_366_human_combined.rds")
#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(proj) <- "RNA"
proj <- SCTransform(proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

#log normalization for marker finding
DefaultAssay(proj) <- "RNA"
proj <- NormalizeData(proj, normalization.method = "LogNormalize", scale.factor = 10000)


#ATAC-seq preprocessing
# We exclude the first dimension as this is typically correlated with sequencing depth
DefaultAssay(proj) <- "ATAC"
proj <- RunTFIDF(proj)
proj <- FindTopFeatures(proj, min.cutoff = 'q0')
proj <- RunSVD(proj)
proj <- RunUMAP(proj, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

saveRDS(proj,"multimodal_366_human_combined.rds")
```

### WNN graph calculation

```R
proj <- FindMultiModalNeighbors(proj, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
proj <- RunUMAP(proj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
proj <- FindClusters(proj, graph.name = "wsnn", algorithm = 3, verbose = FALSE)

#rename clusters
clusterCount <- length(levels(proj@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(proj@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
proj <- AddMetaData(proj,renamed_clusters,col.name = "renamed_clusters")
proj <- SetIdent(proj, value = "renamed_clusters")

saveRDS(proj,"multimodal_366_human_combined.rds")

# perform sub-clustering on cluster 6 to find additional structure
#pbmc <- FindSubCluster(pbmc, cluster = 6, graph.name = "wsnn", algorithm = 3)
#Idents(pbmc) <- "sub.cluster"
```

### UMAP by cluster/source

```R
dir.create("result_plots")

library(ggplot2)

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(proj)
umap$sources <- proj@meta.data$orig.ident

pallete <- c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")

# colored by clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=.75) +
scale_color_manual(values=pallete) + theme(aspect.ratio=1)

ggsave("clusters_UMAP.pdf",plot=p,path="result_plots")


# colored by cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("navy","firebrick3")) + 
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")


# colored by clusters, but only show cells from one source
umap_M <- umap[which(umap$sources == "R395M_human"),]
p <- ggplot(umap_M, aes(x=UMAP_1, y=UMAP_2, color=clusters)) +
	geom_point(size=.75) +
	scale_color_manual(values=pallete) +
	xlim(min(umap$UMAP_1), max(umap$UMAP_1)) +
	ylim(min(umap$UMAP_2), max(umap$UMAP_2)) +
	theme(aspect.ratio=1)

ggsave("clusters_UMAP_metastasis.pdf",plot=p,path="result_plots")


umap_P <- umap[which(umap$sources == "R395P_human"),]
p <- ggplot(umap_P, aes(x=UMAP_1, y=UMAP_2, color=clusters)) +
	geom_point(size=.75) +
	scale_color_manual(values=pallete) +
	xlim(min(umap$UMAP_1), max(umap$UMAP_1)) +
	ylim(min(umap$UMAP_2), max(umap$UMAP_2)) +
	theme(aspect.ratio=1)

ggsave("clusters_UMAP_primary.pdf",plot=p,path="result_plots")

```

### Percentage stacked bar plot

```R
ident.df <- proj@meta.data[,c("orig.ident","renamed_clusters")]

clusters <- levels(ident.df$renamed_clusters)
sources <- unique(ident.df$orig.ident)

numbermtx <- matrix(rep(0,2*length(levels(ident.df$renamed_clusters))), nrow=2)

colnames(numbermtx) <- clusters
rownames(numbermtx) <- sources

for(i in clusters){
    numbermtx[sources[1], i] <- length(which(ident.df$orig.ident==sources[1] & ident.df$renamed_clusters==i))
    numbermtx[sources[2], i] <- length(which(ident.df$orig.ident==sources[2] & ident.df$renamed_clusters==i))
}

propmtx <- apply(numbermtx,2,function(x){
    prop1 <- 100*x[1]/(x[1]+x[2])
    prop2 <- 100*x[2]/(x[1]+x[2])
    return(c(prop1,prop2))
})

pdf("result_plots/proportional_stack_barplot.pdf")
par(mar=c(8,4,4,8))
barplot(propmtx, col=c("navy","firebrick3") , border="white", xlab="",cex.names=1,cex.axis=1,las=1)
for(i in c(1,2)){
    for(j in 1:ncol(propmtx)){
        if(i==1){
            ycoord <- propmtx[i,j]/2
        }else{
            ycoord <- propmtx[i,j]/2 + propmtx[1,j]
        }
        xcoord <- 1.2*j-0.5
        outstr <- paste0(round(propmtx[i,j],1),"%")
        text(xcoord,ycoord,labels=outstr,col="white",cex=0.7)
    }
}
legend(x=11,y=50,rev(sources),fill=rev(c("navy","firebrick3")),cex=1,bty="n",xpd=T)
dev.off()

```

### marker genes

```R
#candidates from Xiaolong
cand <- c('NRN1', 'DNMT3A', 'HNF4A', 'HNF1B')

#lipid droplet genes from Sara
lipiddrop <- c("PLIN2", "RALA", "DGAT1", "PLD1")

#AP-1
markers <- c("FOS", "FOSL1", "FOSL2", "FOSB", "JUN", "JUNB", "JUND")

#HNF
markers <- c("HNF1A", "HNF1B", "HNF4A", "HNF4G")

# Hypoxia
markers <- c('NSD2', 'KDM2A', 'PTPA', 'ILKAP', 'HIF1A', 'ARNT')

markers <- c('PCDH7', 'MMS22L', 'DDX60L', 'LINC01060', 'BTNL8')
```

### scatter plot of external marker genes lists

```R
filename = "globally_dynamic_366_human"

proj@active.assay = "RNA"

RNA <- proj$RNA@data
#get UMAP coordinates
umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

#plot UMAP
library(ggplot2)
library(gridExtra)

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,])
            colnames(plot.df)[3] <- "norm.exp"
            upper <- quantile(plot.df[,3],0.99)
            lower <- quantile(plot.df[,3],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="norm.exp")) + 
            geom_point(size=0.5) +
            scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
            ggtitle(g) +
            theme(aspect.ratio=1)
}

dir.create("result_plots/RNA_marker_UMAP")
ggsave(
    filename = paste0(filename,"_UMAP.pdf"), 
    plot = marrangeGrob(p, nrow=2, ncol=2),
    path = "result_plots/RNA_marker_UMAP"
)

```

### box chart of external marker genes lists

```R
p <- list()

for(g in markers){
    exp.df <- as.data.frame(cbind(RNA[g,], Idents(proj)))
    colnames(exp.df) <- c("norm.exp", "clusters")
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")) +
    stat_summary(fun.y=mean, geom="point", shape=3, size=2, stroke=1, color="blue") +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(filename,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/RNA_marker_box"
)

```

### Find cluster marker genes (use RNA assay)

```R
levels(proj@active.ident)

#call marker genes for each identity
proj@active.assay = "RNA"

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
    Marker.tab <- DEG[[i]][Marker[[i]],c(2,5)]
    Marker.tab$symbol <- rownames(Marker.tab)
    Marker.tab <- Marker.tab[,c(3,1,2)]
    write.table(Marker.tab, paste0("cluster_",i,"_marker_genetable.txt"), col.names=T, row.names=T, sep="\t", quote=F)
}

```

### Find cluster marker peaks (use ATAC assay)

```R
#add cellranger-arc meta data to proj
#this step could be done when creating proj
meta1 <- read.csv("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/per_barcode_metrics.csv")
meta2 <- read.csv("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_GRCh38/outs/per_barcode_metrics.csv")

rownames(meta1) <- paste0("366M_human_", gsub("-","\\.",meta1$barcode))
meta1 <- meta1[which(rownames(meta1)%in%rownames(proj[[]])),]

rownames(meta2) <- paste0("366P_human_", gsub("-","\\.",meta2$barcode))
meta2 <- meta2[which(rownames(meta2)%in%rownames(proj[[]])),]

CRmeta <- rbind(meta1,meta2)[rownames(proj[[]]),]
meta.vct <- CRmeta$atac_peak_region_fragments

proj <- AddMetaData(
  object = proj,
  metadata = meta.vct,
  col.name = 'atac_peak_region_fragments'
)

saveRDS(proj,"multimodal_366_human_combined.rds")

#call marker peaks for each identity
levels(proj@active.ident)

proj@active.assay <- 'ATAC'

DAP <- list()
labels <- levels(proj@active.ident)

for(i in labels){
    print(i)
    DAP[[i]] <- FindMarkers(proj, ident.1 = i, min.pct = 0.05, only.pos = TRUE, test.use = 'LR', latent.vars = 'atac_peak_region_fragments')
    print(nrow(DAP[[i]]))
}

dir.create("cluster_DAP")
setwd("cluster_DAP")

saveRDS(DAP,"pos_DAP_list.rds")

Marker <- list()
for(i in labels){
    print(i)
    df <- DAP[[i]]
    marker <- rownames(df)[which(df$avg_log2FC>log2(1.5) & df$p_val_adj<0.05)]
    print(length(marker))
    Marker[[i]] <- marker
}

for(i in labels){
    if(length(Marker[[i]])==0){
        next
    }
    
    peak.vct <- c()
    for(j in 1:length(Marker[[i]])){
        peak.vct <- c(peak.vct, strsplit(Marker[[i]][j],"-")[[1]])
    }
    
    peak.df <- as.data.frame(matrix(peak.vct,ncol=3,byrow=T))

    write.table(peak.df, paste0("cluster_",i,"_marker_peak_test.bed"), col.names=F, row.names=F, sep="\t", quote=F)
}

```

### Motif Enrichment (ChromVAR)

```R
library(Seurat)
library(Signac)
library(chromVAR)
library(dplyr)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)

proj <- readRDS("multimodal_366_human_combined.rds")

# Scan the DNA sequence of each peak for the presence of each motif, and create a Motif object
DefaultAssay(proj) <- "ATAC"
pwm_set <- getMatrixSet(x = JASPAR2020, opts = list(species = "Homo sapiens", all_versions = FALSE))
#it's a binary matrix, could be numeric by setting parameter score or use.counts
motif.matrix <- CreateMotifMatrix(features = granges(proj), pwm = pwm_set, genome = 'hg38', use.counts = FALSE)
motif.object <- CreateMotifObject(data = motif.matrix, pwm = pwm_set)
proj <- SetAssayData(proj, assay = 'ATAC', slot = 'motifs', new.data = motif.object)

# Note that this step can take 30-60 minutes 
proj <- RunChromVAR(
  object = proj,
  genome = BSgenome.Hsapiens.UCSC.hg38
)

saveRDS(proj,"multimodal_366_human_combined.rds")
```

### Find marker TFs

```R
#function to convert motif name to gene name
name2Symbol <- function(df, nameCol){
    #process motif name with 'var.x'
    df$gene <- df[,nameCol]
    for(i in 1:nrow(df)){
        if(grepl("\\(var..\\)", df$gene[i])){
            df$gene[i] <- gsub("\\(var..\\)","",df$gene[i])
        }
    }

    #process dimer's motifs
    #for motifs with name like "MAX::MYC", separate it into 2 rows, labeled by "MAX" and "MYC" separately
    i = 1
    count = 0
    while(TRUE){
        if(grepl("::",df$gene[i])){
            gene1 <- strsplit(df$gene[i],"::")[[1]][1]
            gene2 <- strsplit(df$gene[i],"::")[[1]][2]
            df <- rbind(df[1:i,],df[i:nrow(df),])
            df$gene[i] <- gene1
            df$gene[i+1] <- gene2
            count = count+1
        }  
        i = i+1
        if(i > nrow(df)){
            break
        }
    }
    rownames(df) <- 1:nrow(df)
    
    return(df)
}

#get motif-enriched TF for each identity
dir.create("cluster_marker_TF")
for(c in levels(Idents(proj))){
    diff_tfs <- FindMarkers(
        object = proj,
        ident.1 = c,
        only.pos = TRUE,
        mean.fxn = rowMeans,
        fc.name = "avg_diff",
        assay = "chromvar",
    )
    avg_diff.df <- FoldChange(
        object = proj,
        ident.1 = c,
        only.pos = TRUE,
        mean.fxn = rowMeans,
        fc.name = "avg_diff",
        assay = "chromvar",
    )
    top_tfs <- diff_tfs[which(diff_tfs$avg_diff>0.25,diff_tfs$p_val_adj<0.05),c(1,2,5)]
    
    #convert motif ID to motif name
    top_tfs$motif.name <- ConvertMotifID(proj, id = rownames(top_tfs))
    avg_diff.df$motif.name <- ConvertMotifID(proj, id = rownames(avg_diff.df))
    
    top_tfs <- name2Symbol(top_tfs, "motif.name")
    avg_diff.df <- name2Symbol(avg_diff.df, "motif.name")
    avg_diff.df <- avg_diff.df[,c(1,4,5)]
    
    print(paste(c,":",nrow(top_tfs)))
    write.table(top_tfs,paste0("cluster_marker_TF/cluster_",c,"_marker_TF.txt"), row.names=F, col.names=T, quote=F, sep="\t")
    write.table(avg_diff.df,paste0("cluster_marker_TF/cluster_",c,"_All_TF_avg_diff.txt"), row.names=F, col.names=T, quote=F, sep="\t")
}

#Run wilcoxon test on both assays
#select TF with upregulated accessibility and expression
markers_rna <- presto:::wilcoxauc.Seurat(X = proj, group_by = 'renamed_clusters', assay = 'data', seurat_assay = 'SCT')
markers_motifs <- presto:::wilcoxauc.Seurat(X = proj, group_by = 'renamed_clusters', assay = 'data', seurat_assay = 'chromvar')

colnames(markers_rna) <- paste0("RNA.", colnames(markers_rna))
markers_rna$gene <- markers_rna$RNA.feature

motif.names <- markers_motifs$feature
colnames(markers_motifs) <- paste0("motif.", colnames(markers_motifs))

#convert motif ID to motif name
markers_motifs$motif.name <- ConvertMotifID(proj, id = motif.names)
#process motif name with 'var.x'
markers_motifs$gene <- markers_motifs$motif.name
for(i in 1:nrow(markers_motifs)){
    if(grepl("\\(var..\\)", markers_motifs$gene[i])){
        markers_motifs$gene[i] <- gsub("\\(var..\\)","",markers_motifs$gene[i])
    }
}

#process dimer's motifs
#for motifs with name like "MAX::MYC", separate it into 2 rows, labeled by "MAX" and "MYC" separately
i = 1
count = 0
while(TRUE){
    if(grepl("::",markers_motifs$gene[i])){
        gene1 <- strsplit(markers_motifs$gene[i],"::")[[1]][1]
        gene2 <- strsplit(markers_motifs$gene[i],"::")[[1]][2]
        markers_motifs <- rbind(markers_motifs[1:i,],markers_motifs[i:nrow(markers_motifs),])
        markers_motifs$gene[i] <- gene1
        markers_motifs$gene[i+1] <- gene2
        count = count+1
    }  
    i = i+1
    if(i > nrow(markers_motifs)){
        break
    }
}
rownames(markers_motifs) <- 1:nrow(markers_motifs)

#Run wilcoxon test on both assays
#select common enriched TF, order by average AUC
topTFs <- function(celltype, padj.cutoff = 1e-2) {
  ctmarkers_rna <- dplyr::filter(
    markers_rna, RNA.group == celltype, RNA.padj < padj.cutoff, RNA.logFC > 0) %>% 
    arrange(-RNA.auc)
  ctmarkers_motif <- dplyr::filter(
    markers_motifs, motif.group == celltype, motif.padj < padj.cutoff, motif.logFC > 0) %>% 
    arrange(-motif.auc)
  top_tfs <- inner_join(
    x = ctmarkers_rna[, c(11, 6, 7)], 
    y = ctmarkers_motif[, c(1, 11, 12, 6, 7)], by = "gene"
  )
  top_tfs$avg_auc <- (top_tfs$RNA.auc + top_tfs$motif.auc) / 2
  top_tfs <- arrange(top_tfs, -avg_auc)
  return(top_tfs)
}

dir.create("cluster_marker_TF_up_expression")

for(i in levels(Idents(proj))){
    tfs.df <- topTFs(i, padj.cutoff = 0.05)
    print(paste(i,":",nrow(tfs.df)))
    write.table(tfs.df,paste0("cluster_marker_TF/cluster_",i,"_marker_TF.txt"), row.names=F, col.names=T, quote=F, sep="\t")
}

```

### Marker TF accessibility UMAP

```R
library(Seurat)
library(Signac)
library(ggplot2)
library(gridExtra)

filename = "hypoxia_TF_human_366"
proj <- readRDS("multimodal_366_human_combined.rds")

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

#extract chromvar matrix
chromvar <- proj$chromvar@data

#convert motif ID to motif name
motif.name <- ConvertMotifID(proj, id = rownames(chromvar))

#note that rownames are motif names, not tf symbols
rownames(chromvar) <- motif.name

#plot marker gene expression
#cluster marker TF
markers = c("HNF","FOS","JUN","BATF","FOX","POU5F","TP63")
#CSC TF
markers = c("SOX2", "POU5F1", "STAT", "TP63", "KLF4", "MYC", "TWIST")
#EMT TF
markers = c("SMAD", "TWIST", "ZEB", "SNAI")
#hypoxia
markers = c("HIF1A", "ARNT")

#get corresponding motif names of a given TF symbol
retrieveNames <- function(symbol,name_list){
    names <- c()
    for(i in name_list){
        if(grepl(symbol, i)){
            names <- c(names, i)
        }
    }
    return(names)
}

#get UMAP coordinates
umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)

#plot UMAP
library(ggplot2)
library(gridExtra)

motifs_matched <- c()
for(g in markers){
   	motifs_matched <- c(motifs_matched, retrieveNames(g, rownames(chromvar)))
}
motifs_matched <- unique(motifs_matched)

p <- list()
for(N in motifs_matched){
    plot.df <- cbind(umap, chromvar[N,])
    colnames(plot.df)[3] <- "deviation"
    upper <- quantile(plot.df[,3],1)
    lower <- quantile(plot.df[,3],0)
    p[[N]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="deviation")) + 
    		  geom_point(size=0.5) +
    		  scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
    		  ggtitle(N) +
    		  theme(aspect.ratio=1)
}

dir.create("result_plots/TF_ChromVAR_UMAP")
ggsave(
    #"EMT-TF_UMAP.pdf"
    #"Cluster_markerTF_UMAP.pdf"
    filename = paste0(filename, ".pdf"), 
    plot = marrangeGrob(p, nrow=2, ncol=2),
    path = "result_plots/TF_ChromVAR_UMAP"
)

```

### Marker TF accessibility box plot

```R
p <- list()

for(N in motifs_matched){
    exp.df <- as.data.frame(cbind(chromvar[N,], Idents(proj)))
    colnames(exp.df) <- c("deviation", "clusters")
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[N]] <- ggplot(data=exp.df, aes(x=clusters, y=deviation, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#d39c3a", "#7764cb", "#57bb54", "#c062bb", "#a1b441", "#678ccc", "#ce473d", "#4abdb0", "#c75980", "#54965a", "#c8774e", "#807833")) +
    stat_summary(fun.y=mean, geom="point", shape=3, size=2, stroke=1, color="blue") +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/TF_ChromVAR_box")
ggsave(
    filename = paste0(filename,"_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/TF_ChromVAR_box"
)

```























































