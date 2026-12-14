## Install ArchR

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

## QC and filtering

### Set up

```R
library(ArchR)
library(parallel)
set.seed(1)

## Setting default number of Parallel threads
addArchRThreads(threads = 32)
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/"

inputFiles <- paste0(path_to_raw_data,"atac_fragments.tsv.gz")
names(inputFiles)<-c("366M_human_ATAC")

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
  outputDirectory = "366M_human_ATAC",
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
proj <- loadArchRProject(path = "366M_human_ATAC")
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

### Subset the project with barcodes passing both filters

```R
library(ArchR)
set.seed(1)

proj <- loadArchRProject(path = "366_human_ATAC")
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)

#get barcodes
bc <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt",header=F)
bc <- bc$V1

cellnames <- paste0("366M_human_ATAC#",bc)

subproj <- subsetCells(proj, cellNames = cellnames)

#save and substitute the previous one
proj <- saveArchRProject(ArchRProj = subproj)

```

## Create an ArchRproject containing multiple samples

```R
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_human_combined")

library(ArchR)
library(parallel)
set.seed(1)

addArchRThreads(threads = 32)
addArchRGenome("hg38")

proj <- ArchRProject(
  ArrowFiles = c("../366M_human/366M_human_ATAC/ArrowFiles/366M_human_ATAC.arrow", "../366P_human/366P_human_ATAC/ArrowFiles/366P_human_ATAC.arrow"), 
  outputDirectory = "366_human_combined_ATAC",
  copyArrows = TRUE #This is recommened so that if you modify the Arrow files you have an original copy for later usage.
)

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellname <- rownames(Cdata)

#filter by barcodes
#get barcodes
bc1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_human/barcodes_passing_both_filters.txt",header=F)$V1
cellnames1 <- paste0("366M_human_ATAC#",bc1)

bc2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_human/barcodes_passing_both_filters.txt",header=F)$V1
cellnames2 <- paste0("366P_human_ATAC#",bc2)

cellnames <- c(cellnames1,cellnames2)

subproj <- subsetCells(proj, cellNames = cellnames)

proj <- saveArchRProject(ArchRProj = subproj)
```

## Transfer cluster information to ArchR (from Seurat project)

```R
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
head(Cdata)

library(Seurat)

SeuratProject <- readRDS( "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")

seurat.meta<- SeuratProject[[]]
rownames(seurat.meta) <- gsub("\\.","-",rownames(seurat.meta))
rownames(seurat.meta) <- gsub("human_","human_ATAC#",rownames(seurat.meta))

head(seurat.meta)

#reorder seurat.meta to make sure its rownames are in the same order as Cdata
seurat.meta <- seurat.meta[rownames(Cdata),]

proj <- addCellColData(
    ArchRProj = proj,
    data = as.integer(seurat.meta$renamed_clusters),
    name = "seurat_renamed_clusters",
    cells = rownames(Cdata),
    force = TRUE
)

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
head(Cdata)

proj <- saveArchRProject(ArchRProj = proj)
```

## Dimensionality reduction and visualization

### LSI dimensionality reduction

```R
set.seed(1)
# run step 8 and replace "IterativeLSI" here with "Harmony" if batch effect correction is neccessary!
proj <- addIterativeLSI(ArchRProj = proj, useMatrix = "TileMatrix", name = "IterativeLSI", force = TRUE)

# call clusters in this reduced dimension sub-space (seurat graph clustering)
# proj <- addClusters(input = proj, reducedDims = "IterativeLSI")

```

### Visualize in a 2d umap

```R
# run step 8 and replace "IterativeLSI" here with "Harmony" if batch effect correction is neccessary!
proj <- addUMAP(ArchRProj = proj, reducedDims = "IterativeLSI", force = TRUE)

#color by sample
p1 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = "Sample", embedding = "UMAP")

#color by cluster
p2 <- plotEmbedding(ArchRProj = proj, colorBy = "cellColData", name = "seurat_renamed_clusters", embedding = "UMAP")

pdf("umap.pdf")
ggAlignPlots(p1, p2, type = "h")
dev.off()

## ggplot
library(ggplot2)

umap <- getEmbedding(ArchRProj = proj, embedding = "UMAP", returnDF = TRUE)
colnames(umap) <- c("UMAP_1", "UMAP_2")
umap$cluster <- as.factor(Cdata$seurat_renamed_clusters)
umap$sources <- Cdata$Sample

pallete <- c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")

# colored by clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=cluster)) + geom_point(size=.75) +
scale_color_manual(values=pallete) + theme_bw() + theme(aspect.ratio=1)

dir.create("366_human_combined_ATAC/result_plots")
ggsave("clusters_UMAP.pdf",plot=p,path="366_human_combined_ATAC/result_plots")

# colored by cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5) +
scale_color_manual(values=c("navy","firebrick3")) + theme_bw() +
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="366_human_combined_ATAC/result_plots")

```

## Call peaks

### Build pseudo-bulk replicates and call peaks

```R
proj <- loadArchRProject(path = "366_human_combined_ATAC")

#make pseudo-bulk replicates
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "seurat_renamed_clusters")

#load annaconda first
pathToMacs2 <- findMacs2()

#call peaks
proj <- addReproduciblePeakSet(
    ArchRProj = proj, 
    groupBy = "seurat_renamed_clusters", 
    pathToMacs2 = pathToMacs2,
    additionalParams = "--nomodel --nolambda -q 0.01 --extsize 100",
    force=TRUE
)

#add peak matrix
proj <- addPeakMatrix(proj)

getAvailableMatrices(proj)

proj <- saveArchRProject(ArchRProj = proj)
```

### Marker peaks

```R
table(proj$seurat_renamed_clusters)

markersPeaks <- getMarkerFeatures(
    ArchRProj = proj, 
    useMatrix = "PeakMatrix", 
    groupBy = "seurat_renamed_clusters",
    bias = c("TSSEnrichment", "log10(nFrags)"),
    testMethod = "wilcoxon"
)

markersPeaks
dir.create("markerPeak")
saveRDS(markersPeaks,"markerPeak/markersPeaks_byClusters.rds")

markerList <- getMarkers(markersPeaks, cutOff = "FDR <= 0.1 & Log2FC >= log2(1.5)")

difPeaks<-markerList[[1]]
#difPeaks$seqnames<-factor(difPeaks$seqnames,levels=c(paste0("chr",1:19),"chrX"))
#difPeaks<-difPeaks[order(difPeaks$seqnames,difPeaks$start),]
difPeaks$Clusters <- rep(names(markerList)[1],nrow(markerList[[1]]))
for(i in names(markerList)){
    print(paste0(i," ",nrow(markerList[[i]])))
    if(i==names(markerList)[1]){
        next
    }
    li<-markerList[[i]]
    #li$seqnames<-factor(li$seqnames,levels=c(paste0("chr",1:19),"chrX"))
	#li<-difPeaks[order(li$seqnames,li$start),]
    li$Clusters <- rep(i,nrow(li))
    difPeaks<-rbind(difPeaks,li)
}

#write out difPeaks
write.table(difPeaks,"markerPeak/markerPeak_byCluster_all.txt",row.names=F,col.names=T,quote=F,sep='\t')
t1<-difPeaks[,c(1,3,4,8)]
write.table(t1,"markerPeak/markerPeak_byCluster_all.bed",row.names=F,col.names=F,quote=F,sep='\t')

for(i in names(markerList)){
    li<-difPeaks[which(difPeaks$Clusters==i),]
    li<-li[,c(1,3,4)]
    write.table(li, paste0("markerPeak/markerPeak_byCluster_",i,".bed"), row.names=F, col.names=F, quote=F, sep='\t')
}

```

