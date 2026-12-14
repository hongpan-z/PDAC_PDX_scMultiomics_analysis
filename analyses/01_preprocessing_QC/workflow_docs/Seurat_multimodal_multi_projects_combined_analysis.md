## Create a scRNA-seq object

```R
#Create an object with RNA-seq data first
#QC has been done using Seurat(RNA-seq) and ArchR(ATAC-seq)
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_mouse_cells_multimodal_combined")
library(Seurat)

R366M_mouse <- readRDS("../366M_mouse/R366M_mouse.rds")
R366P_mouse <- readRDS("../366P_mouse/R366P_mouse.rds")
R395M_mouse <- readRDS("../395M_mouse/R395M_mouse.rds")
R395P_mouse <- readRDS("../395P_mouse/R395P_mouse.rds")

#By default, merge() will combine the Seurat objects based on the raw count matrices, erasing any previously normalized and scaled data matrices. 
combined.proj <- merge(x = R366M_mouse, y = c(R366P_mouse,R395M_mouse,R395P_mouse), add.cell.ids = c("366M_mouse", "366P_mouse","395M_mouse","395P_mouse"), project = "all_mouse_combined")

```

## Create chromatin assay

```R
library(hdf5r)
library(GenomicRanges)
#merge the peak sets of datasets
#read in peak sets
matrix_1 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_1 <- matrix_1$Peaks

matrix_2 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_2 <- matrix_2$Peaks

matrix_3 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_3 <- matrix_3$Peaks

matrix_4 <- Read10X_h5("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/filtered_feature_bc_matrix.h5")
atac_counts_4 <- matrix_4$Peaks

#map peak coordinates to grange
getCoord <- function(string_coord){
    peakregion.vct <- sapply(
        string_coord, function(string){
        split_tmp = strsplit(string,":")[[1]]
        chr = split_tmp[1]
        return(c(chr, strsplit(split_tmp[2],"-")[[1]]))
    })
    
    peakregion.df <- as.data.frame(matrix(peakregion.vct, ncol=3, byrow=T))
    colnames(peakregion.df) <- c("chr","start","end")
    
    peakregion.gr <- makeGRangesFromDataFrame(peakregion.df)
    return(peakregion.gr)
}

peakregion1.gr <- getCoord(rownames(atac_counts_1))
peakregion2.gr <- getCoord(rownames(atac_counts_2))
peakregion3.gr <- getCoord(rownames(atac_counts_3))
peakregion4.gr <- getCoord(rownames(atac_counts_4))

#keep identified chromosomes
chr_keep <- seqlevels(peakregion1.gr)[1:21]
chr_keep
peakregion1.gr <- keepSeqlevels(peakregion1.gr, pruning.mode="coarse", chr_keep)
peakregion2.gr <- keepSeqlevels(peakregion2.gr, pruning.mode="coarse", chr_keep)
peakregion3.gr <- keepSeqlevels(peakregion3.gr, pruning.mode="coarse", chr_keep)
peakregion4.gr <- keepSeqlevels(peakregion4.gr, pruning.mode="coarse", chr_keep)

#merge peak sets
peakcombined.gr <- reduce(x = c(peakregion1.gr, peakregion2.gr,peakregion3.gr,peakregion4.gr))

#read in filtered bacodes list
barcodes1 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366M_mouse/barcodes_passing_both_filters.txt")$V1

barcodes2 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366P_mouse/barcodes_passing_both_filters.txt")$V1

barcodes3 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395M_mouse/barcodes_passing_both_filters.txt")$V1

barcodes4 <- read.table("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395P_mouse/barcodes_passing_both_filters.txt")$V1

# create fragment objects
frags1 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes1
)

frags2 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366P_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes2
)

frags3 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes3
)

frags4 <- CreateFragmentObject(
  path = "/sfs/lustre/bahamut/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395P_mm10/outs/atac_fragments.tsv.gz",
  cells = barcodes4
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

peakcount3 <- FeatureMatrix(
  fragments = frags3,
  features = peakcombined.gr,
  cells = barcodes3
)

colnames(peakcount3) <- gsub("-",".",colnames(peakcount3))

peakcount4 <- FeatureMatrix(
  fragments = frags4,
  features = peakcombined.gr,
  cells = barcodes4
)

colnames(peakcount4) <- gsub("-",".",colnames(peakcount4))

#create ATAC-seq assays and objects
proj1_assay <- CreateChromatinAssay(peakcount1, fragments = frags1)
proj1 <- CreateSeuratObject(proj1_assay, assay = "ATAC", project = "A366M_mouse")

proj2_assay <- CreateChromatinAssay(peakcount2, fragments = frags2)
proj2 <- CreateSeuratObject(proj2_assay, assay = "ATAC", project = "A366P_mouse")

proj3_assay <- CreateChromatinAssay(peakcount3, fragments = frags3)
proj3 <- CreateSeuratObject(proj3_assay, assay = "ATAC", project = "A395M_mouse")

proj4_assay <- CreateChromatinAssay(peakcount4, fragments = frags4)
proj4 <- CreateSeuratObject(proj4_assay, assay = "ATAC", project = "A395P_mouse")

#merge objects
proj_ATAC <- merge(
  x = proj1,
  y = list(proj2, proj3, proj4),
  add.cell.ids = c("366M_mouse", "366P_mouse", "395M_mouse", "395P_mouse")
)

```

## Merge RNA and ATAC projects

```R
combined.proj[["ATAC"]] <- proj_ATAC[["ATAC"]]

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")

```

## Preprocessing

```R
combined.proj <- readRDS("all_mouse_multimodal_combined.rds")
#RNA-seq preprocessing (different from previous Seurat workflow)
DefaultAssay(combined.proj) <- "RNA"
combined.proj <- SCTransform(combined.proj, verbose = FALSE) %>% RunPCA() %>% RunUMAP(dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')

#log normalization for marker finding
DefaultAssay(combined.proj) <- "RNA"
combined.proj <- NormalizeData(combined.proj, normalization.method = "LogNormalize", scale.factor = 10000)

#ATAC-seq preprocessing
# We exclude the first dimension as this is typically correlated with sequencing depth
DefaultAssay(combined.proj) <- "ATAC"
combined.proj <- RunTFIDF(combined.proj)
combined.proj <- FindTopFeatures(combined.proj, min.cutoff = 'q0')
combined.proj <- RunSVD(combined.proj)
combined.proj <- RunUMAP(combined.proj, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")
```

## WNN graph calculation and clustering

```R
combined.proj <- FindMultiModalNeighbors(combined.proj, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
combined.proj <- RunUMAP(combined.proj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
combined.proj <- FindClusters(combined.proj, graph.name = "wsnn", algorithm = 3, verbose = FALSE)

#rename clusters
clusterCount <- length(levels(combined.proj@meta.data$seurat_clusters))
renamed_clusters <- plyr::mapvalues(combined.proj@meta.data$seurat_clusters, from = 0:(clusterCount-1), to = 1:clusterCount)
combined.proj <- AddMetaData(combined.proj,renamed_clusters,col.name = "renamed_clusters")
combined.proj <- SetIdent(combined.proj, value = "renamed_clusters")

saveRDS(combined.proj,"all_mouse_multimodal_combined.rds")

```

## UMAP by cluster/source

```R
dir.create("result_plots")

library(ggplot2)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(combined.proj)

#rename orig.ident (remove the initial 'R')
combined.proj@meta.data$orig.ident <- substr(combined.proj@meta.data$orig.ident, 2, 11)

umap$sources <- combined.proj@meta.data$orig.ident

pallete <- c("#61c350", "#a862d9", "#9cb735", "#5969d7", "#c8a83a", "#ce4db4", "#38c481", "#da4279", "#4e8f30", "#8850a3", "#76b978", "#d94b37", "#3abec8", "#e0873b", "#50a1d8", "#a94a34", "#58c1a4", "#a25085", "#3b7e44", "#d78ac9", "#6a7229", "#9997e2", "#a1743a", "#5368aa", "#b5b06d", "#a1465d", "#308266", "#e48484")

#plot clusters
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=pallete) + theme(aspect.ratio=1)

ggsave("clusters_UMAP.pdf",plot=p,path="result_plots")

#plot cell sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1)

ggsave("cell_sources_UMAP.pdf",plot=p,path="result_plots")

```

## UMAP with identified cells colored

```R
#read in celltype tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_celltype_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_celltype_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap$celltype <- ct.vct

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$celltype))){
    sub_umap <- umap[which(umap$celltype==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "celltype")
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

#adjust coordinate
center_coord[2,1] <- center_coord[2,1]-1
center_coord[2,2] <- center_coord[2,2]-1
center_coord[7,1] <- center_coord[7,1]+1
center_coord[7,2] <- center_coord[7,2]+1

#change colored region based on selected cell type
table(umap$celltype)
ct="mesenchymal"
umap$sources2 <- umap$sources
umap$sources2[which(umap$celltype!=ct)] <- "other"

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources2)) + geom_point(size=0.2, alpha=0.5) +
scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")) + labs(title=ct) +
theme(aspect.ratio=1, legend.title = element_blank()) +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=celltype), color="black", size=3)

ggsave(paste0("single_celltype_colored_UMAP_",ct,".pdf"),plot=p,path="result_plots")

```

## UMAP with specific cluster colored

```R
#read in cluster tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_cluster_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_cluster_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$sources <- combined.proj@meta.data$orig.ident
umap$old_clusters <- ct.vct

#change colored region based on selected cluster
cluster="395_13"
umap$sources2 <- umap$old_clusters
umap$sources2[which(umap$old_clusters!=cluster)] <- "other"

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources2)) + geom_point(size=0.2, alpha=1) +
scale_color_manual(values=c("red", "white")) + labs(title=cluster) +
theme(aspect.ratio=1, legend.title = element_blank())

ggsave(paste0("single_cluster_colored_UMAP_",cluster,".pdf"),plot=p,path="result_plots")

```



## Classify mesenchymal cells

```R
#read in cluster tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_cluster_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_cluster_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$sources <- combined.proj@meta.data$orig.ident

#order the old_clusters by cluster ID
cluster_ID <- names(table(ct.vct))
tmp.df <- as.data.frame(matrix(
    unlist(strsplit(cluster_ID,'_')), byrow=T, ncol=2
))
tmp.df$V3 <- cluster_ID
tmp.df$V1 <- as.numeric(tmp.df$V1)
tmp.df$V2 <- as.numeric(tmp.df$V2)
tmp.df<- tmp.df[order(tmp.df$V1,tmp.df$V2),]
ct.vct <- factor(ct.vct, levels=tmp.df$V3)

umap$old_clusters <- ct.vct

umap <- umap[which(umap$old_clusters %in% c('366_6','366_12','366_16','366_21','366_22','395_2','395_3','395_11','395_12')),]

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$old_clusters))){
    sub_umap <- umap[which(umap$old_clusters==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "old_clusters")
rownames(center_coord) <- center_coord$old_clusters
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

#adjust coordinate
center_coord["366_21",1] <- center_coord["366_21",1]+.5
center_coord["366_21",2] <- center_coord["366_21",2]+.5
center_coord["395_12",1] <- center_coord["395_12",1]-.5
center_coord["395_12",2] <- center_coord["395_12",2]-.5

#pallete: c("#a6611a", "#dfc27d", "#018571", "#80cdc1","grey")
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=old_clusters)) + geom_point(size=0.5, alpha=0.5) +
scale_color_manual(values=c("#5cb851","#b85ebc","#a4a63f","#7277cb","#c0833f","#4db0cf","#cd5444","#589762","#c75980")) + xlim(2,10) + ylim(9,17) +
theme(aspect.ratio=1, legend.title = element_blank(), legend.position="bottom") +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=old_clusters), color="black", size=3)

ggsave(paste0("single_cluster_colored_UMAP_Mesenchymal.pdf"),plot=p,path="result_plots/mesenchymals")

#plot sample sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(2,10) + ylim(9,17) + scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1, legend.position="bottom") + theme_bw()

ggsave("Mesenchymal_cell_sources_UMAP.pdf",plot=p,path="result_plots/mesenchymals")

#plot tissue sources
umap$sources <- substr(umap$sources,4,4)
umap$sources <- factor(umap$sources, levels=c("P","M"))
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=1, alpha=0.5) + xlim(2,10) + ylim(9,17) + scale_color_manual(values=c("firebrick3","navy" )) +
theme_bw() + theme(aspect.ratio=1, legend.position="bottom", text = element_text(size = 20))

ggsave("Mesenchymal_tissue_sources_UMAP.pdf",plot=p,path="result_plots/mesenchymals")

#external marker list
markers <- c("Il6", "Cxcl12", "Dpt", "Ndufa4l2", "Acta2", "Myl9", "Cd74", "H2-Ab1", "Slpi")
markers <- c("Vegfa", "Tgfb1", "Fap", "C5ar2", "Mme","Ccl2","Hgf","Rgs5","Pdgfra","Cxcl12","Il6","Cxcl14","Cxcl1","Cxcl2")
markers <- c("Fgf5", "Hgf", "Rgs5", "Gdf15")
markers <- c("Pou5f1", "Nes", "Prom1", "Pdgfrb", "Fcna", "Angptl6", "Colec11", "Tmem56", "Plvap")
#SSL
markers <- c("Pi16", "Dpp4", "Dpt", "Cd34", "Ly6a", "Ly6c1", "Bmp1", "Bmp3", "Wnt2")
#MR
markers <- c("Mgp", "Gas6", "Postn", "Fosb", "Lrrc15", "Spp1", "Thbs2", "Atl1", "Col6a1", "Cdh11")
#IM
markers <- c("Il1r1", "Myd88", "Il6st", "Cxcl1", "Ifngr1", "B2m", "Cd74", "H2-D1", "H2-K1", "Cxcl12")

title = "MR"

combined.proj@active.assay = "RNA"
RNA <- combined.proj$RNA@data

library(ggplot2)
library(gridExtra)
library(viridis)

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,rownames(umap)])
            colnames(plot.df)[5] <- "norm.exp"
            upper <- quantile(plot.df[,"norm.exp"],0.99)
            lower <- quantile(plot.df[,"norm.exp"],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="UMAP_1", y="UMAP_2", color="norm.exp")) + 
            geom_point(size=1, alpha=0.75) +
    		scale_color_viridis(limit = c(lower,upper), oob=scales::squish) +
            # scale_colour_gradient2(low="navy", mid = "grey", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
    		xlim(2,10) + ylim(9,17) +
            ggtitle(g) +
    		theme_bw() +
            theme(aspect.ratio=1, text = element_text(size = 20))
}

ggsave(
    filename = paste0(title,"_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, layout_matrix = matrix(1:4,  nrow = 1, ncol=1, byrow=TRUE)),
    path = "result_plots/mesenchymals"
)

p <- list()

for(g in markers){
    exp.df <- data.frame(norm.exp=RNA[g,rownames(umap)])
    exp.df$clusters <- umap$old_clusters
    exp.df$norm.exp <- as.numeric(exp.df$norm.exp)
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#5cb851","#b85ebc","#a4a63f","#7277cb","#c0833f","#4db0cf","#cd5444","#589762","#c75980")) +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(title,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/mesenchymals"
)

```

## Classify macrophages

```R
#read in cluster tables
ct1.df<-read.table("../366_mouse_multimodal/366_mouse_cluster_table.txt", row.names=1)
ct2.df<-read.table("../395_mouse_multimodal/395_mouse_cluster_table.txt", row.names=1)

ct.df <- rbind(ct1.df, ct2.df)
ct.vct <- ct.df[rownames(combined.proj[[]]),]

table(ct.vct)

umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$sources <- combined.proj@meta.data$orig.ident

#order the old_clusters by cluster ID
cluster_ID <- names(table(ct.vct))
tmp.df <- as.data.frame(matrix(
    unlist(strsplit(cluster_ID,'_')), byrow=T, ncol=2
))
tmp.df$V3 <- cluster_ID
tmp.df$V1 <- as.numeric(tmp.df$V1)
tmp.df$V2 <- as.numeric(tmp.df$V2)
tmp.df<- tmp.df[order(tmp.df$V1,tmp.df$V2),]
ct.vct <- factor(ct.vct, levels=tmp.df$V3)

umap$old_clusters <- ct.vct

umap <- umap[which(umap$old_clusters %in% c('366_2','366_8','366_10','366_11','395_4','395_5','395_8')),]

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$old_clusters))){
    sub_umap <- umap[which(umap$old_clusters==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "old_clusters")
rownames(center_coord) <- center_coord$old_clusters
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=old_clusters)) + geom_point(size=0.5, alpha=0.5) +
scale_color_manual(values=c("#64ac48","#a361c7","#a8943f","#6587cd","#cb6242","#4aac8d","#c75a87")) + 
xlim(-8,1) + ylim(0,9) +
theme(aspect.ratio=1, legend.title = element_blank(), legend.position="bottom") +
geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=old_clusters), color="black", size=3)

ggsave(paste0("single_cluster_colored_UMAP_Macrophage.pdf"),plot=p,path="result_plots")

#plot sample sources
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(-8,1) + ylim(0,9) + scale_color_manual(values=c("#a6611a", "#dfc27d", "#018571", "#80cdc1" )) + 
theme(aspect.ratio=1, legend.position="bottom")

ggsave("macrophage_cell_sources_UMAP.pdf",plot=p,path="result_plots")

#plot tissue sources
umap$sources <- substr(umap$sources,4,4)
umap$sources <- factor(umap$sources, levels=c("P","M"))
p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=sources)) + geom_point(size=0.5, alpha=0.5) + xlim(-8,1) + ylim(0,9) + scale_color_manual(values=c("firebrick3","navy" )) + 
theme(aspect.ratio=1, legend.position="bottom")

ggsave("macrophage_tissue_sources_UMAP.pdf",plot=p,path="result_plots")


#external marker list
markers = 
c('Itgam','Itgax','Fcgr1','Clec4f','Cx3cr1','Adgre1','Ly6c1','Ly6g','H2-Oa','H2-K1','Timd4')
#MHCII
markers = c("H2-DMa", "H2-DMb2", "H2-Oa", "H2-Ob", "H2-Ab1", "H2-Aa", "H2-Eb1")

title = "Resident_Liver_Macro"

combined.proj@active.assay = "RNA"
RNA <- combined.proj$RNA@data

library(ggplot2)
library(gridExtra)

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,rownames(umap)])
            colnames(plot.df)[5] <- "norm.exp"
            upper <- quantile(plot.df[,"norm.exp"],0.99)
            lower <- quantile(plot.df[,"norm.exp"],0)
            p[[g]] <- ggplot(plot.df, aes_string(x="UMAP_1", y="UMAP_2", color="norm.exp")) + 
            geom_point(size=0.5) +
            scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) + xlim(-8,1) + ylim(0,9) +
            ggtitle(g) +
            theme(aspect.ratio=1)
}

ggsave(
    filename = paste0(title,"_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, layout_matrix = matrix(1:4,  nrow = 2, ncol=2, byrow=TRUE)),
    path = "result_plots/macrophages"
)


p <- list()

for(g in markers){
    exp.df <- data.frame(norm.exp=RNA[g,rownames(umap)])
    exp.df$clusters <- umap$old_clusters
    exp.df$norm.exp <- as.numeric(exp.df$norm.exp)
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#64ac48","#a361c7","#a8943f","#6587cd","#cb6242","#4aac8d","#c75a87")) +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(title,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/macrophages"
)

```

## Marker genes

```R
ductal = c("KRT19", "CFTR", "CA2", "HNF1B", "HNF6", "SOX9")

#candidates from Xiaolong
cand <- c('Nrn1', 'Dnmt3a', 'Hnf4a', 'Hnf1b')

# vicki's focus
markers <- c("Dnm1l")
```

## scatter plot of external marker genes lists

```R
library(ggplot2)
library(gridExtra)

combined.proj@active.assay = "RNA"
umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)
RNA <- combined.proj$RNA@data

#human genes
Hmarkers.li = list(ductal)
names(Hmarkers.li) <- c('ductal')

#transfer human genes to mouse genes
homo <- read.table("/project/zanglab_project/hz9fq/annotations/homology/human_and_mouse_homology.txt", header=TRUE, sep='\t')

for(liname in names(Hmarkers.li)){
    Hmarkers <- Hmarkers.li[[liname]]
    markers = c()
    for(g in Hmarkers){
        if(g%in%homo$Symbol==FALSE){
            print(paste("skip", g))
            next
        }
        key <- homo$DB.Class.Key[which(homo$Symbol==g)]
        mouse_Symbol <- homo$Symbol[which(homo$DB.Class.Key == key & homo$NCBI.Taxon.ID == "10090")]
        markers <- c(markers, mouse_Symbol)
    }

    #use top 20 markers
    markers <- markers[1:min(length(markers),20)]

    print(markers%in%rownames(combined.proj))
    markers <- markers[which(markers%in%rownames(combined.proj))]

    #get UMAP coordinates
    umap <- as.data.frame(combined.proj@reductions$wnn.umap@cell.embeddings)

    #plot UMAP
    library(ggplot2)
    library(gridExtra)

    p <- list()
    for(g in markers){
                plot.df <- cbind(umap, RNA[g,])
                colnames(plot.df)[3] <- "norm.exp"
		        plot.df <- plot.df[order(plot.df$norm.exp, decreasing = FALSE), ] # reorder by exp
                upper <- quantile(plot.df[,3],0.99)
                lower <- quantile(plot.df[,3],0)
                p[[g]] <- ggplot(plot.df, aes_string(x="wnnUMAP_1", y="wnnUMAP_2", color="norm.exp")) + 
                geom_point(size=0.1) +
                scale_colour_gradient2(low="navy", mid = "white", high="firebrick3", midpoint = 0, limit = c(lower,upper), oob=scales::squish) +
                ggtitle(g) +
                theme(aspect.ratio=1)
    }

    dir.create("result_plots/RNA_marker_UMAP")
    ggsave(
        filename = paste0(liname,"_markers_UMAP.pdf"), 
        plot = marrangeGrob(p, nrow=2, ncol=2),
        path = "result_plots/RNA_marker_UMAP"
    )
}


#mouse genes
#fibroblast
markers = c('Col1a1', 'Col1a2', 'Col5a1', 'Loxl1', 'Lum', 'Fbln1', 'Fbln2', 'Cd34', 'Pdgfra', 'S100a4')
#mural cells
markers = c('Des', 'Mcam', 'Tagln', 'Notch3', 'Pdgfrb', 'Anpep')
#candidate
markers = cand

p <- list()

for(g in markers){
            plot.df <- cbind(umap, RNA[g,])
            colnames(plot.df)[3] <- "norm.exp"
        	plot.df <- plot.df[order(plot.df$norm.exp, decreasing = FALSE), ] # reorder by exp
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
    filename = paste0("Dnm1l","_markers_UMAP.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/RNA_marker_UMAP"
)

```
