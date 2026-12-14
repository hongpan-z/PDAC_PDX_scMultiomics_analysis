# ============================================================
# Source     : scripts/220518_comprehensive_visualization.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1B-K - Clustering/marker visualization
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220518_comprehensive_visualization_395.R
# Branch overrides: 395 branch dropped: it prepends the excluded KEGG-metabolism module; use 395 paths/project if needed.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(Seurat)
library(Signac)
library(ggplot2)
library(RColorBrewer)
library(viridis)

setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")
proj <- readRDS("multimodal_366_human_combined.rds")


#Bart plot indicating cluster composition
bar.vec <- c()
for(c in levels(proj@meta.data$renamed_clusters)){
    n_pcell <- length(which(proj@meta.data$renamed_clusters==c & proj@meta.data$orig.ident=="R366P_human"))
    
    n_mcell <- length(which(proj@meta.data$renamed_clusters==c & proj@meta.data$orig.ident=="R366M_human"))

    percent_p <- round(n_pcell/(n_pcell+n_mcell),4)
    percent_m <- round(n_mcell/(n_pcell+n_mcell),4)

    bar.vec <- c(bar.vec, c, "P", n_pcell, percent_p)
    bar.vec <- c(bar.vec, c, "M", n_mcell, percent_m)
}

bar.df <- as.data.frame(matrix(bar.vec, ncol=4, byrow=T))
colnames(bar.df) <- c("cluster", "condition", "cell", "percent")

bar.df$condition <- factor(bar.df$condition, levels=c("M","P"))
bar.df$percent <- as.numeric(bar.df$percent)

#order clusters by primary cell percentage
tmp.df <- bar.df[which(bar.df$condition=="P"),]
tmp.df <- tmp.df[order(tmp.df$percent,decreasing=F),]

bar.df$cluster <- factor(bar.df$cluster, levels=tmp.df$cluster)
bar.df <- bar.df[order(bar.df$cluster),]

p1 <- ggplot(bar.df, aes(x=cluster, y=percent, fill=condition)) + 
    geom_bar(stat="identity", width = 0.6) + 
    scale_fill_manual(values = c("#0571b0","#ca0020")) +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line.x=element_line(),axis.line.y=element_blank(), axis.title=element_blank(), panel.border = element_blank(), axis.ticks.y = element_blank(), 
    axis.text.y=element_text(size=16), plot.margin = margin(1, 1, 1, 1, "cm"), aspect.ratio=5) + 
    coord_flip()

ggsave("cell_condition.pdf",plot=p1,path="result_plots/comprehensive_visual")

#Dot plot indicating cluster size
c_size <- table(proj@meta.data$renamed_clusters)

dot.df <- as.data.frame(c_size)
colnames(dot.df) <- c("cluster", "size")

dot.df$cluster <- factor(dot.df$cluster, levels=tmp.df$cluster)
dot.df <- dot.df[order(dot.df$cluster),]

p2 <- ggplot(dot.df, aes(x=1, y=cluster)) + 
geom_point(aes(size=size), color="grey") +
theme_bw() +
theme(legend.position=c(0.3, 0.5), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line=element_blank(), axis.text=element_blank(), axis.ticks=element_blank(), axis.title=element_blank(), panel.border = element_blank(),
plot.margin = margin(1, 1, 1, 1, "cm"))

ggsave("cluster_size.pdf",plot=p2,path="result_plots/comprehensive_visual")

#Dot plot of gene expression
#color: scaled expression
#size: detection rate

#read in marker genes
gene_list <- c()
for(c in rev(tmp.df$cluster)){
    tryCatch({
        list <- read.table(paste0("cluster_DEG/cluster_",c,"_marker_genelist.txt"), header=F)$V1
        gene_list <- c(gene_list,list[1:3])
    }, error = function(e){
        print(e)
    })   
}

gene_list = unique(gene_list)

#EMT inducer
whole_gene_anno <- rownames(RNA@counts)

EMT_inducer_marker_family = c("TGFB", "BMP", "VEGF", "IGF1", "WNT","NOTCH")

family2Gene = function(marker, request){
    match.vec <- c()
    #iterate marker list
    for(gene in marker){
        pattern <- paste0("^",gene)
        res <- grep(pattern,x=request,value=TRUE)
        #record positions of request list with match
        match.vec <- c(match.vec, res)
    }
    
    match.vec <- unique(match.vec)

    return(match.vec)
}

gene_list <- family2Gene(EMT_inducer_marker_family, whole_gene_anno)
gene_list <- c("TGFB1", "TGFB2", "TGFBR1", "TGFBI", "BMPR2", "BMP2K","VEGFA","VEGFB","VEGFC","VEGFD","IGF1", "WNT2B", "WNT7B", "NOTCH1", "NOTCH2", "NOTCH3")

#EMT regulator
EMT_regulator_marker_family = c("TWIST","ZEB", "SNAI")
EMT_regulator_marker_gene <- c("MMP2", "MMP9", "MMP13", "MMP14", "MMP1", "MMP3", "MIR9-3HG", "VIM")
gene_list <- c(family2Gene(EMT_regulator_marker_family, whole_gene_anno), EMT_regulator_marker_gene)

#Epi and Mes
Epi_marker_gene = c("CDH1", "CDH2", "EPCAM", "MUC1")
Mes_marker_gene = c("SPARC", "ZEB2", "COL3A1")
gene_list <- c(Epi_marker_gene, Mes_marker_gene)

#CSC
CSC_TF_gene = c("SOX2", "POU5F1", "BMI1", "NANOG", "STAT3", "STAT5A", "STAT5B", "TP63", "KLF4", "MYC", "TWIST1", "TWIST2")
Pancreas_csc_surface_marker = c("CD44", "PROM1", "CD24", "FLOT2")
gene_list <- c(CSC_TF_gene, Pancreas_csc_surface_marker)

RNA <- GetAssay(proj, assay="RNA")
cnt.mtx <- RNA@counts[gene_list,]
norm.mtx <- RNA@data[gene_list,]

dot.vec = c()

for(g in gene_list){
    for(c in levels(proj@meta.data$renamed_clusters)){
        cellname <- rownames(proj@meta.data)[which(proj@meta.data$renamed_clusters == c)]

        sub.cnt <- cnt.mtx[g,cellname]
        prop <- length(which(sub.cnt>0)) / length(sub.cnt)

        avg.exp <- mean(norm.mtx[g,cellname])

        dot.vec <- c(dot.vec, g, c, avg.exp, prop)
    }
}

dot.df <- as.data.frame(matrix(dot.vec, ncol=4, byrow=T))

colnames(dot.df) <- c("gene", "cluster", "avg.exp", "proportion")

dot.df$gene <- factor(dot.df$gene, levels=gene_list)
dot.df$cluster <- factor(dot.df$cluster, levels=tmp.df$cluster)
dot.df$avg.exp <- as.numeric(dot.df$avg.exp)
dot.df$proportion <- as.numeric(dot.df$proportion)

p3 <- ggplot(dot.df, aes_string(x="gene", y="cluster")) + 
geom_point(aes_string(size="proportion", color="avg.exp")) +
scale_color_gradientn(colors = rev(viridis(7))) +
scale_x_discrete(guide = guide_axis(angle = 90)) +
theme_bw() +
theme(axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(), panel.grid.minor = element_blank()) +
coord_fixed(ratio=2)

ggsave("CSC_marker_gene.pdf",plot=p3,path="result_plots/comprehensive_visual")

#brewer.pal(7, "YlOrBr")


#Dot plot of motif enrichment
#color: deviation
#size: proportion of cells with deviation greater than 0
chromvar <- GetAssay(proj, assay="chromvar")
deviation.mtx <- chromvar@data

rownames(deviation.mtx) <-  ConvertMotifID(proj, assay="ATAC", id = rownames(deviation.mtx))

#marker TF
motif_list = c("HNF1A", "HNF1B", "HNF4A", "FOS", "FOS::JUN", "JUN(var.2)", "MEIS1", "SOX2", "POU5F1B", "FOXN3", "FOXA3", "ELF5", "GATA2", "GATA4", "NKX2-3", "TFDP1", "ETV1", "SNAI3", "SNAI1", "RUNX2", "TP53", "TP63")

#EMT TFs
TF_list = c("SMAD", "TWIST", "ZEB", "SNAI")
motif_list <- family2Gene(TF_list, rownames(deviation.mtx))

#CSC TFs
csc_TF_motif = c("SOX2","STAT3")
motif_list <- c(csc_TF_motif, family2Gene(c("POU5F1", "TP63", "KLF4", "MYC", "TWIST"), rownames(deviation.mtx)))

deviation.mtx <- deviation.mtx[motif_list,]

#matrix clustering
hclust_res <- hclust(dist(deviation.mtx))
motif_list <- motif_list[hclust_res$order]

dot.vec = c()

for(m in motif_list){
    for(c in levels(proj@meta.data$renamed_clusters)){
        cellname <- rownames(proj@meta.data)[which(proj@meta.data$renamed_clusters == c)]

        sub.dev <- deviation.mtx[m,cellname]
        prop <- round(length(which(sub.dev>0)) / length(sub.dev),4)

        avg.dev <- round(mean(sub.dev),4)

        dot.vec <- c(dot.vec, m, c, avg.dev, prop)
    }
}

dot.df <- as.data.frame(matrix(dot.vec, ncol=4, byrow=T))

colnames(dot.df) <- c("motif", "cluster", "avg.dev", "proportion")

dot.df$motif <- factor(dot.df$motif, levels=motif_list)
dot.df$cluster <- factor(dot.df$cluster, levels=tmp.df$cluster)
dot.df$avg.dev <- as.numeric(dot.df$avg.dev)
dot.df$proportion <- as.numeric(dot.df$proportion)

p4 <- ggplot(dot.df, aes_string(x="motif", y="cluster")) + 
geom_point(aes_string(size="proportion", color="avg.dev")) +
scale_color_gradient2(low = "#0571b0", mid = "white", high = "#ca0020", midpoint = 0) +
scale_x_discrete(guide = guide_axis(angle = 90)) +
theme_bw() +
theme(axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(), panel.grid.minor = element_blank()) +
coord_fixed(ratio=2)

ggsave("CSC_TF.pdf",plot=p4,path="result_plots/comprehensive_visual")
