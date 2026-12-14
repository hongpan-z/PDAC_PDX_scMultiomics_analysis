# ============================================================
# Source     : scripts/220601_KEGG_pathways_genes.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Supp Fig 2C-D - KEGG pathway deviation
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220601_KEGG_pathways_genes_395.R
# Branch overrides: setwd/readRDS -> 395_human_multimodal; orig.ident R395P_human/R395M_human.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(gage)
data(kegg.gs)
data(egSymb)

# pathways to use from KEGG website
pathways_used = list(
    Focal_adhesion = c(04510),
    Endoplasmic_reticulum = c(04141),
    Cell_cycle = c(04110)

)

kegg <- download_KEGG("hsa", keggType = "KEGG", keyType = "kegg")
pathid <- as.numeric(substr(kegg[[2]]$from,4,8))

pathways.df <- kegg[[2]]
rownames(pathways.df) <- pathways.df$from
pathways.df$id <- substr(pathways.df$from,4,8)
pathways.df <- pathways.df[,c(2,3)]
colnames(pathways.df)[1] <- "name"

pathways.df$group <- 0

#retireve all selected pathways
for(i in 1:length(pathways_used)){
    pathways.df$group[which(as.numeric(pathways.df$id)%in%pathways_used[[i]])] <- names(pathways_used)[i]
}

pathways_used.df <- pathways.df[which(pathways.df$group!=0),]

#save the pathway table
write.table(pathways_used.df,"/project/zanglab_project/hz9fq/KEGG_pathways/KEGG_pathways_used.txt",quote=FALSE,sep='\t')

#collect genes of selected pathways
#convert entrez id in each pathway to gene symbol
gene_table <- kegg[[1]]
pathway_genes.li<- list()
for(p in rownames(pathways_used.df)){
    entrezID <- gene_table$to[which(gene_table$from==p)]
    tmptable <- select(org.Hs.eg.db, keys = entrezID, columns = c("ENTREZID", "SYMBOL"), keytype = "ENTREZID")
    pathway_genes.li[[p]] <- na.omit(tmptable$SYMBOL)
}

#save the list
saveRDS(pathway_genes.li, "/project/zanglab_project/hz9fq/KEGG_pathways/KEGG_pathway_genes.rds")


#############################################
#gene expression comprehensive visualization#
#############################################
library(Seurat)
library(Signac)
library(ggplot2)
library(RColorBrewer)
library(viridis)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal")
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


#Dot plot of gene expression
#color: scaled expression
#size: detection rate

#read in pathway table and gene list
pathways_used.df <- read.table("/project/zanglab_project/hz9fq/KEGG_pathways/KEGG_pathways_used.txt", row.names=1, sep="\t", colClasses = "character")
pathway_genes.li <- readRDS("/project/zanglab_project/hz9fq/KEGG_pathways/KEGG_pathway_genes.rds")

#read in all signature genes
siglist <- c()
clusterlist <- c()
for(c in rev(tmp.df$cluster)){
    tryCatch({
        list <- read.table(paste0("cluster_DEG/cluster_",c,"_marker_genelist.txt"), header=F)$V1
        siglist <- c(siglist,list)
        clusterlist <- c(clusterlist,rep(c,length(list)))
    }, error = function(e){
        print(e)
    })   
}

sig.df <- data.frame(gene=siglist,cluster=clusterlist)

siglist <- unique(siglist)


#select signature genes that are in the pathways
groups <- unique(pathways_used.df$group)

gene_li <- list()
for(i in groups){
    pathways_ingroup <- rownames(pathways_used.df[which(pathways_used.df$group == i),])

    tmp <- c()
    for(j in pathways_ingroup){
        intergene <- intersect(pathway_genes.li[[j]], siglist)
        if(length(intergene)==0){
            next
        }

        if(length(intersect(intergene,tmp)) > 0){
            names(tmp)[which(tmp%in%intergene)] <- paste0(names(tmp)[which(tmp%in%intergene)],"_",substr(j,4,8))
        }

        if(length(setdiff(intergene,tmp) > 0)){
            uniqgene <- intergene[which(!intergene%in%tmp)]
            names(uniqgene) <- paste0(uniqgene,"_",substr(j,4,8))
            tmp <- c(tmp,uniqgene)
        }
    }

    gene_li[[i]] <- tmp

    print(length(gene_li[[i]]))
}

dir.create("result_plots/comprehensive_visual/KEGG_pathway")

RNA <- GetAssay(proj, assay="RNA")

for(i in names(gene_li)){
    gene_list <- gene_li[[i]]

    if(length(gene_list)==0){
        next
    }

    if(length(gene_list)==1){
        cnt.mtx <- matrix(RNA@counts[gene_list,],nrow=1)
        rownames(cnt.mtx) <- gene_list
        colnames(cnt.mtx) <- colnames(RNA@counts)
        norm.mtx <- matrix(RNA@data[gene_list,],nrow=1)
        rownames(norm.mtx) <- gene_list
        colnames(norm.mtx) <- colnames(RNA@data)
    }else{
        cnt.mtx <- RNA@counts[gene_list,]
        norm.mtx <- RNA@data[gene_list,]
    }


    #matrix clustering
    if(length(gene_list)>2){
        hclust_res <- hclust(dist(norm.mtx))
        gene_list <- gene_list[hclust_res$order]
    }
    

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

    #factor level is as same as the order of gene_list
    dot.df$gene <- factor(dot.df$gene, levels=gene_list)
    dot.df$cluster <- factor(dot.df$cluster, levels=tmp.df$cluster)
    dot.df$avg.exp <- as.numeric(dot.df$avg.exp)
    dot.df$proportion <- as.numeric(dot.df$proportion)

    tmp.sig.df <- sig.df[which(sig.df$gene%in%gene_list),]

    p3 <- ggplot(dot.df, aes_string(x="gene", y="cluster")) + 
        geom_point(aes_string(size="proportion", color="avg.exp")) +
        scale_color_gradientn(colors = rev(viridis(7))) +
        scale_x_discrete(guide = guide_axis(angle = 90), labels=names(gene_list)) +
        geom_point(data = tmp.sig.df, aes_string(x="gene", y="cluster"),color="white", shape = 3) + 
        guides(size = guide_legend(order = 1)) +
        theme_bw() +
        theme(aspect.ratio = 0.5,
        axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(), panel.grid.minor = element_blank())
        # coord_fixed(ratio=2)

    ggsave(paste0(i,"_signature_gene.pdf"),plot=p3,path="result_plots/comprehensive_visual/KEGG_pathway", height=5, width=7)
}
