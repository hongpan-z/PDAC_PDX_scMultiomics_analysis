# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Percentage stacked bar plot
# Code block : 7 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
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

