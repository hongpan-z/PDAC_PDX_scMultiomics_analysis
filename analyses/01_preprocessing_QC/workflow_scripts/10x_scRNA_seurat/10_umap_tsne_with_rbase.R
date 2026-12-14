# ============================================================
# Source doc : workflow/10x_scRNA_seurat.md
# Section    : UMAP / tSNE with Rbase
# Code block : 10 of 14
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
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
