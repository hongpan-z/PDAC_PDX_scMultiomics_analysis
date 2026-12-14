# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Marker peaks
# Code block : 13 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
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

