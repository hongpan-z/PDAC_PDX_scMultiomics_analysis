# ============================================================
# Source     : scripts/221104_get_reads_from_Arrow_fragment_size_distribution.R
# Analysis   : 01_preprocessing_QC
# Manuscript : Methods / QC - ATAC QC
# ============================================================
setwd("/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_human_combined")

library(ArchR)
set.seed(1)
proj <- loadArchRProject(path = "366_human_combined_ATAC")

options(scipen = 200)
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)

cellnames<-rownames(Cdata[which(Cdata$Sample=="366M_human_ATAC"),])
#getArrowFiles(ArchRProj = NULL)
frag1<-getFragmentsFromArrow(
    ArrowFile = "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_human_combined/366_human_combined_ATAC/ArrowFiles/366M_human_ATAC.arrow",
    cellNames = cellnames,
    verbose = TRUE,
)

cellnames<-rownames(Cdata[which(Cdata$Sample=="366P_human_ATAC"),])
frag2<-getFragmentsFromArrow(
    ArrowFile = "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_human_combined/366_human_combined_ATAC/ArrowFiles/366P_human_ATAC.arrow",
    cellNames = cellnames,
    verbose = TRUE,
)

fragOut<-c(frag1,frag2)

df <- as.data.frame(fragOut)
df$name="*"
df <- df[,c("seqnames","start","end","name","width","strand")]
#bed format 0-based coordinate system
df$start <- df$start-1

write.table(df, file=paste0("../366_all_combined/fragment/366_human_fragment.bed"), quote=F, sep="\t", row.names=F, col.names=F)

fraglength_tumor <- df$width

#mouse fragments
setwd("/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366M_mouse")

proj <- loadArchRProject(path = "366M_mouse_ATAC")
options(scipen = 200)
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellnames<-rownames(Cdata)
frag1<-getFragmentsFromArrow(
    ArrowFile = "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366M_mouse/366M_mouse_ATAC/ArrowFiles/366M_mouse_ATAC.arrow",
    cellNames = cellnames,
    verbose = TRUE,
)

setwd("/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366P_mouse")

proj <- loadArchRProject(path = "366P_mouse_ATAC")
options(scipen = 200)
Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
cellnames<-rownames(Cdata)
frag2<-getFragmentsFromArrow(
    ArrowFile = "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366P_mouse/366P_mouse_ATAC/ArrowFiles/366P_mouse_ATAC.arrow",
    cellNames = cellnames,
    verbose = TRUE,
)

fragOut<-c(frag1,frag2)

df <- as.data.frame(fragOut)
df$name="*"
df <- df[,c("seqnames","start","end","name","width","strand")]
#bed format 0-based coordinate system
df$start <- df$start-1

write.table(df, file=paste0("../366_all_combined/fragment/366_mouse_fragment.bed"), quote=F, sep="\t", row.names=F, col.names=F)

fraglength_nontumor <- df$width


#plot fragment size distributions
rm(frag1)
rm(frag2)
rm(fragOut)

df1 <- data.frame(length=fraglength_tumor, group="Tumor")
df2 <- data.frame(length=fraglength_nontumor, group="TME")
plot.df <- rbind(df1,df2)

plot.df$group <- factor(plot.df$group, levels=c("Tumor", "TME"))

p <- ggplot(plot.df, aes(x=length, color=group)) + 
geom_density() +
scale_color_manual(values=c("#b2182b", "#2166ac")) +
xlim(0,800) +
labs(x="Fragment length(bp)", y="Percentage of Fragments", color="") +
theme_bw() +
theme(aspect.ratio=2/3, text = element_text(size = 15))

ggsave("fragment_size_distribution.pdf", plot=p, path="../366_all_combined/result_plots")


