# ============================================================
# Source     : scripts/221104_ATAC_signal_around_TSS_linechart.R
# Analysis   : 01_preprocessing_QC
# Manuscript : Methods / QC - ATAC QC
# ============================================================
library(ggplot2)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment")

peak.df <- read.table("366_human.peak2kbNearby_100bp.bed", header=F)
hs.signal.df <- peak.df[,7:46]
hs.mean.signal <- apply(hs.signal.df,2,mean)

peak.df <- read.table("366_mouse.peak2kbNearby_100bp.bed", header=F)
mm.signal.df <- peak.df[,7:46]
mm.mean.signal <- apply(mm.signal.df,2,mean)

hg.plot.df <- data.frame(window=seq(-1950,1950,100), signal=hs.mean.signal, group="Tumor")
mm.plot.df <- data.frame(window=seq(-1950,1950,100), signal=mm.mean.signal, group="TME")

plot.df <- rbind(hg.plot.df, mm.plot.df)
plot.df$group <- factor(plot.df$group, levels=c("Tumor", "TME"))

p <- ggplot(data=plot.df, aes(x=window, y=signal, group=group)) +
  geom_line(aes(color=group)) +
  scale_color_manual(values=c("#b2182b", "#2166ac")) +
  labs(x="Distance from TSS(bp)", y="Average signal intensity", color="") +
  geom_vline(xintercept = 0, linetype="dashed", 
                color = "black", size=.5) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), aspect.ratio=1, text = element_text(size = 20))

ggsave("signal_around_TSS_linechart.pdf", plot=p, path="../result_plots")

