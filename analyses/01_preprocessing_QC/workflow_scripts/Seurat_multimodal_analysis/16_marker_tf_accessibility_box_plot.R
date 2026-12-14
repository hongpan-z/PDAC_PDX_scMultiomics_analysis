# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Marker TF accessibility box plot
# Code block : 16 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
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

