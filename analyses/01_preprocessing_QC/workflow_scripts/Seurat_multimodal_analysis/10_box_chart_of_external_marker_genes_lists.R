# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : box chart of external marker genes lists
# Code block : 10 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
p <- list()

for(g in markers){
    exp.df <- as.data.frame(cbind(RNA[g,], Idents(proj)))
    colnames(exp.df) <- c("norm.exp", "clusters")
    exp.df$clusters <- factor(exp.df$clusters,levels=names(table(exp.df$clusters)))
    p[[g]] <- ggplot(data=exp.df, aes(x=clusters, y=norm.exp, fill=clusters)) +
    geom_boxplot(width=0.3, outlier.alpha = 0.5) +
    scale_fill_manual(values = c("#7ea342","#c35abc","#4aab83","#cf416d","#678ecd","#c18c40","#7a65cb","#ca5b3f","#bf7096")) +
    stat_summary(fun="mean", geom="point", shape=3, size=2, stroke=1, color="blue") +
    ggtitle(g) +
    theme(aspect.ratio=1/2)
}

dir.create("result_plots/RNA_marker_box")
ggsave(
    filename = paste0(filename,"_markers_box.pdf"), 
    plot = marrangeGrob(p, nrow=1, ncol=1),
    path = "result_plots/RNA_marker_box"
)

