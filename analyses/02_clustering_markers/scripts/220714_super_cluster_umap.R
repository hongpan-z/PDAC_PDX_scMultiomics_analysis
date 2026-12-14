# ============================================================
# Source     : scripts/220714_super_cluster_umap.R
# Analysis   : 02_clustering_markers
# Manuscript : Fig 1B/E - Super-cluster UMAP
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/220714_super_cluster_umap_395.R
# Branch overrides: 395 branch dropped: subset missing super-cluster UMAP and cell-number bar plot.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(ggplot2)

proj <- SetIdent(proj, value = "super_clusters")

umap <- as.data.frame(proj@reductions$wnn.umap@cell.embeddings)
colnames(umap) <- c("UMAP_1","UMAP_2")
umap$clusters <- Idents(proj)

pallete <- c("#bd5e62", "#49ae8a", "#d64489", "#7ca343", "#885fcd", "#c28c42", "#6588ca", "#ce5235", "#da8bd1", "#9e5090")

p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=0.5) +
scale_color_manual(values=pallete) + 
labs(color="super cluster") +
theme(aspect.ratio=1)

ggsave("super_clusters_UMAP.pdf", plot=p, path="result_plots")

#plot clusters with labels
#calculate center point of each cluster
center_coord <- data.frame(matrix(ncol = 3, nrow = 0))

for(c in names(table(umap$clusters))){
    sub_umap <- umap[which(umap$clusters==c),]
    center_coord <- rbind(center_coord, c(mean(sub_umap$UMAP_1), mean(sub_umap$UMAP_2), c))
}

colnames(center_coord) <- c("UMAP_1", "UMAP_2", "clusters")
center_coord$UMAP_1 <- as.numeric(center_coord$UMAP_1)
center_coord$UMAP_2 <- as.numeric(center_coord$UMAP_2)

p <- ggplot(umap, aes(x=UMAP_1, y=UMAP_2, color=clusters)) + geom_point(size=0.5) +
scale_color_manual(values=pallete) + theme(aspect.ratio=1) + geom_text(data=center_coord, aes(x=UMAP_1, y=UMAP_2, label=clusters), color="black", size=9)

ggsave("super_clusters_UMAP_numbered.pdf", plot=p, path="result_plots")


#cell number bar plot
number.df <- as.data.frame(table(Idents(proj)))
colnames(number.df) <- c("super_cluster", "number")

number.df$super_cluster <- factor(number.df$super_cluster, levels=rev(levels(number.df$super_cluster)))

p<-ggplot(data=number.df, aes(x=super_cluster, y=number, fill=super_cluster)) +
  geom_bar(stat="identity") + 
  scale_fill_manual(values=pallete) + 
  theme(aspect.ratio=1) +
  labs(x="super cluster", y="cell number", fill="super cluster") +
  coord_flip() +
  theme_bw()

ggsave("super_clusters_cell_number_barplot.pdf", plot=p, path="result_plots")
