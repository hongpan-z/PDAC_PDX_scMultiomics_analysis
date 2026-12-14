# ============================================================
# Source     : scripts/230810_BARTsc_multiome.R
# Analysis   : 04_bartsc_key_regulators
# Manuscript : Supp Fig 4 - BARTsc ATAC input
# Note       : Mouse variant (mm10) excluded; manuscript reports human cells only.
# ============================================================
# prepare scATAC-seq input
sample_name <- "395_human"
main_dir <- "/gpfs/gpfs0/project/zanglab_project/hz9fq/PDX_project/human_PDX_multiome/Seurat_workspace/395_human_multimodal/"
rds_file <- "multimodal_395_human_combined.rds"

setwd(main_dir)

proj <- readRDS("multimodal_395_human_combined.rds")

mtx <- proj@assays$ATAC@data

meta <- proj@meta.data

binary_all <- c()

for (c in levels(proj@meta.data$renamed_clusters)) {
    barcodes_used <- rownames(meta)[which(meta$renamed_clusters == c)]
    cutoff <- ceiling(length(barcodes_used) * 0.01)
    binary <- apply(mtx[, barcodes_used], 1, function(x) {
        return(as.numeric(length(x[which(x > 0)]) >= cutoff))
    })
    print(table(binary)[2])
    binary_all <- c(binary_all, binary)
}

binary_df <- as.data.frame(matrix(binary_all, ncol = length(levels(proj@meta.data$renamed_clusters))))
colnames(binary_df) <- levels(proj@meta.data$renamed_clusters)

ranges <- as.data.frame(proj@assays$ATAC@ranges)

options(scipen = 200)

dir.create("all_peaks_accessibility")

for (c in levels(proj@meta.data$renamed_clusters)) {
    bed <- ranges
    bed$signal <- binary_df[, c]
    bed <- bed[, c("seqnames", "start", "end", "width", "signal", "strand")]
    write.table(bed, paste0("all_peaks_accessibility/", sample_name, "_cluster_", c, ".bed"),
        row.names = F, col.names = F, quote = F, sep = "\t"
    )
}

# run BARTsc (bimodal mode)
setwd("/project/zanglab_project/hz9fq/BARTsc_project/R_package/BARTsc")

library(devtools)
load_all()
load_bart2(condaenv = "env3.9")

setwd(main_dir)
dir.create("BARTsc")

list.files(paste0(main_dir, "cluster_DEG/"))

for (c in c(1:14)) {
    geneset <- read.table(paste0(main_dir, "cluster_DEG/", "cluster_", c, "_marker_genelist.txt"))$V1

    region <- read.table(paste0(main_dir, "all_peaks_accessibility/", sample_name, "_cluster_", c, ".bed"), sep = "\t")

    bart_obj <- Bart("bimodal", "hg38",
        gene_data = geneset,
        region_data = region
    )

    bart_obj <- runBartGeneSet(bart_obj)
    bart_obj <- runBartRegion(bart_obj)

    bart_obj <- refineRNAWithATAC(bart_obj)
    bart_obj <- predictTF(bart_obj, "bimodal")

    geneset_out <- bart_obj@result$geneset$stats

    bimodal_out <- bart_obj@result$bimodal$stats

    write.table(
        geneset_out,
        paste0("BARTsc/", sample_name, "_cluster_", c, "_geneset", ".txt"),
        sep = "\t",
        row.names = F,
        col.names = T,
        quote = F
    )

    write.table(
        bimodal_out,
        paste0("BARTsc/", sample_name, "_cluster_", c, "_bimodal", ".txt"),
        sep = "\t",
        row.names = F,
        col.names = T,
        quote = F
    )
}
