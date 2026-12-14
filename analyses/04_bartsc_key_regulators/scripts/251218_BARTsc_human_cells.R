# ============================================================
# Source     : scripts/251218_BARTsc_human_cells.R
# Analysis   : 04_bartsc_key_regulators
# Manuscript : Supp Fig 4A - BARTsc key regulators
# ------------------------------------------------------------
# Collapsed branch: scripts/branches/251218_BARTsc_human_cells_395.R
# Branch overrides: setwd/readRDS -> 395_human_multimodal; name='395_human'; cell_types_used 1..12; saveRDS 395_human_bartsc.rds.
# The primary code below is unchanged; apply the overrides to reproduce the branch.
# ============================================================
library(BARTsc)
library(Seurat)
library(Signac)

load_bart2()

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/366_human_multimodal")
proj <- readRDS("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/multimodal_366_human_combined.rds")

bimodal_proj <- bartsc(
	name = "366_human", genome = "hg38",
	cell_types_used = c("1", "2", "3", "4", "5", "6", "7", "8", "9"),
	label = get_label_from_Seurat(proj, "renamed_clusters"),
	RNA_cnt_matrix = get_RNA_cnt_from_Seurat(proj),
    ATAC_cnt_matrix = get_ATAC_cnt_from_Seurat(proj),
	peaks = get_peaks_from_Seurat(proj)
)

bimodal_proj <- normalize_RNA(bimodal_proj)
bimodal_proj <- normalize_ATAC(bimodal_proj)

saveRDS(bimodal_proj, "366_human_bartsc.rds")

# find cell type signature genes (DEGs)
bimodal_proj <- find_signature_genes(
    bimodal_proj,
    min.pct = 0.1,
    min.diff.pct = -Inf,
    log2fc.thr = 1,
    pval.thr = NULL,
    padj.thr = 0.05,
    auc.thr = 0,
    max.cells.per.ident = Inf
)

# find pairwise DEG
bimodal_proj <- find_pairwise_deg(
    bimodal_proj,
    min.pct = 0.1,
    min.diff.pct = -Inf,
    log2fc.thr = 1,
    pval.thr = NULL,
    padj.thr = 0.05,
    auc.thr = 0,
    max.cells.per.ident = Inf
)

# find cell type signature peaks (DARs)
bimodal_proj <- find_signature_peaks(
       bimodal_proj,
       min.pct = 0.1,
       min.diff.pct = -Inf,
       log2fc.thr = 0.25,
       pval.thr = NULL,
       padj.thr = 0.05,
       auc.thr = 0.5,
       max.cells.per.ident = Inf
)

# find pairwise DAR
bimodal_proj <- find_pairwise_dar(
    bimodal_proj,
    min.pct = 0.1,
    min.diff.pct = -Inf,
    log2fc.thr = 0.25,
    pval.thr = NULL,
    padj.thr = 0.05,
    auc.thr = 0.5,
    max.cells.per.ident = Inf
)

saveRDS(bimodal_proj, "366_human_bartsc.rds")

options("mc.cores" = 6)
# Cell type signature analysis
bimodal_proj <- run_signature_bimodal(bimodal_proj)
saveRDS(bimodal_proj, "366_human_bartsc.rds")

bimodal_proj <- calc_crossCT_auc_bimodal(bimodal_proj)
bimodal_proj <- crossCT_test(bimodal_proj, mod = "bimodal")
saveRDS(bimodal_proj, "366_human_bartsc.rds")

bimodal_proj <- find_key_regulators(bimodal_proj, mod = "bimodal", min.N.profile = 1)
saveRDS(bimodal_proj, "366_human_bartsc.rds")
