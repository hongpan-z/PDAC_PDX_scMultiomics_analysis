# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : Motif Enrichment (ChromVAR)
# Code block : 13 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/Seurat_multimodal_analysis_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human; R366M_human/R366P_human -> R395M_human/R395P_human; add set.seed(1); 12-color palette; cluster count 12.
# ============================================================
library(Seurat)
library(Signac)
library(chromVAR)
library(dplyr)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)

proj <- readRDS("multimodal_366_human_combined.rds")

# Scan the DNA sequence of each peak for the presence of each motif, and create a Motif object
DefaultAssay(proj) <- "ATAC"
pwm_set <- getMatrixSet(x = JASPAR2020, opts = list(species = "Homo sapiens", all_versions = FALSE))
#it's a binary matrix, could be numeric by setting parameter score or use.counts
motif.matrix <- CreateMotifMatrix(features = granges(proj), pwm = pwm_set, genome = 'hg38', use.counts = FALSE)
motif.object <- CreateMotifObject(data = motif.matrix, pwm = pwm_set)
proj <- SetAssayData(proj, assay = 'ATAC', slot = 'motifs', new.data = motif.object)

# Note that this step can take 30-60 minutes 
proj <- RunChromVAR(
  object = proj,
  genome = BSgenome.Hsapiens.UCSC.hg38
)

saveRDS(proj,"multimodal_366_human_combined.rds")
