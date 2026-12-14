# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Motif Enrichment (ChromVAR)
# Code block : 23 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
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
