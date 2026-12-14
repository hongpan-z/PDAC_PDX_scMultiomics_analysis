# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Set up
# Code block : 2 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
library(ArchR)
library(parallel)
set.seed(1)

## Setting default number of Parallel threads
addArchRThreads(threads = 32)
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/395M_GRCh38/outs/"

inputFiles <- paste0(path_to_raw_data,"atac_fragments.tsv.gz")
names(inputFiles)<-c("395M_human_ATAC")

addArchRGenome("hg38")

