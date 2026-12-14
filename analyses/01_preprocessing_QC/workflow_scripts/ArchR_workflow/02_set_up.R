# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Set up
# Code block : 2 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
#
# PDX395 alternative (collapsed branch): workflow/workflow_branches/ArchR_workflow_395.md
# Overrides: 366M/366P/366_human -> 395M/395P/395_human in paths, inputFiles names, outputDirectory, and loadArchRProject.
# ============================================================
library(ArchR)
library(parallel)
set.seed(1)

## Setting default number of Parallel threads
addArchRThreads(threads = 32)
path_to_raw_data <- "/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_GRCh38/outs/"

inputFiles <- paste0(path_to_raw_data,"atac_fragments.tsv.gz")
names(inputFiles)<-c("366M_human_ATAC")

addArchRGenome("hg38")

