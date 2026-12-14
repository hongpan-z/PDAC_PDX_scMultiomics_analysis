# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Creating arrow files
# Code block : 3 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#read in barcode list
bc <- read.csv(paste0(path_to_raw_data,"filtered_feature_bc_matrix/barcodes_filtered_GRCh38.csv"),header=F)
bc <- bc$V1

#read in and calculate GeneScore at the same time
ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 4, #Dont set this too high because you can always increase later;4 for human, 3 for mouse
  filterFrags = 1000, 
  addTileMat = TRUE,
  addGeneScoreMat = TRUE,
  validBarcodes = bc
)

ArrowFiles

