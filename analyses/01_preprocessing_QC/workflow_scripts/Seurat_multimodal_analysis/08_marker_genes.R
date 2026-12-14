# ============================================================
# Source doc : workflow/Seurat_multimodal_analysis.md
# Section    : marker genes
# Code block : 8 of 17
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#candidates from Xiaolong
cand <- c('NRN1', 'DNMT3A', 'HNF4A', 'HNF1B')

#lipid droplet genes from Sara
lipiddrop <- c("PLIN2", "RALA", "DGAT1", "PLD1")

#AP-1
markers <- c("FOS", "FOSL1", "FOSL2", "FOSB", "JUN", "JUNB", "JUND")

#HNF
markers <- c("HNF1A", "HNF1B", "HNF4A", "HNF4G")

# Hypoxia
markers <- c('NSD2', 'KDM2A', 'PTPA', 'ILKAP', 'HIF1A', 'ARNT')

markers <- c('PCDH7', 'MMS22L', 'DDX60L', 'LINC01060', 'BTNL8')

# vicki's focus
markers <- c("DNM1L")
