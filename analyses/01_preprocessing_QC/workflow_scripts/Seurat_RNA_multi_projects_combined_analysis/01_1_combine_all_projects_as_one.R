# ============================================================
# Source doc : workflow/Seurat_RNA_multi_projects_combined_analysis.md
# Section    : 1. combine all projects as one
# Code block : 1 of 7
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
setwd("/scratch/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_human_cells_combined")
library(Seurat)

R366M_human <- readRDS("../366M_human/R366M_human.rds")
R366P_human <- readRDS("../366P_human/R366P_human.rds")
R395M_human <- readRDS("../395M_human/R395M_human.rds")
R395P_human <- readRDS("../395P_human/R395P_human.rds")

#By default, merge() will combine the Seurat objects based on the raw count matrices, erasing any previously normalized and scaled data matrices. 
combined.proj <- merge(x = R366M_human, y = c(R366P_human,R395M_human,R395P_human), add.cell.ids = c("366M_human", "366P_human","395M_human","395P_human"), project = "all_human_combined")

saveRDS(combined.proj,"all_human_combined.rds")
#combined.proj <- readRDS("all_human_combined.rds")
