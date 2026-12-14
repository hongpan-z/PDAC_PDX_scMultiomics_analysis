# ============================================================
# Source doc : workflow/Seurat_multimodal_multi_projects_combined_analysis.md
# Section    : Create a scRNA-seq object
# Code block : 1 of 12
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#Create an object with RNA-seq data first
#QC has been done using Seurat(RNA-seq) and ArchR(ATAC-seq)
library(Seurat)
library(Signac)
library(dplyr)
library(ggplot2)

setwd("/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/all_mouse_cells_multimodal_combined")
library(Seurat)

R366M_mouse <- readRDS("../366M_mouse/R366M_mouse.rds")
R366P_mouse <- readRDS("../366P_mouse/R366P_mouse.rds")
R395M_mouse <- readRDS("../395M_mouse/R395M_mouse.rds")
R395P_mouse <- readRDS("../395P_mouse/R395P_mouse.rds")

#By default, merge() will combine the Seurat objects based on the raw count matrices, erasing any previously normalized and scaled data matrices. 
combined.proj <- merge(x = R366M_mouse, y = c(R366P_mouse,R395M_mouse,R395P_mouse), add.cell.ids = c("366M_mouse", "366P_mouse","395M_mouse","395P_mouse"), project = "all_mouse_combined")

