#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Run Cellranger-arc with one genome reference
# Code block : 5 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#SBATCH -N 2
#SBATCH --ntasks-per-node=16
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -p parallel
#SBATCH -A zanglab
#SBATCH -o cellranger-arc_366M_mm10.log
#SBATCH -e cellranger-arc_366M_mm10.log
#Run program
