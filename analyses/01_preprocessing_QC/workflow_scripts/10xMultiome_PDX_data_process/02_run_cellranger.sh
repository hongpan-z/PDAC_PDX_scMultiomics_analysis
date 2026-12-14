#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Run Cellranger
# Code block : 2 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#SBATCH -N 2
#SBATCH --ntasks-per-node=16
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -p parallel
#SBATCH -A zanglab
#SBATCH -o cellranger.log
#SBATCH -e cellranger.log
#Run program
