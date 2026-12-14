#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_data_process.md
# Section    : Note for Rivanna
# Code block : 8 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
#SBATCH -N 2
#SBATCH --ntasks-per-node=16
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -p parallel
#SBATCH -A zanglab
#SBATCH -o cellranger-arc.log
#SBATCH -e cellranger-arc.log
#Run program
