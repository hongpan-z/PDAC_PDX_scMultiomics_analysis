#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_data_process.md
# Section    : mkfastq
# Code block : 5 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
cellranger-arc mkfastq --id=scRNA-seq-mkfastq \
                     --run=/scratch/hz9fq/PDX_project/scRNA-seq \
                     --csv=/scratch/hz9fq/PDX_project/cellranger-arc-PDX-GEX.csv \
                     --jobmode=slurm
                     # --localcores=32 \ # default: use all available cores
                     # --localmem=240 \ # default: use 90% available RAM
