#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_data_process.md
# Section    : Count
# Code block : 7 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
cd /scratch/hz9fq/scBART_project/pbmc_granulocyte_sorted_3k/
cellranger-arc count --id=pbmc_sorted_3k \
                     --reference=/nv/vol190/zanglab/hz9fq/cellranger-arc-ref/refdata-cellranger-arc-GRCh38-2020-A-2.0.0 \
                     --libraries=/scratch/hz9fq/scBART_project/3k_PBMC_granulocytes_removed/pbmc_granulocyte_sorted_3k_library.csv \
                     --jobmode=slurm
                     # --localcores=32 \ # default: use all available cores
                     # --localmem=240 \ # default: use 90% available RAM
