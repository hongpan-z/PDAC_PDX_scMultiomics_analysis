#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Run Cellranger-arc with one genome reference
# Code block : 4 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/
cellranger-arc count --id=366M_mm10 \
                     --reference=/nv/vol190/zanglab/hz9fq/cellranger-arc-ref/refdata-cellranger-arc-mm10-2020-A-2.0.0 \
                     --libraries=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/csv/366M_multiome_library.csv \
                     --localcores=32 \
                     --localmem=128 \
                     --jobmode=slurm
                                          
