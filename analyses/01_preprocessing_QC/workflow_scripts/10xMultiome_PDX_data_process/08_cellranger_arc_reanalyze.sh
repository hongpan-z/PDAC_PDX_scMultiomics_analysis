#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Cellranger-arc reanalyze
# Code block : 8 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output_reanalyze

cellranger-arc reanalyze --id=366M_mm10 \
                         --reference=/nv/vol190/zanglab/hz9fq/cellranger-arc-ref/refdata-cellranger-arc-mm10-2020-A-2.0.0 \
                         --matrix=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix.h5 \
                         --atac-fragments=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/atac_fragments.tsv.gz \
                         --barcodes=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix/barcodes_filtered_mm10.csv \
                         --localcores=32 \
                         --localmem=128 \
                         --jobmode=slurm
