#!/bin/bash
# ============================================================
# Source doc : workflow/10xMultiome_PDX_data_process.md
# Section    : Run Cellranger
# Code block : 1 of 8
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger_output
cellranger count --id=366M \
                 --transcriptome=/nv/vol190/zanglab/hz9fq/cellranger-ref/refdata-gex-GRCh38-and-mm10-2020-A \
                 --fastqs=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/fastq/gex/366M \
                 --sample=366M \
                 --expect-cells=8000 \
                 --include-introns \
                 --chemistry=ARC-v1 \
                 --localcores=32 \
                 --localmem=128 \
                 --jobmode=slurm
                                          
