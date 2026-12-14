#!/bin/bash
# ============================================================
# Source     : scripts/221104_scan_promoter_region.sh
# Analysis   : 01_preprocessing_QC
# Manuscript : Methods / QC - Promoter annotation
# ============================================================
python ScanSelfBW_100bp.py -n 366_human -b /nv/vol190/zanglab/hz9fq/annotation/Human/hg38_gene_annotation_geneID_LenOrder_TSS.bed -w /project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment/macs_result/bigwiggle/366_human_m2.bw -o /project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment/


python ScanSelfBW_100bp.py -n 366_mouse -b /nv/vol190/zanglab/hz9fq/annotation/Mouse/mm10_gene_annotation_geneID_LenOrder_TSS.bed -w /project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment/macs_result/bigwiggle/366_mouse_m2.bw -o /project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment/
