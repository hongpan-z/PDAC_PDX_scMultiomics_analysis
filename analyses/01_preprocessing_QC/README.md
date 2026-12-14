# 01 Preprocessing and QC

Read QC, ATAC peak calling/QC, promoter annotation, genome tracks, and the preprocessing workflows.

## Primary scripts
- `221104_ATAC_signal_around_TSS_linechart.R` - Methods / QC - ATAC QC
- `221104_get_reads_from_Arrow_fragment_size_distribution.R` - Methods / QC - ATAC QC
- `221104_peak_distribution_QC.R` - Methods / QC - ATAC QC
- `221104_Macs2_call_peaks.sh` - Methods / QC - Peak calling (human)
- `221104_scan_promoter_region.sh` - Methods / QC - Promoter annotation
- `221104_Macs2_call_peaks_mouse.sh` - Methods / QC - Peak calling (mouse)
- `ScanSelfBW_100bp.py` - Methods / QC - Genome track

## Workflow docs
- `10xMultiome_data_process.md` - split into `workflow_scripts/10xMultiome_data_process/`
- `10xMultiome_extract_CountMatrix.md` - split into `workflow_scripts/10xMultiome_extract_CountMatrix/`
- `10xMultiome_PDX_data_process.md` - split into `workflow_scripts/10xMultiome_PDX_data_process/`
- `10x_scRNA_seurat.md` - split into `workflow_scripts/10x_scRNA_seurat/`
- `ArchR_workflow.md` - split into `workflow_scripts/ArchR_workflow/`
- `self_multimodal_analysis.md` - split into `workflow_scripts/self_multimodal_analysis/`
- `Seurat_multimodal_analysis.md` - split into `workflow_scripts/Seurat_multimodal_analysis/`
- `Seurat_multimodal_multi_projects_combined_analysis.md` - split into `workflow_scripts/Seurat_multimodal_multi_projects_combined_analysis/`
- `Seurat_multimodal_all_human_combined_analysis.md` - split into `workflow_scripts/Seurat_multimodal_all_human_combined_analysis/`
- `Seurat_RNA_multi_projects_combined_analysis.md` - split into `workflow_scripts/Seurat_RNA_multi_projects_combined_analysis/`
