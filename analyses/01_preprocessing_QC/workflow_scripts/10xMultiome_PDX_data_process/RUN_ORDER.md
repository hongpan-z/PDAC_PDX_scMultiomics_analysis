# Run order for 10xMultiome_PDX_data_process.md

Extracted from `workflow/10xMultiome_PDX_data_process.md`.

01. Run Cellranger - extracted -> 01_run_cellranger.sh
02. Run Cellranger - extracted -> 02_run_cellranger.sh
03. Run Cellranger-arc with one genome reference - skipped (no language)
04. Run Cellranger-arc with one genome reference - extracted -> 04_run_cellranger_arc_with_one_genome_reference.sh
05. Run Cellranger-arc with one genome reference - extracted -> 05_run_cellranger_arc_with_one_genome_reference.sh
06. Cellranger-arc reanalyze - extracted -> 06_cellranger_arc_reanalyze.R
07. Cellranger-arc reanalyze - extracted -> 07_cellranger_arc_reanalyze.R
08. Cellranger-arc reanalyze - extracted -> 08_cellranger_arc_reanalyze.sh
