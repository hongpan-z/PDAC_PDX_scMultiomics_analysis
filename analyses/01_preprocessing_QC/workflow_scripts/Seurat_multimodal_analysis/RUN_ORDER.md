# Run order for Seurat_multimodal_analysis.md

Extracted from `workflow/Seurat_multimodal_analysis.md`.

01. Create a merged scRNA-seq object - extracted -> 01_create_a_merged_scrna_seq_object.R
02. Create chromatin assay - extracted -> 02_create_chromatin_assay.R
03. Merge RNA and ATAC projects - extracted -> 03_merge_rna_and_atac_projects.R
04. Preprocessing - extracted -> 04_preprocessing.R
05. WNN graph calculation - extracted -> 05_wnn_graph_calculation.R
06. UMAP by cluster/source - extracted -> 06_umap_by_cluster_source.R
07. Percentage stacked bar plot - extracted -> 07_percentage_stacked_bar_plot.R
08. marker genes - extracted -> 08_marker_genes.R
09. scatter plot of external marker genes lists - extracted -> 09_scatter_plot_of_external_marker_genes_lists.R
10. box chart of external marker genes lists - extracted -> 10_box_chart_of_external_marker_genes_lists.R
11. Find cluster marker genes (use RNA assay) - extracted -> 11_find_cluster_marker_genes_use_rna_assay.R
12. Find cluster marker peaks (use ATAC assay) - extracted -> 12_find_cluster_marker_peaks_use_atac_assay.R
13. Motif Enrichment (ChromVAR) - extracted -> 13_motif_enrichment_chromvar.R
14. Find marker TFs - extracted -> 14_find_marker_tfs.R
15. Marker TF accessibility UMAP - extracted -> 15_marker_tf_accessibility_umap.R
16. Marker TF accessibility box plot - extracted -> 16_marker_tf_accessibility_box_plot.R
17. Coverage plot - extracted -> 17_coverage_plot.R
