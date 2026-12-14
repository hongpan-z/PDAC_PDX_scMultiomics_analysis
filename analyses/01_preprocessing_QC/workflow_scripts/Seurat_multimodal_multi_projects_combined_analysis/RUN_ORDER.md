# Run order for Seurat_multimodal_multi_projects_combined_analysis.md

Extracted from `workflow/Seurat_multimodal_multi_projects_combined_analysis.md`.

01. Create a scRNA-seq object - extracted -> 01_create_a_scrna_seq_object.R
02. Create chromatin assay - extracted -> 02_create_chromatin_assay.R
03. Merge RNA and ATAC projects - extracted -> 03_merge_rna_and_atac_projects.R
04. Preprocessing - extracted -> 04_preprocessing.R
05. WNN graph calculation and clustering - extracted -> 05_wnn_graph_calculation_and_clustering.R
06. UMAP by cluster/source - extracted -> 06_umap_by_cluster_source.R
07. UMAP with identified cells colored - extracted -> 07_umap_with_identified_cells_colored.R
08. UMAP with specific cluster colored - extracted -> 08_umap_with_specific_cluster_colored.R
09. Classify mesenchymal cells - extracted -> 09_classify_mesenchymal_cells.R
10. Classify macrophages - extracted -> 10_classify_macrophages.R
11. Marker genes - extracted -> 11_marker_genes.R
12. scatter plot of external marker genes lists - extracted -> 12_scatter_plot_of_external_marker_genes_lists.R
