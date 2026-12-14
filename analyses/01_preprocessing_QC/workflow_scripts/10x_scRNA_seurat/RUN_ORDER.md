# Run order for 10x_scRNA_seurat.md

Extracted from `workflow/10x_scRNA_seurat.md`.

01. create seurat project - extracted -> 01_create_seurat_project.R
02. standard QC profile - extracted -> 02_standard_qc_profile.R
03. second time filtering (simultaneous filter between RNA and ATAC) - extracted -> 03_second_time_filtering_simultaneous_filter_between_rna_and_at.R
04. normalize the data - extracted -> 04_normalize_the_data.R
05. Identification of highly variable features (feature selection) - extracted -> 05_identification_of_highly_variable_features_feature_selection.R
06. scale the data - extracted -> 06_scale_the_data.R
07. perform linear dimensional reduction - extracted -> 07_perform_linear_dimensional_reduction.R
08. cluster the cells - extracted -> 08_cluster_the_cells.R
09. UMAP / tSNE - extracted -> 09_umap_tsne.R
10. UMAP / tSNE with Rbase - extracted -> 10_umap_tsne_with_rbase.R
11. call marker genes - extracted -> 11_call_marker_genes.R
12. scatter plot of top marker genes expression - extracted -> 12_scatter_plot_of_top_marker_genes_expression.R
13. scatter plot of external marker genes lists - extracted -> 13_scatter_plot_of_external_marker_genes_lists.R
14. import embeddings and cluster from scATAC - extracted -> 14_import_embeddings_and_cluster_from_scatac.R
