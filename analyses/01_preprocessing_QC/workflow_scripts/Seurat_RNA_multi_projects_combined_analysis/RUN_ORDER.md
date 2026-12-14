# Run order for Seurat_RNA_multi_projects_combined_analysis.md

Extracted from `workflow/Seurat_RNA_multi_projects_combined_analysis.md`.

01. 1. combine all projects as one - extracted -> 01_1_combine_all_projects_as_one.R
02. 2. Normalization, scale and UMAP - extracted -> 02_2_normalization_scale_and_umap.R
03. 3. UMAP with sources labeled - extracted -> 03_3_umap_with_sources_labeled.R
04. 4. copy cluster labels - extracted -> 04_4_copy_cluster_labels.R
05. 5. Cluster pairwise correlation coefficient - extracted -> 05_5_cluster_pairwise_correlation_coefficient.R
06. 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap - extracted -> 06_6_cluster_pairwise_signature_overlap_venn_jaccard_index_heat.R
07. 7. label specific cluster on UMAP - extracted -> 07_7_label_specific_cluster_on_umap.R
