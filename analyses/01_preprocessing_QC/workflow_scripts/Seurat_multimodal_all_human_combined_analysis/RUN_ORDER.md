# Run order for Seurat_multimodal_all_human_combined_analysis.md

Extracted from `workflow/workflow_branches/Seurat_multi_projects_combined_analysis_multimodal_projects.md`.

01. Create a scRNA-seq object - extracted -> 01_create_a_scrna_seq_object.R
02. Create chromatin assay - extracted -> 02_create_chromatin_assay.R
03. Normalization, scale and UMAP - extracted -> 03_normalization_scale_and_umap.R
04. 3. UMAP with sources labeled - extracted -> 04_3_umap_with_sources_labeled.R
05. 4. Copy cluster labels - extracted -> 05_4_copy_cluster_labels.R
06. 5. Cluster pairwise correlation coefficient - extracted -> 06_5_cluster_pairwise_correlation_coefficient.R
07. 6. Cluster pairwise signature overlap Venn/Jaccard Index heatmap - extracted -> 07_6_cluster_pairwise_signature_overlap_venn_jaccard_index_heat.R
08. 7. label specific cluster on UMAP - extracted -> 08_7_label_specific_cluster_on_umap.R
