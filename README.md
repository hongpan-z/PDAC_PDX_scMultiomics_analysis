# PDAC PDX single-cell multiome analysis code

This repository is a curated, non-destructive copy of the analysis code used for the manuscript of **Single Cell multiomic analysis identifies potential drivers of metastasis in two pancreatic cancer patient derived xenograft tumors**. 

## Selected analyses

| Folder | Analysis | Manuscript figures |
|---|---|---|
| `analyses/01_preprocessing_QC` | Cell Ranger ARC, Seurat/ArchR QC, ATAC peak calling and QC, genome tracks | Methods, Fig 1A |
| `analyses/02_clustering_markers` | WNN clustering, signature genes, marker TFs, motif deviations, cluster composition | Fig 1B-K, Supp Fig 1 |
| `analyses/03_cluster_similarity_enrichment` | Pearson correlation, Jaccard index, Venn diagrams, GO/KEGG enrichment | Fig 2, Supp Fig 2-3 |
| `analyses/04_bartsc_key_regulators` | BARTsc key regulator inference and TF-target GO/KEGG enrichment | Supp Fig 4 |
| `analyses/05_trajectory_analysis` | Slingshot trajectories, tradeSeq association tests, dynamic gene groups, GO/KEGG | Fig 3, Supp Fig 5-6 |
| `analyses/06_gene_of_interest` | STIL/AFAP1/DCBLD2 pseudotime expression | Fig 4A-C |

## Layout

```
submission_repo/
├── README.md
├── MANIFEST.csv
└── analyses/
    └── <analysis>/
        ├── README.md
        ├── scripts/            # curated primary analysis scripts
        ├── workflow_docs/      # copied workflow markdown (where applicable)
        └── workflow_scripts/   # workflow docs split into independent scripts
```

## Running the code

1. Open the relevant analysis README and `MANIFEST.csv`.
2. If you are reproducing the PDX395 branch, apply the overrides listed in the copied script header (sample paths, `start_cluster`, palette, cluster vector, etc.).
3. For workflow-derived code, process files in the order given by `workflow_scripts/<doc_stem>/RUN_ORDER.md`. Many extracted blocks depend on objects created by earlier blocks.
4. Absolute paths in the original scripts (`/project/...`, `/scratch/...`, `/gpfs/...`, `/nv/vol190/...`) are preserved unchanged. Update them for your environment.

## Software referenced by the manuscript

- Cell Ranger 8.0.1 and Cell Ranger ARC 2.0.2
- Seurat 4.2.0, Signac 1.6.0, ArchR 1.0.1
- chromVAR 0.3 with JASPAR2020
- BARTsc (bimodal key-regulator mode)
- DoRothEA 1.18.0 (confidence >= C)
- clusterProfiler 4.10.0
- Slingshot and tradeSeq 1.20.0
- pheatmap 1.0.12 and ggplot2 3.5.1

Some legacy scripts carry their own version comments (for example R 4.2.1 / clusterProfiler 4.6.2 in `230914_dynamic_genes_clusterProfilter_KEGG_reactome.R`). 
