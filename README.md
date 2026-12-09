# Integrating Mendelian Randomization and Single-Cell Analysis to Unveil the Mediating Role of CD4⁻CD8⁻ NKT Cells in Gut Microbiota-Associated Cholangiocarcinoma Risk

Code repository for the manuscript submitted to *Computational Biology and Chemistry* (Manuscript No. CBAC-D-26-08300).

## Overview

This study combines Mendelian randomization (MR) of gut microbiota and cholangiocarcinoma (CHOL) GWAS with single-cell RNA-seq analysis of the CHOL tumor microenvironment, identifying CD4⁻CD8⁻ double-negative (DN) NKT cells as a mediating immune population. This repository contains the single-cell analysis pipeline (R) and MR analysis code.

## Data availability

- Single-cell RNA-seq: **GSE138709** (Gene Expression Omnibus), CHOL tumor and adjacent tissues.
- GWAS summary statistics for MR: see `code/08_MR_analysis.R` for data sources.
- Raw/large data files are NOT stored in this repository. Processed Seurat objects are available from the corresponding author upon request.

## Repository structure

```
Repository/
├── README.md
├── LICENSE
├── .gitignore
├── code/
│   ├── 01_GSE138709_QC_harmony_integration.R   # load GSE138709, QC, harmony integration, clustering
│   ├── 02_celltype_annotation.R                # major cell-type annotation, UMAP, ratios, enrichment
│   ├── 03_TNK_subclustering_DN_NKT.R           # T/NK re-clustering; CD4-CD8- DN NKT (clusters 16,19)
│   ├── 04_epithelial_inferCNV_malignancy.R     # epithelial inferCNV; CNV score; malignancy grading
│   ├── 05_malignant_marker_ratio_enrichment.R  # marker-based malignant ID, ratios, enrichment
│   ├── 06_pySCENIC_CellPhoneDB_input.R         # export inputs for pySCENIC and CellPhoneDB
│   ├── 07_CellPhoneDB_visualization.R          # cell-cell interaction heatmaps/dotplots/chords
│   └── 08_MR_analysis.R                        # Mendelian randomization (TwoSampleMR)
├── data/          # small input tables (marker lists, sample metadata) — no raw data
└── results/
    ├── figures/   # figure outputs
    └── tables/    # result tables (DEGs, enrichment, interactions)
```

## Analysis workflow

| Step | Script | Main output |
|------|--------|-------------|
| 1 | `01_GSE138709_QC_harmony_integration.R` | Integrated, clustered Seurat object |
| 2 | `02_celltype_annotation.R` | Major lineage annotation (UMAP, dotplot, ratios) |
| 3 | `03_TNK_subclustering_DN_NKT.R` | T/NK subtype atlas; DN NKT definition; subtype ratios |
| 4 | `04_epithelial_inferCNV_malignancy.R` | Malignant epithelial grading by inferCNV |
| 5 | `05_malignant_marker_ratio_enrichment.R` | Malignant-cell ratios; functional enrichment |
| 6 | `06_pySCENIC_CellPhoneDB_input.R` | Input matrices for pySCENIC / CellPhoneDB |
| 7 | `07_CellPhoneDB_visualization.R` | DN NKT–epithelial interaction figures |
| 8 | `08_MR_analysis.R` | MR estimates (microbiota → CHOL; mediation via DN NKT) |

Scripts are run in numerical order. Each script contains a header noting its purpose; replace the hard-coded base path (`/home/data/t150557/...`) with your local data directory.

## Requirements

- R (≥ 4.2): Seurat, harmony, dplyr, ggplot2, patchwork, cowplot, clustree, ggridges, RColorBrewer, randomcoloR, tidyr, stringr, clusterProfiler, ClusterGVis, org.Hs.eg.db, infercnv, AnnoProbe, data.table, tidyverse, tinyarray, SCENIC, SingleCellExperiment, ktplots, ggpubr
- Python: pySCENIC, CellPhoneDB (run on Linux server)
- See `sessionInfo.txt` for the exact versions used.

## Citation

If you use this code, please cite the manuscript (Computational Biology and Chemistry, CBAC-D-26-08300; citation to be updated upon publication).

## Contact

Corresponding author: Jianchun Yu (yujianchun2025@163.com)

## License

Code is released under the MIT License (see `LICENSE`).
