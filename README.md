# Tembr: Comparative Transcriptomic Analysis of Tumor and Embryonic Cells

Tembr is a Seurat-based bioinformatics pipeline designed to investigate transcriptomic similarities between cancer cells (using the example of colorectal cancer) and human embryonic development stages. The workflow includes preprocessing, aneuploidy-based tumor cell identification, and a benchmark of multiple single-cell integration methods.

## Pipeline Overview

1.  **Preprocessing & QC**: Ambient RNA correction (SoupX), doublet detection (scDblFinder), and sample-specific mitochondrial/feature filtering.
2.  **Cell Selection**: Identification of malignant cells using CopyKAT (aneuploidy detection) validated by canonical CRC marker expression.
3.  **Cross-Dataset Integration**: Benchmarking of Harmony, Seurat v5, scVI, and SCTransform to integrate tumor and embryonic datasets.
4.  **Integration Evaluation**: Quantitative assessment of integration quality using kBET (k-nearest neighbor batch effect test), Adjusted Rand Index (ARI), and Average Silhouette Width (ASW).
5.  **Functional Annotation**: Cluster-specific Differential Expression Analysis (DEA), Gene Ontology (GO) enrichment, and Gene Set Enrichment Analysis (GSEA) using MSigDB Hallmark pathways.

## Directory Structure

```text
TEmbr/
├── scripts/           # R analysis scripts (01-05)
├── data/              # Input directory for 10x Genomics matrices and RDS objects
└── results/           # Output directory for plots and processed objects
    ├── preprocessing/ # QC plots and filtered RDS files
    ├── Annotated/     # CopyKAT results and tumor-specific objects
    ├── Integrated/    # Benchmarking plots and integrated datasets
    └── Final/         # GO/GSEA tables, UMAPs, and composition barplots
```

## Dependencies

The pipeline is implemented in **R (>= 4.0)**. Key library requirements include:
*   **Data Processing**: `Seurat v5`, `dplyr`, `SingleCellExperiment`
*   **QC & Filtering**: `SoupX`, `scDblFinder`
*   **Malignancy Detection**: `copykat`
*   **Integration**: `harmony`, `reticulate` (for `scvi-tools`), `SeuratWrappers`
*   **Functional Analysis**: `clusterProfiler`, `msigdbr`
*   **Visualization**: `ggplot2`, `patchwork`, `enrichplot`

## Usage

Scripts are numbered sequentially and should be executed in order. Ensure the working directory is set to the repository root.

1.  **Preprocessing**: `Rscript scripts/1_Loading_and_preprocessing.R`  
    *Handles QC and individual sample normalization.*
2.  **Cancer Integration**: `Rscript scripts/2_Integrated_all_Cancer_data.R`  
    *Merges tumor samples using Harmony.*
3.  **Tumor Annotation**: `Rscript scripts/3_Annotated_cancer_cells.R`  
    *Runs CopyKAT to isolate aneuploid cells.*
4.  **Embryo Integration**: `Rscript scripts/4_Start_Integrated_with_Embryo.R`  
    *Benchmarks integration of tumor and embryonic data (calls 4.1–4.4).*
5.  **Functional Analysis**: `Rscript scripts/5_Functional_Annotation.R`  
    *Performs pathway analysis and cluster characterization.*

## Data Input Requirements

*   **Tumor Data**: Expected in 10x Genomics format (matrix.mtx, features.tsv, barcodes.tsv) located in `data/[sample_name]/`.
*   **Embryonic Data**: Expected as a pre-processed Seurat object (`.rds`) located in `data/`.

## Citation

If you use this pipeline in your research, please cite the respective tool authors (Seurat, CopyKAT, Harmony, scVI) and this repository.
