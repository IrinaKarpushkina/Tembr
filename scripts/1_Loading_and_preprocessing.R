# 1_Loading_and_preprocessing.R

# -------------------------------
# Preparation: loading libraries and setting paths
# -------------------------------
library(Seurat)
library(dplyr)
library(ggplot2)
library(SoupX)        # for ambient RNA correction
library(scDblFinder)    # for doublet removal
library(harmony)       # for Harmony integration
library(copykat)       # for aneuploidy detection
library(SingleR)       # for healthy tissue annotation
library(celldex)       # for reference data (BlueprintEncodeData)
library(clusterProfiler)  # for GO and GSEA analysis
library(org.Hs.eg.db)     # for gene annotation
library(reticulate)
library(scater)
library(SingleCellExperiment)
library(scAlign)
library(SeuratWrappers)
library(msigdbr)
library(enrichplot)

scvi <- import("scvi.model")
anndata <- import("anndata")

# Checking dependency versions
py_run_string("import scvi; print('scVI version:', scvi.__version__)")
py_run_string("import numpy as np; print('NumPy version:', np.__version__)")
py_run_string("import anndata; print('AnnData version:', anndata.__version__)")
py_run_string("import torch; print('PyTorch version:', torch.__version__)")
py_run_string("import pandas; print('Pandas version:', pandas.__version__)")
py_run_string("print('CUDA available:', torch.cuda.is_available())")

# Directory paths
data_path <- "data"
results_path <- "results"
preproc_dir <- file.path(results_path, "preprocessing")
cancer_int_dir <- file.path(results_path, "Cancer_Integrated")
annotated_dir <- file.path(results_path, "Annotated")
integ_embr_dir <- file.path(results_path, "Integrated_with_Embr")
final_dir <- file.path(results_path, "Final")
integ_dir <- file.path(results_path, "Integrated_with_Embr")

# Create necessary directories if they do not exist
dirs <- c(preproc_dir, cancer_int_dir, annotated_dir, integ_embr_dir, final_dir,
          file.path(final_dir, "plots_GO"), file.path(final_dir, "Data_GO"),
          file.path(final_dir, "plots_GSEA"), file.path(final_dir, "Data_GSEA"),
          file.path(final_dir, "Embr_cancer"), file.path(final_dir, "Cancer_path"))
lapply(dirs, dir.create, showWarnings = FALSE, recursive = TRUE)

# File for recording cutoff parameters
cutoff_file <- file.path(preproc_dir, "cutoff_parameters.txt")


# -------------------------------
# Processing mode selection
# -------------------------------
cat("Select processing mode:\n1. Process all samples\n2. Process one sample\nEnter 1 or 2: ")
mode <- as.numeric(readline())

# Get list of data directories
sample_dirs <- list.dirs(data_path, full.names = TRUE, recursive = FALSE)
sample_dirs <- sample_dirs[!grepl("colorectal|preprocessing|\\.rds", sample_dirs)]
seurat_list <- list()

if (mode == 2) {
  cat("Available samples:\n", paste(basename(sample_dirs), collapse = "\n"), "\n")
  cat("Enter sample name for processing: ")
  selected_sample <- readline()
  sample_dirs <- sample_dirs[basename(sample_dirs) == selected_sample]
  if (length(sample_dirs) == 0) {
    stop("Specified sample not found!")
  }
}






# -------------------------------
# Step 1. Primary processing for each sample
# -------------------------------
for (sample_dir in sample_dirs) {
  sample_name <- basename(sample_dir)
  message("Processing ", sample_name)
  
  # Define matrix directory
  matrix_dir <- file.path(sample_dir, "filtered_feature_bc_matrix")
  if (!dir.exists(matrix_dir)) {
    matrix_dir <- file.path(sample_dir, "raw_feature_bc_matrix")
  }
  
  if (!dir.exists(matrix_dir)) {
    warning("Matrix folder not found for ", sample_name, ". Sample skipped.")
    next
  }
  
  # Load data
  data_matrix <- Read10X(data.dir = matrix_dir)
  seurat_obj <- CreateSeuratObject(counts = data_matrix, project = sample_name)
  
  # Quality control
  counts_mat <- GetAssayData(seurat_obj, slot = "counts")
  if (any(is.na(counts_mat)) || any(is.nan(counts_mat))) {
    warning(paste("NA/NaN found in", sample_name))
  }
  if (any(counts_mat < 0)) {
    warning(paste("Negative values found in", sample_name))
  }
  nonzero_vals <- counts_mat[counts_mat != 0]
  if (!all(nonzero_vals == as.integer(nonzero_vals))) {
    warning(paste("Non-integer non-zero values found in", sample_name))
  }
  
  
  
  # Filtering
  seurat_obj <- subset(seurat_obj, subset = nCount_RNA >= 5)
  gene_sums <- rowSums(GetAssayData(seurat_obj, slot = "counts"))
  genes_to_keep <- names(gene_sums[gene_sums >= 5])
  seurat_obj <- subset(seurat_obj, features = genes_to_keep)
  
  
  
  # Preliminary clustering for SoupX
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj)
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj))
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
  seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
  
  # Ambient RNA correction using SoupX
  sc <- SoupChannel(as.matrix(GetAssayData(seurat_obj, slot = "counts")),
                    as.matrix(GetAssayData(seurat_obj, slot = "counts")))
  sc <- setClusters(sc, clusters = seurat_obj$seurat_clusters)
  
  sc <- tryCatch({
    autoEstCont(sc)
  }, error = function(e) {
    warning("Error in autoEstCont for ", sample_name, ": ", e$message,
            "\nUsing raw data without ambient RNA correction.")
    return(sc)
  })
  
  corrected_counts <- tryCatch({
    adjustCounts(sc)
  }, error = function(e) {
    warning("Error in adjustCounts for ", sample_name, ": ", e$message,
            "\nUsing raw data without ambient RNA correction.")
    return(GetAssayData(seurat_obj, slot = "counts"))
  })
  seurat_obj <- SetAssayData(seurat_obj, layer = "counts", new.data = corrected_counts)
  
  
  
  # Doublet removal
  sce <- as.SingleCellExperiment(seurat_obj)
  sce <- scDblFinder(sce)
  seurat_obj$scDblFinder.class <- sce$scDblFinder.class
  seurat_obj <- subset(seurat_obj, subset = scDblFinder.class == "singlet")
  
  # Mitochondrial gene calculation and QC visualization
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  seurat_obj$all <- "all"
  
  # Plots before filtering
  qc_plot_before <- VlnPlot(seurat_obj,
                            features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                            group.by = "all", ncol = 3)
  print(qc_plot_before)  # Display in R window
  ggsave(filename = file.path(preproc_dir, paste0(sample_name, "_QC_before_filtering.png")),
         plot = qc_plot_before)
  
  # Request threshold values
  cat("Sample", sample_name, "\nEnter lower threshold for nFeature_RNA: ")
  lower_nFeature <- as.numeric(readline())
  cat("Sample", sample_name, "\nEnter upper threshold for nFeature_RNA: ")
  upper_nFeature <- as.numeric(readline())
  cat("Sample", sample_name, "\nEnter lower threshold for nCount_RNA: ")
  lower_nCount <- as.numeric(readline())
  cat("Sample", sample_name, "\nEnter upper threshold for nCount_RNA: ")
  upper_nCount <- as.numeric(readline())
  cat("Sample", sample_name, "\nEnter upper threshold for percent.mt: ")
  upper_mt <- as.numeric(readline())
  
  
  # Forming new cutoff parameters
  cutoff_params <- sprintf("Sample: %s\nnFeature_RNA: %d - %d\nnCount_RNA: %d - %d\npercent.mt: < %d\n",
                           sample_name, lower_nFeature, upper_nFeature, lower_nCount, upper_nCount, upper_mt)
  
  # Updating the parameters file
  if (file.exists(cutoff_file)) {
    # Read existing file
    current_content <- readLines(cutoff_file)
    # Split content into blocks by empty line
    blocks <- split(current_content, cumsum(current_content == ""))
    # Search for block with current sample
    sample_idx <- sapply(blocks, function(block) any(grepl(paste0("Sample: ", sample_name), block)))
    
    if (any(sample_idx)) {
      # If sample found, replace its block
      blocks[[which(sample_idx)]] <- strsplit(cutoff_params, "\n")[[1]]
      updated_content <- unlist(lapply(blocks, paste, collapse = "\n"))
      writeLines(updated_content, cutoff_file)
    } else {
      # If sample not found, add new block with separator
      write(cutoff_params, file = cutoff_file, append = TRUE)
      write("\n", file = cutoff_file, append = TRUE)
    }
  } else {
    # If file does not exist, create new one with first block
    write(cutoff_params, file = cutoff_file)
    write("\n", file = cutoff_file, append = TRUE)
  }
  
  
  
  # Filtering by entered thresholds
  seurat_obj <- subset(seurat_obj,
                       subset = nFeature_RNA > lower_nFeature & nFeature_RNA < upper_nFeature &
                         nCount_RNA > lower_nCount & nCount_RNA < upper_nCount &
                         percent.mt < upper_mt)
  
  # Plots after filtering
  qc_plot_after <- VlnPlot(seurat_obj,
                           features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                           group.by = "all", ncol = 3)
  print(qc_plot_after)  # Display in R window
  ggsave(filename = file.path(preproc_dir, paste0(sample_name, "_QC_after_filtering.png")),
         plot = qc_plot_after)
  

  
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj)
  seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj))
  
  # Saving results
  seurat_list[[sample_name]] <- seurat_obj
  saveRDS(seurat_obj, file = file.path(preproc_dir, paste0(sample_name, "_processed.rds")))
}


source("scripts/2_Integrated_all_Cancer_data.R")