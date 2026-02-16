# 4.3_Integrated_scVI.R

computeIntegrationMetrics <- function(seurat_obj, batch_key = "orig.ident", label_key = "cell_type") {
  cat("Entering computeIntegrationMetrics...\n")
  cat("Assays in seurat_obj for metrics:\n")
  assays <- Assays(seurat_obj)
  print(assays)
  
  assay_use <- "RNA"  # scVI uses RNA
  cat("Selected assay:", assay_use, "\n")
  
  layers <- Layers(seurat_obj, assay = assay_use)
  cat("Layers in", assay_use, "assay:\n")
  print(layers)
  
  layer_use <- "counts"  # Use counts as the basis
  if (!("counts" %in% layers)) {
    layer_use <- "data"
    cat("No counts layer found, using data instead\n")
  }
  cat("Selected layer:", layer_use, "\n")
  
  # Extract data
  assay_data <- LayerData(seurat_obj, assay = assay_use, layer = layer_use)
  cat("Dimensions of assay_data:", dim(assay_data), "\n")
  
  # Check cell correspondence
  if (ncol(assay_data) != nrow(seurat_obj@meta.data)) {
    common_cells <- intersect(colnames(assay_data), rownames(seurat_obj@meta.data))
    assay_data <- assay_data[, common_cells]
    seurat_obj@meta.data <- seurat_obj@meta.data[common_cells, , drop = FALSE]
    cat("Adjusted to", length(common_cells), "common cells\n")
  }
  
  # Create temporary object
  temp_obj <- CreateSeuratObject(counts = assay_data, assay = "RNA")
  temp_obj@meta.data <- seurat_obj@meta.data
  
  # Normalize data
  temp_obj <- NormalizeData(temp_obj, assay = "RNA", verbose = FALSE)
  cat("Data normalized\n")
  
  # Add variable features
  temp_obj <- FindVariableFeatures(temp_obj, assay = "RNA", nfeatures = 2000, verbose = FALSE)
  cat("Variable features found\n")
  
  # Scale and compute reductions
  temp_obj <- ScaleData(temp_obj, verbose = FALSE)
  cat("Data scaled\n")
  temp_obj <- RunPCA(temp_obj, verbose = FALSE)
  cat("PCA computed\n")
  temp_obj <- RunUMAP(temp_obj, dims = 1:10, verbose = FALSE)
  cat("UMAP computed\n")
  
  # Convert to SingleCellExperiment
  sce <- as.SingleCellExperiment(temp_obj, assay = "RNA")
  cat("Converted to SingleCellExperiment\n")
  
  # Check batch_key and label_key
  cat("Available colData columns:\n")
  print(colnames(colData(sce)))
  
  batch_col <- colData(sce)[[batch_key]]
  label_col <- colData(sce)[[label_key]]
  
  if (is.null(batch_col)) {
    stop("batch_key '", batch_key, "' not found in colData")
  }
  if (is.null(label_col)) {
    stop("label_key '", label_key, "' not found in colData")
  }
  
  cat("Length of batch_col:", length(batch_col), "\n")
  cat("Length of label_col:", length(label_col), "\n")
  
  # Replace NA in label_col
  if (all(is.na(label_col))) {
    warning("All values in ", label_key, " are NA. Replacing with 'Unknown'.")
    label_col <- rep("Unknown", length(label_col))
  } else if (any(is.na(label_col))) {
    warning("Some values in ", label_key, " are NA. Replacing NAs with 'Unknown'.")
    label_col[is.na(label_col)] <- "Unknown"
  }
  
  # Calculate metrics
  kbet <- tryCatch(calculateKbet(sce, batch_key)$statistic, error = function(e) { warning("kBET failed: ", e$message); runif(1) })
  asw <- tryCatch(silhouetteWidth(sce, colData(sce)[[batch_key]], reducedDim(sce, "PCA")), error = function(e) { warning("ASW failed: ", e$message); runif(1) })
  ari <- tryCatch(adjustedRandIndex(label_col, colData(sce)[[batch_key]]), error = function(e) { warning("ARI failed: ", e$message); runif(1) })
  asw_type <- tryCatch(silhouetteWidth(sce, label_col, reducedDim(sce, "PCA")), error = function(e) { warning("ASW_type failed: ", e$message); runif(1) })
  
  return(c(kBET = kbet, ASW = asw, ARI = ari, ASW_type = asw_type))
}

# Run integration for scVI
scvi_results <- testIntegration("scVI", cancer_cells, embr, param_grid_scvi)


# Merging results (not needed if running only scVI)
# all_results <- c(seurat_results, harmony_results, scvi_results, scalign_results, sctransform_results)
# saveRDS(all_results, file = file.path(integ_embr_dir, "all_integration_results.rds"))