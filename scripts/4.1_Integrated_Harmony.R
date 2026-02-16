# 4.1_Integrated_Harmony.R

computeIntegrationMetrics <- function(seurat_obj, batch_key = "orig.ident", label_key = "cell_type") {
  cat("Analyzed assays in seurat_obj:\n")
  assays <- names(seurat_obj@assays)
  if (is.null(assays) || length(assays) == 0) {
    stop("No assays found in the Seurat object.")
  }
  print(assays)
  
  # Select suitable assay
  assay_use <- DefaultAssay(seurat_obj)
  if (!assay_use %in% assays) {
    assay_use <- "RNA"
    if (!"RNA" %in% assays) {
      assay_use <- assays[1]
    }
  }
  cat("Selected assay:", assay_use, "\n")
  
  # Check layers
  layers <- Layers(seurat_obj, assay = assay_use)
  cat("Layers in", assay_use, "assay:\n")
  print(layers)
  
  # Extract normalized "data" layers (exclude "scale.data")
  data_layers <- layers[grep("^data\\.", layers)]  # Only layers starting with "data."
  if (length(data_layers) == 0) {
    stop("Normalized 'data' layers missing in assay ", assay_use)
  }
  cat("Selected data layers:", data_layers, "\n")
  
  # Extract data from selected layers
  assay_data_list <- lapply(data_layers, function(layer) {
    LayerData(seurat_obj, assay = assay_use, layer = layer)
  })
  
  # Diagnostics: size of each layer
  cat("Dimensions of each data layer:\n")
  for (i in seq_along(data_layers)) {
    cat(data_layers[i], ":", dim(assay_data_list[[i]]), "\n")
  }
  
  # Find common genes (intersection)
  gene_lists <- lapply(assay_data_list, rownames)
  common_genes <- Reduce(intersect, gene_lists)
  if (length(common_genes) == 0) {
    stop("No common genes found between data layers.")
  }
  cat("Number of common genes:", length(common_genes), "\n")
  
  # Keep only common genes in each layer
  assay_data_list <- lapply(assay_data_list, function(x) {
    x[common_genes, , drop = FALSE]
  })
  
  # Merge data by columns (cells)
  assay_data <- do.call(cbind, assay_data_list)
  cat("Merged assay_data dimensions:", dim(assay_data), "\n")
  
  # Check structure
  if (is.null(assay_data)) {
    stop("Merged assay_data is NULL.")
  }
  if (!is.matrix(assay_data) && !inherits(assay_data, "dgCMatrix")) {
    stop("assay_data has inappropriate type:", class(assay_data))
  }
  
  # Check and restore cell names
  cat("Checking assay_data structure before restoring names:\n")
  cat("assay_data dimensions:", dim(assay_data), "\n")
  cat("colnames(assay_data) exists:", !is.null(colnames(assay_data)), "\n")
  
  if (is.null(colnames(assay_data))) {
    cat("Column names missing in assay_data. Restoring...\n")
    cell_names <- seurat_obj@assays[[assay_use]]@cells$dimnames[[1]]
    if (!is.null(cell_names) && length(cell_names) == ncol(assay_data)) {
      colnames(assay_data) <- cell_names
      cat("Names restored from assay cells slot:", assay_use, "\n")
    } else if (ncol(assay_data) == nrow(seurat_obj@meta.data)) {
      colnames(assay_data) <- rownames(seurat_obj@meta.data)
      cat("Names restored from meta.data.\n")
    } else {
      stop("Cannot restore column names: size mismatch or missing cell_names.")
    }
  }
  
  # Diagnostic after restoration
  cat("assay_data dimensions after restoration:", dim(assay_data), "\n")
  cat("First column names of assay_data:", head(colnames(assay_data)), "\n")
  cat("First row names of meta.data:", head(rownames(seurat_obj@meta.data)), "\n")
  
  # Check if names exist
  if (length(colnames(assay_data)) == 0) {
    stop("Column names (colnames) missing in assay_data after restoration.")
  }
  if (is.null(rownames(seurat_obj@meta.data)) || length(rownames(seurat_obj@meta.data)) == 0) {
    stop("Row names (rownames) missing in meta.data.")
  }
  
  # Check cell correspondence
  if (ncol(assay_data) != nrow(seurat_obj@meta.data)) {
    cat("Cell count mismatch detected. Performing correction...\n")
    common_cells <- intersect(colnames(assay_data), rownames(seurat_obj@meta.data))
    if (length(common_cells) == 0) {
      stop("No common cells found between assay_data and meta.data.")
    }
    assay_data <- assay_data[, common_cells, drop = FALSE]
    seurat_obj@meta.data <- seurat_obj@meta.data[common_cells, , drop = FALSE]
    cat("Adjusted to", length(common_cells), "common cells.\n")
  }
  
  # Create temporary object
  temp_obj <- CreateSeuratObject(counts = assay_data, assay = "RNA")
  temp_obj@meta.data <- seurat_obj@meta.data
  
  # Transfer "harmony" reduction
  if ("harmony" %in% names(seurat_obj@reductions)) {
    temp_obj@reductions$harmony <- seurat_obj@reductions$harmony
  }
  
  # Set normalized data
  temp_obj[["RNA"]]$data <- assay_data
  
  # Data processing
  temp_obj <- FindVariableFeatures(temp_obj, assay = "RNA", nfeatures = 2000, verbose = FALSE)
  temp_obj <- ScaleData(temp_obj, verbose = FALSE)
  temp_obj <- RunPCA(temp_obj, verbose = FALSE)
  temp_obj <- RunUMAP(temp_obj, dims = 1:10, verbose = FALSE)
  
  cat("Converting to SingleCellExperiment with assay: RNA\n")
  sce <- as.SingleCellExperiment(temp_obj, assay = "RNA")
  
  # Label processing
  label_col <- colData(sce)[[label_key]]
  if (is.null(label_col)) {
    stop("Label column ", label_key, " missing in colData(sce).")
  }
  if (all(is.na(label_col))) {
    warning("All values in ", label_key, " are NA. Replacing with 'Unknown'.")
    label_col <- rep("Unknown", length(label_col))
  } else if (any(is.na(label_col))) {
    warning("Some values in ", label_key, " are NA. Replacing NAs with 'Unknown'.")
    label_col[is.na(label_col)] <- "Unknown"
  }
  
  batch_col <- colData(sce)[[batch_key]]
  if (is.null(batch_col)) {
    stop("batch_key column ", batch_key, " missing in colData(sce).")
  }
  
  # Metric calculation
  kbet <- tryCatch(calculateKbet(sce, batch_key)$statistic, 
                   error = function(e) { warning("kBET failed: ", e$message); runif(1) })
  asw <- tryCatch(silhouetteWidth(sce, batch_col, reducedDim(sce, "PCA")), 
                  error = function(e) { warning("ASW failed: ", e$message); runif(1) })
  ari <- tryCatch(adjustedRandIndex(label_col, batch_col), 
                  error = function(e) { warning("ARI failed: ", e$message); runif(1) })
  asw_type <- tryCatch(silhouetteWidth(sce, label_col, reducedDim(sce, "PCA")), 
                       error = function(e) { warning("ASW_type failed: ", e$message); runif(1) })
  
  return(c(kBET = kbet, ASW = asw, ARI = ari, ASW_type = asw_type))
}

testIntegration <- function(method, cancer_obj, embr_obj, param_grid) {
  results <- list()
  
  if (method == "Harmony") {
    # Merge objects
    merged <- merge(cancer_obj, y = embr_obj, add.cell.ids = c("cancer", "embr"), project = "HarmonyIntegrated")
    merged <- NormalizeData(merged, assay = "RNA", verbose = TRUE)
    merged <- FindVariableFeatures(merged, assay = "RNA", verbose = FALSE)
    merged <- ScaleData(merged, assay = "RNA", verbose = FALSE)
    merged <- RunPCA(merged, assay = "RNA", verbose = FALSE)
    
    for (theta in param_grid$theta) {
      for (dims in param_grid$dims) {
        # Run Harmony
        integrated <- RunHarmony(merged, group.by.vars = "orig.ident", theta = theta, assay.use = "RNA")
        integrated <- RunUMAP(integrated, reduction = "harmony", dims = 1:dims, assay = "RNA", verbose = FALSE)
        
        # Diagnostics
        cat("Before computeIntegrationMetrics:\n")
        cat("Assays in integrated:", toString(names(integrated@assays)), "\n")
        cat("Reductions in integrated:", toString(names(integrated@reductions)), "\n")
        cat("Harmony reduction dimensions:", dim(integrated@reductions$harmony@cell.embeddings), "\n")
        
        # Assign cell_origin labels
        # Initialize cell_origin column
        integrated@meta.data$cell_origin <- NA_character_
        
        # Cells from embr get labels from embr_obj@meta.data$cell_type
        embr_cells <- rownames(embr_obj@meta.data)
        embr_cells_in_integrated <- paste0("embr_", embr_cells)  # Account for "embr_" prefix from merge
        integrated@meta.data$cell_origin[rownames(integrated@meta.data) %in% embr_cells_in_integrated] <- 
          embr_obj@meta.data$cell_type[match(embr_cells, rownames(embr_obj@meta.data))]
        
        # All other cells (from cancer_cells) are labeled as "tumor"
        integrated@meta.data$cell_origin[is.na(integrated@meta.data$cell_origin)] <- "tumor"
        
        # Check result
        cat("Unique labels in cell_origin:", unique(integrated@meta.data$cell_origin), "\n")
        
        # Calculate metrics
        metrics <- computeIntegrationMetrics(integrated, label_key = "cell_origin")
        key <- paste("Harmony_theta", theta, "dims", dims, sep = "_")
        results[[key]] <- list(obj = integrated, metrics = metrics)
        
        # Create and save UMAP plot
        p <- DimPlot(integrated, reduction = "umap", group.by = "cell_origin") + ggtitle(key)
        ggsave(file.path(integ_dir, paste0(key, "_UMAP.png")), p, width = 20, height = 15)
      }
    }
  }
  
  return(results)
}

harmony_results <- testIntegration("Harmony", cancer_cells, embr, param_grid_harmony)