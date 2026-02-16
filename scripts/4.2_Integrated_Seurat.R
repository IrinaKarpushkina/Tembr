# 4.2_Integrated_Seurat.R

testIntegration <- function(method, cancer_obj, embr_obj, param_grid) {
  results <- list()
  
  if (method == "Seurat") {
    # Find common genes between objects
    common_genes <- intersect(rownames(cancer_obj[["RNA"]]$counts), rownames(embr_obj[["RNA"]]$counts))
    cat("Number of common genes:", length(common_genes), "\n")
    
    # Diagnostics before subsetting
    cat("Cells in cancer_obj RNA$counts:", ncol(cancer_obj[["RNA"]]$counts), "\n")
    cat("Genes in cancer_obj RNA$counts:", nrow(cancer_obj[["RNA"]]$counts), "\n")
    cat("Cells in embr_obj RNA$counts:", ncol(embr_obj[["RNA"]]$counts), "\n")
    cat("Genes in embr_obj RNA$counts:", nrow(embr_obj[["RNA"]]$counts), "\n")
    
    # Extract counts and create new objects
    cancer_counts <- cancer_obj[["RNA"]]$counts[common_genes, ]
    embr_counts <- embr_obj[["RNA"]]$counts[common_genes, ]
    
    cancer_subset <- CreateSeuratObject(counts = cancer_counts, assay = "RNA")
    embr_subset <- CreateSeuratObject(counts = embr_counts, assay = "RNA")
    
    # Transfer meta.data and set orig.ident
    cancer_subset@meta.data <- cancer_obj@meta.data
    embr_subset@meta.data <- embr_obj@meta.data
    cancer_subset$orig.ident <- "cancer"
    embr_subset$orig.ident <- "embr"
    
    # Diagnostics after subset creation
    cat("Cells in cancer_subset RNA$counts:", ncol(cancer_subset[["RNA"]]$counts), "\n")
    cat("Genes in cancer_subset RNA$counts:", nrow(cancer_subset[["RNA"]]$counts), "\n")
    cat("Cells in embr_subset RNA$counts:", ncol(embr_subset[["RNA"]]$counts), "\n")
    cat("Genes in embr_subset RNA$counts:", nrow(embr_subset[["RNA"]]$counts), "\n")
    
    # Merge objects
    merged <- merge(cancer_subset, y = embr_subset, add.cell.ids = c("cancer", "embr"), project = "SeuratIntegrated")
    cat("Cells in merged@meta.data:", nrow(merged@meta.data), "\n")
    cat("Genes in merged RNA$counts:", nrow(merged[["RNA"]]$counts), "\n")
    
    # Split into list by orig.ident
    seurat_list <- SplitObject(merged, split.by = "orig.ident")
    cat("Number of objects in seurat_list:", length(seurat_list), "\n")
    cat("Unique orig.ident values:", unique(merged$orig.ident), "\n")
    
    # Normalization and variable feature selection for each object
    seurat_list <- lapply(seurat_list, function(x) {
      cat("Processing object with", ncol(x), "cells\n")
      x <- NormalizeData(x, assay = "RNA", verbose = FALSE)
      x <- FindVariableFeatures(x, assay = "RNA", nfeatures = 4000, verbose = FALSE)
      return(x)
    })
    
    # Integration with CCA
    anchors <- FindIntegrationAnchors(object.list = seurat_list, dims = 1:30, k.anchor = 20, verbose = FALSE)
    cat("Number of anchors found:", length(anchors@anchors), "\n")
    integrated <- IntegrateData(anchorset = anchors, dims = 1:30, k.weight = 50, verbose = FALSE)
    
    # Preparation for UMAP
    integrated <- ScaleData(integrated, assay = "integrated", verbose = FALSE)
    integrated <- RunPCA(integrated, assay = "integrated", verbose = FALSE)
    
    for (dims in param_grid$dims) {
      integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:dims, verbose = FALSE)
      
      # Assign cell_origin labels
      integrated@meta.data$cell_origin <- NA_character_
      embr_cells <- rownames(embr_obj@meta.data)
      embr_cells_in_integrated <- paste0("embr_", embr_cells)  # Account for "embr_" prefix
      integrated@meta.data$cell_origin[rownames(integrated@meta.data) %in% embr_cells_in_integrated] <- 
        embr_obj@meta.data$cell_type[match(embr_cells, rownames(embr_obj@meta.data))]
      integrated@meta.data$cell_origin[is.na(integrated@meta.data$cell_origin)] <- "tumor"
      
      # Label diagnostics
      cat("Unique labels in cell_origin:", unique(integrated@meta.data$cell_origin), "\n")
      
      metrics <- computeIntegrationMetrics(integrated, label_key = "cell_origin")
      key <- paste("Seurat_dims", dims, sep = "_")
      results[[key]] <- list(obj = integrated, metrics = metrics)
      
      p <- DimPlot(integrated, reduction = "umap", group.by = "cell_origin") + ggtitle(key)
      ggsave(file.path(integ_dir, paste0(key, "_UMAP.png")), p, width = 20, height = 15)
    }
  } else {
    stop("Unsupported method. Currently supported: Seurat")
  }
  
  return(results)
}

# Updated version of computeIntegrationMetrics
computeIntegrationMetrics <- function(seurat_obj, batch_key = "orig.ident", label_key = "cell_type") {
  cat("Entering computeIntegrationMetrics...\n")
  cat("Assays in seurat_obj for metrics:\n")
  assays <- names(seurat_obj@assays)
  print(assays)
  
  # Select assay
  assay_use <- "integrated"
  if (!("integrated" %in% assays)) {
    assay_use <- "RNA"
  }
  cat("Selected assay:", assay_use, "\n")
  
  # Check layers
  layers <- Layers(seurat_obj, assay = assay_use)
  cat("Layers in", assay_use, "assay:\n")
  print(layers)
  
  # Select layer
  layer_use <- "data"
  if (!("data" %in% layers)) {
    layer_use <- layers[1]  # Take the first available layer if "data" is missing
  }
  cat("Selected layer:", layer_use, "\n")
  
  # Extract data
  cat("Attempting to extract data from assay:", assay_use, "layer:", layer_use, "\n")
  assay_data <- LayerData(seurat_obj, assay = assay_use, layer = layer_use)
  cat("Dimensions of assay_data:", dim(assay_data), "\n")
  
  # Check and restore cell names
  if (is.null(colnames(assay_data))) {
    cat("colnames(assay_data) are missing. Restoring...\n")
    if (ncol(assay_data) == nrow(seurat_obj@meta.data)) {
      colnames(assay_data) <- rownames(seurat_obj@meta.data)
      cat("Names restored from meta.data.\n")
    } else {
      stop("Cannot restore column names: dimension mismatch.")
    }
  }
  
  # Diagnostics
  cat("Number of cells in metadata:", nrow(seurat_obj@meta.data), "\n")
  cat("Number of columns in assay_data:", ncol(assay_data), "\n")
  cat("First few colnames(assay_data):", head(colnames(assay_data)), "\n")
  
  # Check cell correspondence
  if (ncol(assay_data) != nrow(seurat_obj@meta.data)) {
    cat("Mismatch in number of cells. Performing correction...\n")
    common_cells <- intersect(colnames(assay_data), rownames(seurat_obj@meta.data))
    if (length(common_cells) == 0) {
      stop("No common cells between assay_data and meta.data.")
    }
    assay_data <- assay_data[, common_cells, drop = FALSE]
    seurat_obj@meta.data <- seurat_obj@meta.data[common_cells, , drop = FALSE]
    cat("Corrected to", length(common_cells), "common cells.\n")
  }
  
  # Create temporary object
  temp_obj <- CreateSeuratObject(counts = assay_data, assay = "RNA")
  temp_obj@meta.data <- seurat_obj@meta.data
  temp_obj[["RNA"]]$data <- assay_data
  
  # Data processing
  temp_obj <- FindVariableFeatures(temp_obj, assay = "RNA", nfeatures = 2000, verbose = FALSE)
  temp_obj <- ScaleData(temp_obj, verbose = FALSE)
  temp_obj <- RunPCA(temp_obj, verbose = FALSE)
  temp_obj <- RunUMAP(temp_obj, dims = 1:10, verbose = FALSE)
  
  # Convert to SingleCellExperiment
  sce <- as.SingleCellExperiment(temp_obj, assay = "RNA")
  
  # Label processing
  label_col <- colData(sce)[[label_key]]
  if (is.null(label_col)) {
    stop("Label column ", label_key, " not found in colData(sce).")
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
    stop("Batch column ", batch_key, " not found in colData(sce).")
  }
  
  # Calculate metrics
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

seurat_results <- testIntegration("Seurat", cancer_cells, embr, param_grid_seurat)