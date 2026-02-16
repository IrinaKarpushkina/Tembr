# 4.4_SCTransform.R
library(future)
library(ggplot2)

integrateWithSCTransform <- function(cancer_obj, embr, vst_flavor_param) {
  results <- list()
  
  # Increase future.globals.maxSize limit
  options(future.globals.maxSize = 1000 * 1024^2)
  
  for (vst in vst_flavor_param) {
    cat(paste("Running SCTransform with vst.flavor =", vst, "\n"))
    
    # 0. Explicitly saving orig.ident, cell_type, and cell names
    cancer_orig_ident <- cancer_obj$orig.ident
    cancer_cell_names <- colnames(cancer_obj)
    embr_orig_ident <- embr$orig.ident
    embr_cell_names <- colnames(embr)
    embr_cell_type <- embr$cell_type
    
    # 1. Separate SCTransform normalization
    cancer_cells_sct <- SCTransform(cancer_obj, vst.flavor = vst, verbose = FALSE)
    embr_cells_sct <- SCTransform(embr, vst.flavor = vst, verbose = FALSE)
    
    # 2. SCTransform integration pipeline
    integ_features <- SelectIntegrationFeatures(object.list = list(cancer = cancer_cells_sct, embr = embr_cells_sct), nfeatures = 3000, verbose = FALSE)
    prepared_list <- PrepSCTIntegration(object.list = list(cancer = cancer_cells_sct, embr = embr_cells_sct), anchor.features = integ_features, verbose = FALSE)
    anchors <- FindIntegrationAnchors(object.list = prepared_list, normalization.method = "SCT", anchor.features = integ_features, verbose = FALSE)
    integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT", verbose = FALSE)
    
    # 3. Standard Seurat analysis after integration
    integrated <- RunPCA(integrated, verbose = FALSE)
    integrated <- RunUMAP(integrated, dims = 1:30, verbose = FALSE)
    
    # 4. Restoring orig.ident based on cell names
    integrated$orig.ident <- ifelse(colnames(integrated) %in% cancer_cell_names,
                                    cancer_orig_ident[match(colnames(integrated)[colnames(integrated) %in% cancer_cell_names], cancer_cell_names)],
                                    embr_orig_ident[match(colnames(integrated)[colnames(integrated) %in% embr_cell_names], embr_cell_names)])
    
    # 5. Defining cell origin
    integrated$cell_origin <- ifelse(colnames(integrated) %in% embr_cell_names,
                                     embr_cell_type[match(colnames(integrated)[colnames(integrated) %in% embr_cell_names], embr_cell_names)],
                                     "tumor")
    
    # 6. Label diagnostics
    cat("Unique labels in cell_origin:", unique(integrated$cell_origin), "\n")
    
    # 7. UMAP visualization and plot saving
    key <- paste("SCTransform_vst", vst, "dims", 30, sep = "_")
    p <- DimPlot(integrated, reduction = "umap", group.by = "cell_origin") + ggtitle(key)
    ggsave(file.path(integ_dir, paste0(key, "_UMAP.png")), p, width = 20, height = 15)
    
    # 8. Metric calculation and result saving
    metrics <- computeIntegrationMetrics(integrated, label_key = "cell_origin")
    results[[key]] <- list(obj = integrated, metrics = metrics)
  }
  
  return(results)
}

# Ensure integ_dir is defined (as in other scripts)
if (!exists("integ_dir")) {
  integ_dir <- file.path("results", "Integrated_with_Embr")
  dir.create(integ_dir, showWarnings = FALSE, recursive = TRUE)
}

sctransform_integration_results <- integrateWithSCTransform(cancer_cells, embr, param_grid_sctransform$vst_flavor)