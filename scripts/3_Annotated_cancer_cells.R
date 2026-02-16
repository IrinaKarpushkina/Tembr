# 3_Annotated_cancer_cells.R

# -------------------------------
# Step 3. Annotation of the merged array (isolating Colorectal cancer)
# -------------------------------

# Get the list of layers with count data
count_layers <- names(merged_seurat[["RNA"]]@layers)[grep("^counts\\.sample", names(merged_seurat[["RNA"]]@layers))]
cat("Count layers:", count_layers, "\n")

# Load all matrices
count_matrices <- lapply(count_layers, function(layer) merged_seurat[["RNA"]]@layers[[layer]])
if (any(sapply(count_matrices, is.null))) stop("Error: one or more layers are NULL.")

# Get gene names from the Seurat object
gene_names <- rownames(merged_seurat[["RNA"]])
if (is.null(gene_names)) stop("Error: gene names not found in the Seurat object.")

# Assign gene names to each matrix considering their sizes
count_matrices <- lapply(count_matrices, function(mat) {
  if (nrow(mat) != length(gene_names)) {
    warning("Matrix has fewer rows than gene_names, assigning first names")
    rownames(mat) <- gene_names[1:nrow(mat)]
  } else {
    rownames(mat) <- gene_names
  }
  return(mat)
})

# Find gene intersection
common_genes <- Reduce(intersect, lapply(count_matrices, rownames))
cat("Common genes found:", length(common_genes), "\n")
if (length(common_genes) == 0) stop("Error: no common genes found between matrices.")

# Align all matrices to a single gene list and save cell names
count_matrices <- lapply(count_matrices, function(mat) mat[common_genes, , drop = FALSE])
raw_counts <- do.call(cbind, count_matrices)
colnames(raw_counts) <- colnames(merged_seurat)  # Explicitly set cell names from merged_seurat
cat("Raw counts dimensions before filtering:", dim(raw_counts), "\n")
if (nrow(raw_counts) == 0 | ncol(raw_counts) == 0) stop("Error: 0 rows or 0 columns after merging.")

# Filtering by variable genes
variable_genes <- VariableFeatures(merged_seurat)
cat("Number of variable genes:", length(variable_genes), "\n")

variable_genes_in_counts <- intersect(rownames(raw_counts), variable_genes)
cat("Number of variable genes in raw_counts:", length(variable_genes_in_counts), "\n")

raw_counts_filtered <- raw_counts[variable_genes_in_counts, , drop = FALSE]
cat("Raw counts dimensions after filtering:", dim(raw_counts_filtered), "\n")

# Save cell names before running copykat
original_cell_names <- colnames(raw_counts_filtered)
cat("Number of original cells:", length(original_cell_names), "\n")
if (length(original_cell_names) == 0) stop("Error: cell names not saved in raw_counts_filtered")

# Run copykat with filtered data
copykat_res <- copykat(rawmat = as.matrix(raw_counts),
                       id.type = "S", ngene.chr = 5, win.size = 25,
                       norm.cell.names = NULL, n.cores = 1)

# Extract predictions
copykat_pred <- copykat_res$prediction
copykat_cells <- copykat_pred[, "cell.names"]  # Cell indices from copykat
cat("Number of cells in copykat prediction:", length(copykat_cells), "\n")

# Restore link with original cell names
copykat_pred$original_cell_names <- original_cell_names[as.numeric(copykat_cells)]
cat("Head of copykat predictions with original names:\n")
print(head(copykat_pred))

# Create a prediction vector for all cells in merged_seurat
seurat_cells <- colnames(merged_seurat)
copykat_pred_vector <- rep(NA, length(seurat_cells))
names(copykat_pred_vector) <- seurat_cells

# Fill predictions for cells present in copykat
common_cells <- intersect(seurat_cells, copykat_pred$original_cell_names)
cat("Number of common cells:", length(common_cells), "\n")
if (length(common_cells) == 0) warning("No common cells between copykat and merged_seurat")
copykat_pred_vector[common_cells] <- copykat_pred$copykat.pred[match(common_cells, copykat_pred$original_cell_names)]

# Add to Seurat object
merged_seurat$copykat.pred <- copykat_pred_vector
cat("Copykat predictions added to merged_seurat.\n")

# Check result
head(merged_seurat$copykat.pred)
table(merged_seurat$copykat.pred, useNA = "ifany")

DimPlot(merged_seurat, reduction = "umap", group.by = "copykat.pred")

# annotated_dir is already defined in script 1 as results/Annotated
if (!dir.exists(annotated_dir)) dir.create(annotated_dir, recursive = TRUE)

# UMAP with copykat results
umap_copykat <- DimPlot(merged_seurat, reduction = "umap", group.by = "copykat.pred")
ggsave(filename = file.path(annotated_dir, "UMAP_copykat.png"), plot = umap_copykat)

# Visualization of cancer marker gene expression
marker_genes <- c("CDH11", "COL1A1", "COL1A2", "COL5A1", "COL5A2", "FAP", "SPARC", "SULF1", "THY1")
umap_markers <- FeaturePlot(merged_seurat, features = marker_genes, ncol = 3)
ggsave(filename = file.path(annotated_dir, "UMAP_marker_genes.png"), plot = umap_markers)

# Choose cancer cell selection strategy via console
cat("Select cancer cell selection option:\n",
    "1 - accept only aneuploid cells as cancer\n",
    "2 - combine aneuploid cells with cells expressing marker genes\n",
    "Enter 1 or 2: ")
cancer_option <- as.integer(readline(prompt = ""))

# Check input validity
if (is.na(cancer_option) || !cancer_option %in% c(1, 2)) {
  stop("Error: please enter 1 or 2")
}

# Join layers in the Seurat object to work with normalized data
merged_seurat <- JoinLayers(merged_seurat)

# Cancer cell selection depending on the choice
if (cancer_option == 1) {
  # Option 1: aneuploid cells only
  cancer_cells <- subset(merged_seurat, subset = copykat.pred == "aneuploid")
  cat("Only aneuploid cells selected. Number of cells:", ncol(cancer_cells), "\n")
} else if (cancer_option == 2) {
  # Option 2: aneuploid cells + cells with marker gene expression
  # First, select aneuploid cells
  aneuploid_cells <- subset(merged_seurat, subset = copykat.pred == "aneuploid")
  
  # Check marker gene expression in normalized data
  expr_data <- GetAssayData(merged_seurat, slot = "data")[marker_genes, , drop = FALSE]
  marker_positive <- colSums(expr_data > 0) > 0  # Cells with expression of at least one marker
  
  # Combine aneuploid cells and marker-positive cells
  cancer_cells <- subset(merged_seurat, subset = (copykat.pred == "aneuploid") | marker_positive)
  cat("Aneuploid cells and marker-positive cells selected. Number of cells:", ncol(cancer_cells), "\n")
}

# Check result
head(cancer_cells$copykat.pred)
table(cancer_cells$copykat.pred, useNA = "ifany")

# Visualization of selected cancer cells
umap_cancer <- DimPlot(cancer_cells, reduction = "umap", group.by = "copykat.pred")
ggsave(filename = file.path(annotated_dir, "UMAP_cancer_cells.png"), plot = umap_cancer)

# Annotation of healthy tissues using SingleR and BlueprintEncodeData
blueprint_data <- celldex::BlueprintEncodeData()
singleR_res <- SingleR(test = GetAssayData(merged_seurat, slot = "data"),
                       ref = blueprint_data,
                       labels = blueprint_data$label.main)
merged_seurat$SingleR.labels <- singleR_res$labels

# Save the annotated object with cancer cells and UMAP plot
saveRDS(cancer_cells, file = file.path(annotated_dir, "Cancer_Annotated_Seurat.rds"))
umap_cancer <- DimPlot(cancer_cells, reduction = "umap", group.by = "copykat.pred")
ggsave(filename = file.path(annotated_dir, "UMAP_cancer.png"), plot = umap_cancer)

source("scripts/4_Start_Integrated_with_Embryo.R")