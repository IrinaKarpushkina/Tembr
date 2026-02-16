# 5_Functional_Annotation.R

# -------------------------------
# Step 5. Functional Annotation of Clusters
# -------------------------------

# Loading necessary libraries
library(Seurat)
library(dplyr)
library(org.Hs.eg.db)
library(clusterProfiler)
library(msigdbr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(enrichplot)

# Setting up paths for result saving
# Note: these variables (results_path, final_dir, etc.) should be consistent with script 1
results_path <- "results"
final_dir <- file.path(results_path, "Final")
go_plots_dir <- file.path(final_dir, "plots_GO")
go_data_dir <- file.path(final_dir, "Data_GO")
gsea_plots_dir <- file.path(final_dir, "plots_GSEA")
gsea_data_dir <- file.path(final_dir, "Data_GSEA")
cluster_cells_dir <- file.path(final_dir, "Cluster_Cells")

# Create directories if they do not exist
lapply(list(go_plots_dir, go_data_dir, gsea_plots_dir, gsea_data_dir, cluster_cells_dir),
       dir.create, showWarnings = FALSE, recursive = TRUE)

# Loading the integrated object
# Path matches results/Integrated_with_Embr/best_integration.rds
final_integrated <- readRDS(file.path(results_path, "Integrated_with_Embr", "best_integration.rds"))

DefaultAssay(final_integrated) <- "RNA"

# Ensure clusters exist
if (!"seurat_clusters" %in% colnames(final_integrated@meta.data)) {
  final_integrated <- FindNeighbors(final_integrated, reduction = "harmony", dims = 1:20)
  final_integrated <- FindClusters(final_integrated, resolution = 0.5)
}

# Ensure data is normalized
if (!"data" %in% names(final_integrated[["RNA"]]@layers)) {
  final_integrated <- NormalizeData(final_integrated)
}

final_integrated <- JoinLayers(final_integrated)

# Saving UMAP with clusters
umap_clusters <- DimPlot(final_integrated, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
ggsave(file.path(final_dir, "UMAP_Clusters.png"), plot = umap_clusters, width = 10, height = 8)

# Get the list of clusters
clusters <- unique(final_integrated$seurat_clusters)
cat("Clusters found:", length(clusters), "\n")

# Function to convert genes to Entrez IDs
convert_to_entrez <- function(genes) {
  entrez_ids <- mapIds(org.Hs.eg.db, keys = genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")
  entrez_ids <- entrez_ids[!is.na(entrez_ids)]
  return(entrez_ids)
}

# Loop through each cluster for DEG, GO, GSEA analysis and cell saving
for (cluster in clusters) {
  cat("Processing cluster", cluster, "\n")
  
  # --- Saving cell information in the cluster ---
  if (!is.data.frame(final_integrated@meta.data)) {
    stop("meta.data is not a data.frame")
  }
  
  cluster_cells <- final_integrated@meta.data %>%
    dplyr::filter(seurat_clusters == cluster) %>%
    dplyr::select(cell_type, orig.ident)
  
  write.csv(cluster_cells,
            file.path(cluster_cells_dir, paste0("Cells_Cluster_", cluster, ".csv")),
            row.names = TRUE)
  
  # Find differentially expressed genes (DEG)
  Idents(final_integrated) <- "seurat_clusters"
  deg <- FindMarkers(final_integrated, ident.1 = cluster, logfc.threshold = 0.25, min.pct = 0.1,
                     test.use = "wilcox", only.pos = TRUE)
  
  # Add gene names as a column
  deg$gene <- rownames(deg)
  
  # Filtering by significance and saving DEG
  deg_signif <- deg %>% dplyr::filter(p_val_adj < 0.05)
  write.csv(deg_signif, file.path(final_dir, paste0("DEG_Cluster_", cluster, ".csv")), row.names = FALSE)
  
  # Convert genes to Entrez IDs for GO and GSEA
  genes <- deg_signif$gene
  entrez_ids <- convert_to_entrez(genes)
  
  # If not enough genes for analysis, skip cluster
  if (length(entrez_ids) < 5) {
    cat("Insufficient genes for analysis in cluster", cluster, "\n")
    next
  }
  
  # --- GO Analysis ---
  go_enrich <- enrichGO(gene = entrez_ids,
                        OrgDb = org.Hs.eg.db,
                        keyType = "ENTREZID",
                        ont = "ALL",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.2)
  
  # Simplify GO results (remove redundant terms)
  if (!is.null(go_enrich) && nrow(go_enrich) > 0) {
    go_simplified <- simplify(go_enrich, cutoff = 0.7, by = "p.adjust", select_fun = min)
    
    # Save GO results
    write.csv(as.data.frame(go_simplified),
              file.path(go_data_dir, paste0("GO_Cluster_", cluster, ".csv")),
              row.names = FALSE)
    
    # GO Visualization (dotplot)
    go_plot <- dotplot(go_simplified, showCategory = 10) +
      ggtitle(paste("GO Enrichment - Cluster", cluster))
    ggsave(file.path(go_plots_dir, paste0("GO_Dotplot_Cluster_", cluster, ".png")),
           plot = go_plot, width = 10, height = 8)
  } else {
    cat("GO analysis failed for cluster", cluster, ": no significant results\n")
  }
  
  # --- GSEA Analysis ---
  # Prepare gene list with logFC for GSEA
  gene_list <- deg$avg_log2FC
  names(gene_list) <- deg$gene
  gene_list <- gene_list[!is.na(names(gene_list))]
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # Convert to Entrez IDs
  entrez_gene_list <- convert_to_entrez(names(gene_list))
  gene_list_entrez <- gene_list[names(gene_list) %in% names(entrez_gene_list)]
  names(gene_list_entrez) <- entrez_gene_list[names(gene_list_entrez)]
  
  # Run GSEA using MSigDB (Hallmark pathways)
  gsea_res <- GSEA(geneList = gene_list_entrez,
                   TERM2GENE = msigdbr(species = "Homo sapiens", category = "H") %>%
                     dplyr::select(gs_name, entrez_gene),
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH")
  
  # Save GSEA results
  if (!is.null(gsea_res) && nrow(gsea_res) > 0) {
    write.csv(as.data.frame(gsea_res),
              file.path(gsea_data_dir, paste0("GSEA_Cluster_", cluster, ".csv")),
              row.names = FALSE)
    
    # GSEA Visualization (gseaplot)
    top_pathways <- gsea_res$ID[1:min(5, nrow(gsea_res))] # Top 5 pathways
    for (pathway in top_pathways) {
      gsea_plot <- gseaplot2(gsea_res, geneSetID = pathway, title = pathway)
      ggsave(file.path(gsea_plots_dir, paste0("GSEA_Cluster_", cluster, "_", gsub(":", "_", pathway), ".png")),
             plot = gsea_plot, width = 10, height = 8)
    }
  } else {
    cat("GSEA analysis failed for cluster", cluster, ": no significant results\n")
  }
  
  # --- Skip UMAP visualization for each individual cluster as per logic ---
  cat("Skipping UMAP visualization for cluster", cluster, "\n")
}

cat("Functional annotation complete, moving to combined Barplot generation\n")


# --- Creating a combined Barplot for all clusters ---
cat("Creating a combined Barplot for all clusters\n")

barplot_list <- list() # List to store barplots for each cluster

for (cluster in clusters) {
  cat("Processing cluster files for Barplot:", cluster, "\n")
  cluster_cells_file <- file.path(cluster_cells_dir, paste0("Cells_Cluster_", cluster, ".csv"))
  
  if (file.exists(cluster_cells_file)) {
    cells_data <- read.csv(cluster_cells_file, row.names = 1)
    
    # Define cell type for barplot
    cells_data <- cells_data %>%
      mutate(barplot_cell_type = case_when(
        orig.ident == "cancer" ~ "Cancer",
        grepl("embr", orig.ident, ignore.case = TRUE) ~ as.character(cell_type), # Use grepl for embryonic data
        TRUE ~ as.character(orig.ident) # Fallback
      ))
    
    # Count cells by types
    cell_counts <- cells_data %>%
      group_by(barplot_cell_type) %>%
      summarise(n = n())
    
    # Create barplot for the cluster
    cluster_barplot <- ggplot(cell_counts, aes(x = barplot_cell_type, y = n, fill = barplot_cell_type)) +
      geom_bar(stat = "identity") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            legend.position = "none") +
      labs(title = paste("Cluster", cluster), x = "Cell Type", y = "Number of Cells") +
      ggtitle(paste("Cluster", cluster, "- Cell Type Composition")) +
      theme(plot.title = element_text(hjust = 0.5, size = 10))
    
    barplot_list[[paste0("Cluster_", cluster)]] <- cluster_barplot
  } else {
    cat("File not found for cluster", cluster, ":", cluster_cells_file, "\n")
  }
}

# Combine all barplots into one figure
combined_barplot <- wrap_plots(barplot_list, ncol = 3) 

# Save combined barplot
ggsave(file.path(final_dir, "Combined_Barplots_Clusters.png"), plot = combined_barplot, width = 20, height = 40)

cat("Combined Barplot visualization finished!\n")
cat("Functional annotation and cell visualization complete!\n")