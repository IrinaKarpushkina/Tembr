# 4_Start_Integrated_with_Embryo.R

# Loading annotated cancer cells and embryonic data
# annotated_dir was defined in script 1 as results/Annotated
cancer_cells <- readRDS(file.path(annotated_dir, "Cancer_Annotated_Seurat.rds"))
embr <- readRDS(file.path(data_path, "EB_MT_20_new.rds"))

# Check gene intersection
common_genes <- intersect(rownames(embr), rownames(cancer_cells))
if (length(common_genes) < 500) {
  stop("Insufficient gene intersection between embryonic and cancer cells for integration.")
}

# Define parameter grids for different methods
param_grid_seurat <- list(dims = c(20, 30))
param_grid_harmony <- list(theta = c(1, 2), dims = c(20, 30))
param_grid_scvi <- list(n_latent = c(10, 20, 30))
param_grid_scalign <- list(dims = c(10, 20))
param_grid_sctransform <- list(vst_flavor = c("v1", "v2"))

# Source integration scripts from the scripts directory
source("scripts/4.1_Integrated_Harmony.R")
source("scripts/4.2_Integrated_Seurat.R")
source("scripts/4.3_Integrated_scVI.R")
source("scripts/4.4_SCTransform.R")
#source("scripts/4.5_scAlign.R")

# Combine all results into a single list
all_results <- c(seurat_results, harmony_results, scvi_results, sctransform_integration_results)

# Extract metrics into a dataframe
metrics_df <- data.frame(
  Method = names(all_results),
  t(sapply(all_results, function(x) x$metrics))
)

# Normalization function
normalize <- function(x) {
  if (max(x) == min(x)) return(rep(1, length(x)))  # Avoid division by zero
  (x - min(x)) / (max(x) - min(x))
}

# Apply normalization to metrics
metrics_df_normalized <- metrics_df %>%
  mutate(
    kBET_norm = normalize(kBET),
    ASW_norm = normalize(ASW),
    ARI_norm = normalize(ARI),
    ASW_type_norm = normalize(ASW_type)
  )

# Calculate total score as the mean of normalized metrics
metrics_df_normalized <- metrics_df_normalized %>%
  mutate(Score = (kBET_norm + ASW_norm + ARI_norm + ASW_type_norm) / 4)

# Identify the best integration method
best_integration <- metrics_df_normalized %>%
  arrange(desc(Score)) %>%
  slice(1)

cat("Best integration based on all metrics:\n")
print(best_integration)

# Save the best integration object
# integ_embr_dir was defined in script 1 as results/Integrated_with_Embr
best_method <- best_integration$Method
best_obj <- all_results[[best_method]]$obj
saveRDS(best_obj, file.path(integ_embr_dir, "best_integration.rds"))

# Build barplots for metric comparison
# Note: library(reshape2) or similar might be required for melt
metrics_long <- reshape2::melt(metrics_df, id.vars = "Method", variable.name = "Metric", value.name = "Value")
p <- ggplot(metrics_long, aes(x = Method, y = Value, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~Metric, scales = "free_y") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Comparison of Raw Integration Metrics") +
  labs(x = "Method and Parameters", y = "Metric Value")
ggsave(file.path(integ_embr_dir, "metrics_comparison_barplot.png"), p, width = 12, height = 8)

# Build barplots for normalized metrics and total score
metrics_norm_long <- reshape2::melt(metrics_df_normalized, id.vars = "Method", 
                          measure.vars = c("kBET_norm", "ASW_norm", "ARI_norm", "ASW_type_norm", "Score"),
                          variable.name = "Metric", value.name = "Value")
p_norm <- ggplot(metrics_norm_long, aes(x = Method, y = Value, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~Metric, scales = "free_y") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Comparison of Normalized Metrics and Total Score") +
  labs(x = "Method and Parameters", y = "Normalized Value")
ggsave(file.path(integ_embr_dir, "metrics_normalized_comparison_barplot.png"), p_norm, width = 12, height = 8)

# UMAP output of the best integration
p_best <- DimPlot(best_obj, reduction = "umap", group.by = "cell_origin") +
  ggtitle(paste("Best Integration:", best_method))
ggsave(file.path(integ_embr_dir, "best_integration_UMAP.png"), p_best, width = 10, height = 8)

# Diagnostic info
cat("Assay for metrics:", assay_use, "\n")
cat("Layer for metrics:", layer_use, "\n")
cat("Assays in seurat_obj:", names(best_obj@assays), "\n")
cat("Layers in selected assay:", Layers(best_obj, assay = assay_use), "\n")