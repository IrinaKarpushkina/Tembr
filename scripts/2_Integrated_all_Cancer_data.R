# 2_Integrated_all_Cancer_data.R

# -------------------------------
# Step 2. Sample Integration (Harmony)
# -------------------------------

# Merge all processed objects
merged_seurat <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list))
merged_seurat <- NormalizeData(merged_seurat)
merged_seurat <- FindVariableFeatures(merged_seurat)
merged_seurat <- ScaleData(merged_seurat)
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(merged_seurat))

# Integration using Harmony (grouping by original identifier)
merged_seurat <- RunHarmony(merged_seurat, group.by.vars = "orig.ident")
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:20)

# Saving the integrated object and UMAP plot
saveRDS(merged_seurat, file = file.path(cancer_int_dir, "Integrated_Seurat_Object.rds"))
umap_int <- DimPlot(merged_seurat, reduction = "umap", group.by = "orig.ident")
ggsave(filename = file.path(cancer_int_dir, "Integrated_UMAP.png"), plot = umap_int)

source("scripts/3_Annotated_cancer_cells.R")