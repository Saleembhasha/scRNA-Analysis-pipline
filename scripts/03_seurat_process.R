#!/usr/bin/env Rscript
suppressPackageStartupMessages({
    library(Seurat)
    library(qs)
    library(jsonlite)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/00_utils.R"))
source(file.path(project_dir, "R/03_sct.R"))
source(file.path(project_dir, "R/04_core_seurat.R"))
source(file.path(project_dir, "R/10_plots.R"))
source(file.path(project_dir, "R/11_export.R"))



args <- commandArgs(trailingOnly=TRUE)
#config_file <- args[1]
#cfg <- yaml::read_yaml(config_file)

obj_file <- args[1]
param_file <- args[2]
cfg <- jsonlite::fromJSON(param_file)

set.seed(cfg$seed)

# Create directories
#dir.create("Objects", showWarnings = FALSE)
dir.create("Seurat", recursive = TRUE, showWarnings = FALSE)

# load Qc filtered seurat object
message("Loading Seurat object...")
seuObj <- qread(obj_file)


# ----  Standard seurat processing ----
message("Running standard Seurat pipeline...")
seuObj <- run_standard_seurat(seuObj, cfg$processing, out_dir= "")

# ---- Define cluster column ------
if ("pca_nn_res.0.5" %in% colnames(seuObj@meta.data)) {
    seuObj$seurat_clusters <- seuObj@meta.data[["pca_nn_res.0.5"]]
}

# ---- Save processed object ----
export_qs(seuObj,  "StandardSeurat_afterQC.qs")

# Unique colors for plotting
sample_cols <- get_single_palette(seu = seuObj, column = cfg$meta_cols$sample_id_col)
message("Sample colors: ", paste(names(sample_cols), collapse=", "))
# For Condition
condition_cols <- get_single_palette(seu = seuObj, column = cfg$meta_cols$sample_condition_col)
message("Condition colors: ", paste(names(condition_cols), collapse=", "))
# For Seurat Clusters
seurat_cols <- get_single_palette(seu = seuObj, column = "seurat_clusters")
message("Seurat colors: ", paste(names(seurat_cols), collapse=", "))

# ---- PCA and UMAP pots ----
plot_reduction_dimplots(
  seu      = seuObj,
  out_dir  = "Seurat",
  prefix   = "",
  reductions = c("pca", "umap"),
  group_bys  = c(sample = cfg$meta_cols$sample_id_col, condition = cfg$meta_cols$sample_condition_col, cluster = "seurat_clusters"),
  cols_list = list(sample = sample_cols, condition = condition_cols, cluster = seurat_cols)
)
