suppressPackageStartupMessages({
    library(Seurat)
    library(qs)
    library(jsonlite)
    library(SingleCellExperiment)
    library(zellkonverter)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/00_utils.R"))
source(file.path(project_dir, "R/03_sct.R"))
source(file.path(project_dir, "R/11_export.R"))
source(file.path(project_dir, "R/10_plots.R"))
source(file.path(project_dir, "R/05_batchMix.R"))
source(file.path(project_dir, "R/04_core_seurat.R"))

args <- commandArgs(trailingOnly=TRUE)

obj_file <- args[1]
param_file <- args[2]

cfg <- fromJSON(param_file)

set.seed(cfg$seed)

# ---- load data ------
seuObj <- qread(obj_file)

# ---- creat uotput directory -----
dir.create("Harmony", showWarnings = FALSE)
dir.create("fastMNN", showWarnings = FALSE)

# ----  run harmony ----
seuObj <- run_harmony_workflow(seuObj, batch_var= "orig.ident", cfg$processing)


# ----  run fastMNN ----
seuObj <- run_fastmnn_workflow(seuObj, batch_var= "orig.ident", cfg$processing)

# ---- Save Object, PCA & UMAP for all methodes ----
seuObj@meta.data[["seurat_clusters"]]<- seuObj@meta.data[["pca_nn_res.0.5"]]
export_qs(seuObj, "StandardSeurat_afterQC_batchcorrected.qs")


# ----- Unique colors for plotting -------
sample_cols <- get_single_palette(seu = seuObj, column = "Sample_geo_accession")
message("Sample colors: ", paste(names(sample_cols), collapse=", "))
# For Condition
condition_cols <- get_single_palette(seu = seuObj, column = "Sample_Condition")
message("Condition colors: ", paste(names(condition_cols), collapse=", "))
# For Harmony Clusters
harmony_cols <- get_single_palette(seu = seuObj, column = "Harmony_clusters")
message("Harmony colors: ", paste(names(harmony_cols), collapse=", "))
# For fastMNN Clusters
mnn_cols <- get_single_palette(seu = seuObj, column = "fastMNN_clusters")
message("fastMNN colors: ", paste(names(mnn_cols), collapse=", "))

# ------ create PCA and UMAP plots --------
plot_reduction_dimplots(
  seu      = seuObj,
  out_dir  =  "Harmony",
  prefix   = "",
  reductions = c("harmony", "umap_harmony"),
  group_bys  = c(sample = "Sample_geo_accession", condition = "Sample_Condition", cluster = "Harmony_clusters"),
  cols_list = list(sample = sample_cols, condition = condition_cols, cluster = harmony_cols)
)
plot_reduction_dimplots(
  seu      = seuObj,
  out_dir  =  "fastMNN",
  prefix   = "",
  reductions = c("mnn", "umap_mnn"),
  group_bys  = c(sample = "Sample_geo_accession", condition = "Sample_Condition", cluster = "fastMNN_clusters"),
  cols_list = list(sample = sample_cols, condition = condition_cols, cluster = mnn_cols)
)

# ----  batch mixing ----
message("Computing batch mixing metrics...")
#dims_use <- as.numeric(cfg$processing$cluster$dims_use) %||% 50
#dims_use <- 1:dims_use
#mix_before <- compute_knn_batch_mixing_simple(seuObj, reduction = "pca", batch_var= "orig.ident", dims= dims_use, k= cfg$batch$k)
#mix_harmony <- compute_knn_batch_mixing_simple(seuObj, reduction = "harmony",batch_var= "orig.ident", dims= dims_use, k= cfg$batch$k)
#mix_mnn <- compute_knn_batch_mixing_simple(seuObj, reduction = "mnn", batch_var= "orig.ident", dims= dims_use, k= cfg$batch$k)
#save_batch_mixing_barplot(mix_before, mix_harmony, mix_mnn, out_file= "batch_mixing_barplot.png")

# ----  Export h5ad file ----
if(isTRUE(cfg$annotation$run_celltypist)){
  message("Exporting h5ad file...")
  tmp_file <- file.path(Sys.getenv("TMPDIR", "/tmp"), "StandardSeurat_afterQC_batchcorrected.h5ad")
  # Remove if exists
  if (file.exists(tmp_file)) file.remove(tmp_file)
  #sce <- as.SingleCellExperiment(seuObj,assay = DefaultAssay(seuObj))
  export_h5ad_if_enabled(seuObj, enabled= TRUE, out_file= tmp_file)
  # Copy to Nextflow working directory
  file.copy(tmp_file, "StandardSeurat_afterQC_batchcorrected.h5ad", overwrite = TRUE)
  #anndataR::write_h5ad(sce, "CellTypist_Annotated.h5ad")
  message("H5AD export completed successfully.")
}





