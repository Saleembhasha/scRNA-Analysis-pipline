#!/usr/bin/env Rscript
suppressPackageStartupMessages({
    library(Seurat)
    library(qs)
    library(yaml)
    library(optparse)
    library(jsonlite)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/00_utils.R"))
source(file.path(project_dir, "R/02_qc.R"))
source(file.path(project_dir, "R/11_export.R"))
source(file.path(project_dir, "R/10_plots.R"))

args <- commandArgs(trailingOnly=TRUE)
#config_file <- args[1]

#cfg <- yaml::read_yaml(config_file)

obj_file <- args[1]
param_file <- args[2]
cfg <- jsonlite::fromJSON(param_file)
set.seed(cfg$seed)

# Create folder
#dir.create("QC", showWarnings = FALSE)
#dir.create("Objects", showWarnings = FALSE)

#---- Load raw objects ----
seu_obj_list <- qread(obj_file)

# ---- Merge objects ----
seuObj <- merge_seurat_list(seu_obj_list)

# ---- load meta data -----
target_cols <- unlist(cfg$meta_cols)
meta_data <- read.csv(cfg$meta_file)
meta_data <- meta_data[, target_cols, drop = FALSE]


# ---- Attach metadata ----
if (!is.null(cfg$meta_cols$sample_condition_col)) {
  cond_col <- cfg$meta_cols$sample_condition_col
} else {
  stop("sample_condition_col not defined in config")
}

if (!cfg$meta_cols$sample_condition_col %in% colnames(seuObj@meta.data) ||
    any(is.na(seuObj@meta.data[[cfg$meta_cols$sample_condition_col]]))) {

  if (file.exists(cfg$meta_file)) {

    seuObj <- attach_metadata(seuObj, meta_data, id_col = cfg$meta_cols$sample_id_col)

  } else {

    stop("Metadata file not found: ", cfg$meta_file)

  }

}

# ---- Set identities ----
Idents(seuObj) <- seuObj@meta.data[[cfg$meta_cols$sample_id_col]]

# ---- qc before filtering -----
save_violin_qc(seuObj,  "violin_beforeQC.png") 
save_feature_relations(seuObj, "feature_relations_beforeQC.png")
save_qc_scatter(seuObj, group_col = cfg$meta_cols$sample_condition_col, out_file = "scatter_plot_beforeQC.png")

# ---- Save merged object ----
qs::qsave(seuObj, "SeuObj_unfiltered.qs")

# ---- split by sample ----
seu_obj_list <- SplitObject(seuObj, split.by = cfg$meta_cols$sample_id_col)

# ---- qc filtering per sample ----
if (cfg$qc$mode == "custom_scRNA") {
  cat("\nApplying QC filtering per sample (mode: ", cfg$qc$mode,")...\n")
  result_filter <- filter_samples_qc( samples_list = seu_obj_list, qc = cfg$qc$custom_scRNA)
  
} else if (cfg$qc$mode == "custom_snRNA") {
  cat("\nApplying QC filtering per sample (mode: ", cfg$qc$mode,")...\n")
  result_filter <- filter_snRNA_samples_qc( samples_list = seu_obj_list, qc = cfg$qc$custom_snRNA)

} else {
  stop("Unsupported QC mode: ", cfg$qc$mode)
}

meta_data <- read.csv(cfg$meta_file, header=TRUE)
write_qc_summary(result_filter$qc_summary, meta_data,  "qc_summary.csv")
samples_filt <- result_filter$samples_filt

# ----- save filtered objects ----
export_qs(samples_filt, "SeuObj_list_filtered.qs")

# ----  Merge ----
cat("\nMerging samples...\n")
#merged <- merge_seurat_list(samples_filt)
merged <- Reduce(function(x,y) merge(x, y), samples_filt)
merged[["RNA"]] <- as(merged[["RNA"]], "Assay5")
merged[["RNA"]] <- JoinLayers(merged[["RNA"]])
#assay_v3 <- CreateAssayObject(counts = merged[["RNA"]]$counts)
#merged[["RNA"]] <- assay_v3

# --- qc plots after filtering -------
save_violin_qc(merged,  "violin_afterQC.png")
save_feature_relations(merged,"feature_relations_afterQC.png")
save_qc_scatter(merged, group_col = cfg$meta_cols$sample_condition_col, out_file =  "scatter_plot_afterQC.png")

# --- save merged object after filtering ---
qs::qsave(merged,  "SeuObj_merged_filtered.qs")