#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(qs)
    library(optparse)
    library(jsonlite)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/00_utils.R"))
source(file.path(project_dir, "R/01_read.R"))
source(file.path(project_dir, "R/11_export.R"))

args <- commandArgs(trailingOnly=TRUE)

data_dir <- args[1]
param_file <- args[2]
cfg <- jsonlite::fromJSON(param_file)

# create dir
#dir.create("Objects", showWarnings = FALSE, recursive = TRUE)
#obj_dir <- file.path(cfg$outdir, "Objects")
#dir.create(obj_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Read per-sample Seurat objects ----
rds_path <- file.path(data_dir, "SeuObj_list_raw.qs")
meta_file <- cfg$meta_file
if (file.exists(rds_path)) {

  message("Loaded existing object.")
  seu_obj_list <- qread(rds_path)

} else {

  message("Loading 10x files from directory.")
  seu_obj_list <- load_sc_data(
      data_dir = data_dir,
      metadata_path = meta_file
  )

}

# ---- Convert Ensembl → Symbol ----

if (any(grepl("^ENSG", rownames(seu_obj_list[[1]])))) {

  seu_obj_list <- lapply(seu_obj_list, convert_ensembl_to_symbol)

} else {

  message("Gene symbols already present")

}


# ---- Save outputs ----

qs::qsave(seu_obj_list, "SeuObj_list_raw.qs")
