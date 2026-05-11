#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(MAST)
  library(jsonlite)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/09_fgsea.R"))
source(file.path(project_dir, "R/10_plots.R"))


# Read argument
args <- commandArgs(trailingOnly = TRUE)

deg_dir <- args[1]
anno_mode <- args[2] # "CellTypist" or "Custom_Annotation"
params_file <- args[3]

cfg <- fromJSON(params_file)

set.seed(cfg$seed)

message(paste(anno_mode," fGSEA Analysis started.....!"))

path<-cfg$data_dir
dataID <- sub("_RAW$", "", basename(path))
# create output directory for fGSEA results
#outdir <- file.path(cfg$outdir,"fGSEA")

#dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


# --------- fGSEA Analysis ----------
if (!cfg$fgsea) {
  message("fGSEA Analysis skipped as per config")
  quit(save = "no")
}

message("fGSEA Analysis started.....!")
if (anno_mode == "CellTypist") {

  message("Using CellTypist annotation for fGSEA")
  
  dir.create(anno_mode , recursive = TRUE, showWarnings = FALSE)
  # deg_dir actually contains multiple file paths
  deg_files <- unlist(strsplit(deg_dir, " "))

} else if (anno_mode == "Custom_Annotation") {

  message("Using Custom annotation for fGSEA")

  dir.create(anno_mode , recursive = TRUE, showWarnings = FALSE)
  # deg_dir actually contains multiple file paths
  deg_files <- unlist(strsplit(deg_dir, " "))

} else {
  stop("Unknown mode: ", anno_mode)
}

if (length(deg_files) == 0) {
  stop("No valid DEG CSV files found in input list")
}

message("Found ", length(deg_files), " DEG files")


# run fGSEA for each DEG file
for (f in deg_files) {

  message("Running fGSEA for: ", basename(f))

  run_gsea_pipeline(
    file_path = f,
    out_dir = anno_mode,
    dataset_id = dataID ,
    anno_type = anno_mode,
    method = "fgsea",
    output_suffix = tools::file_path_sans_ext(basename(f))
  )
}



