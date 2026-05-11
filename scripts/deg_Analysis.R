#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
  library(MAST)
  library(jsonlite)
})
project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/08_deg.R"))
source(file.path(project_dir, "R/01_read.R"))

# Read argument
args <- commandArgs(trailingOnly = TRUE)

seurat_file <- args[1]
anno_mode <- args[2] # "CellTypist" or "Custom_Annotation"
params_file <- args[3]

cfg <- fromJSON(params_file)

set.seed(cfg$seed)

message(paste(anno_mode," DEG Analysis started.....!"))

# Load Seurat Object

message("Loading Seurat object")
seuObj <- load_objects(seurat_file, return_type = "seurat")

# add annotation files

#  Detect groups automatically
all_groups <- unique(seuObj@meta.data[[cfg$meta_cols$sample_condition_col]])
if (cfg$deg$control %in% all_groups) {
  message("Control group specified: ", cfg$deg$control)
  ident_2 <- cfg$deg$control
} else {
  message("No control group specified. Attempting to detect control group automatically...")
  ident_2 <- all_groups[grep("Control|control|Donor|donor|Healthy|healthy|Normal|normal|CTL",
       all_groups,
       ignore.case = TRUE)
  ][1]
}


ident_1_list <- setdiff(all_groups, ident_2)

ident_1_list <- ident_1_list[!is.na(ident_1_list)]

message("Groups detected: ", paste(all_groups, collapse=","))
message("Reference group: ", ident_2)
message("Comparison groups: ", paste(ident_1_list, collapse=","))

# Run DEGs
if (anno_mode == "CellTypist") {

  message("Running DEG using CellTypist annotation")

  dir.create(anno_mode, recursive = TRUE, showWarnings = FALSE)

  celltype_col <- cfg$annotation$CellTypist$celltype_out_col
 

} else if (anno_mode == "Custom_Annotation") {

  message("Running DEG using Custom annotation")

  dir.create(anno_mode, recursive = TRUE, showWarnings = FALSE)

  celltype_col <- cfg$annotation$custom_anno$celltype_out_col
  

} else {
  stop("Unknown mode: ", anno_mode)
}

all_deg <- list()

for (target in ident_1_list) {

  compare <- gsub(" ", "", paste0(target, "_VS_", ident_2))

  deg_result <- run_mast_deg_by_celltype(
    seu = seuObj,
    group_col = cfg$meta_cols$sample_condition_col,
    ident_1 = as.character(target),
    ident_2 = as.character(ident_2),
    celltype_col = celltype_col,
    min_cells_per_group = cfg$deg$min_cells_group,
    test_use = cfg$deg$test,
    min_pct = cfg$deg$min_pct,
    logfc_threshold = cfg$deg$logfc_threshold,
    outdir = anno_mode,
    out_base = file.path(cfg$outdir, "DEGs", anno_mode),
  )

  all_deg[[compare]] <- deg_result
}

saveRDS(all_deg, file = file.path(anno_mode, paste0(anno_mode, "_DEGs.rds")))