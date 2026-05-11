#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(tidyverse)
})

project_dir <- Sys.getenv("NXF_PROJECT_DIR")
source(file.path(project_dir, "R/00_utils.R"))
source(file.path(project_dir, "R/10_plots.R"))
# Read arguments from Nextflow
args <- commandArgs(trailingOnly = TRUE)

seurat_file <- args[1]
params_file <- args[2]

cfg <- jsonlite::fromJSON(params_file)

set.seed(cfg$seed)

marker_file <- cfg$annotation$custom_anno$custom_markers
if (!file.exists(marker_file)) {
    stop(paste("Marker file NOT found:", marker_file))
}

outdir <- "Custom_Annotation"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object
message("Loading Seurat object...")

seuObj <- qs::qread(seurat_file)

#seuObj@meta.data[[cfg$meta_cols$sample_condition_col]] <- as.factor(seuObj@meta.data[[cfg$meta_cols$sample_condition_col]])
#seuObj@meta.data[[cfg$meta_cols$sample_id_col]] <- as.factor(seuObj$orig.ident)


# Read marker genes
message("Reading marker file...")
if (grepl("\\.csv$", marker_file, ignore.case = TRUE)) {
    refGene_marker <- read.csv(marker_file, stringsAsFactors = FALSE)

    celltype_list <- split(refGene_marker$Genes,
                           refGene_marker$Cell_types)
} else if (grepl("\\.rds$", marker_file, ignore.case = TRUE)) {
    celltype_list <- readRDS(marker_file)
} else {
    stop("Unsupported marker file format. Please provide a CSV or RDS file.")
}

# Module score calculation
message("Calculating module scores...")

seuObj <- AddModuleScore(
  object = seuObj,
  features = celltype_list,
  name = "Cellmarker_"
)

score_cols <- grep("^Cellmarker_", colnames(seuObj@meta.data), value = TRUE)

state_names <- names(celltype_list)

stopifnot(length(score_cols) == length(state_names))

# Assign cell types

message("Assigning cell types...")

scores_mat <- seuObj@meta.data[, score_cols]

max_idx <- apply(scores_mat,1,which.max)

seuObj$Custom_celltype <- factor(state_names[max_idx])

table(seuObj$Custom_celltype)

# Save object
qs::qsave(seuObj, file = "Custom_Annotation_seuObj.qs")
Annodata <- seuObj@meta.data %>%
            rownames_to_column("Cell_id") %>%
            dplyr::select(cfg$custom_anno$celltype_out_col)


write.csv(Annodata, file= file.path(outdir, "Custom_annotation.csv"), row.names=FALSE)

# Save cell counts
celltype_ncells <- data.frame(
  table(seuObj$Custom_celltype)
)

write.csv(celltype_ncells, file = file.path(outdir, "NumberofCellsIn_predicted_Celltype.csv"), row.names = FALSE)

#  Plotting
message("Generating annotation plots...")

celltype_col <- get_single_palette(
  seu = seuObj,
  column = "Custom_celltype"
)

plot_reduction_dimplots(
  seu = seuObj,
  out_dir = outdir,
  prefix = "Custom_markers",
  reductions = c("pca","umap","umap_harmony","umap_mnn"),
  group_bys = c(Celltype="Custom_celltype"),
  cols_list = list(Celltype=celltype_col),
  width = 12,
  height = 6
)

# Condition wise plots
plot_reduction_dimplots(
  seu = seuObj,
  out_dir = outdir,
  prefix = "Custom_markers_ConditionWise",
  reductions = c("pca","umap","umap_harmony","umap_mnn"),
  group_bys = c(Celltype="Custom_celltype"),
  cols_list = list(Celltype=celltype_col),
  split.by = "Sample_Condition",
  width = 20,
  height = 6
)
# Composition plots
stack_path <- file.path(outdir, "stack_plots")
dir.create(stack_path, recursive = TRUE, showWarnings = FALSE)

stack <- plot_seurat_composition(
  seuObj,
  x_col ="Sample_Condition",
  fill_col = "Custom_celltype",
  fill_colors = celltype_col,
  value = "percent"
)

ggsave( file.path(stack_path, "ConditionWise_CelltypeFraction.png"), stack, width = 10,height = 5,dpi = 300)
# Cluster comparison plots
methods <- c(
  "seurat_clusters",
  "Harmony_clusters",
  "fastMNN_clusters"
)
for (meth in methods) {
  outfile <- file.path(stack_path, paste0(toupper(meth), "_CelltypeCount.png"))
  plot1 <- plot_seurat_composition(
    seuObj,
    x_col = meth,
    fill_col = "Custom_celltype",
    value = "count"
  )

  ggsave(filename = outfile, plot = plot1, width = 8, height = 5, dpi = 300)

  outfile <- file.path(stack_path, paste0(toupper(meth), "_CelltypePercent.png"))
  plot2 <- plot_seurat_composition(
    seuObj,
    x_col = meth,
    fill_col = "Custom_celltype",
    value = "percent"
  )

  ggsave(filename = outfile, plot = plot2, width = 8, height = 5, dpi = 300)
}

qsave(seuObj, file = "Custom_Annotation_seuObj.qs")

message("✅ Custom Annotation Completed Successfully")