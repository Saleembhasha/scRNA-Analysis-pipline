
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(tools)
})
# convert Ensembl IDs to GeneSymbol
read_10x_any <- function(path, sample_id = NULL) {
  if (dir.exists(path)) {
    mat <- Read10X(data.dir = path)
    seu <- CreateSeuratObject(counts = mat, project = sample_id %||% "scRNA")
    seu <- RenameCells(seu, add.cell.id = sample_id)
  } else if (file.exists(path) && grepl("\\.h5$", path, ignore.case = TRUE)) {
    mat <- Read10X_h5(path)
    seu <- CreateSeuratObject(counts = mat, project = sample_id %||% "scRNA")
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
    seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")
    seu <- RenameCells(seu, add.cell.id = sample_id)
  } else {
    stop("counts_path not found or unsupported: ", path)
  }
  seu
}

# read any object ("sce", "seurat", "h5ad") and conver to any object
load_objects <- function(input_file, return_type = c("sce", "seurat", "h5ad"), out_file = NULL) {
  
  return_type <- match.arg(return_type)
  
  suppressPackageStartupMessages({
    library(Seurat)
    library(SingleCellExperiment)
    library(zellkonverter)
    library(qs)
  })
  
  message("Loading input file: ", input_file)
  
  ext <- tools::file_ext(input_file)

  # Helper: ensure we have SCE for h5ad writing
  to_sce <- function(obj) {
    if (inherits(obj, "SingleCellExperiment")) return(obj)
    if (inherits(obj, "Seurat")) {
      return(as.SingleCellExperiment(obj, assay = DefaultAssay(obj)))
    }
    stop("Cannot convert object to SingleCellExperiment")
  }

  # -----------------------------
  # R objects (.rds / .qs)
  # -----------------------------
  if (ext %in% c("rds", "qs")) {
    
    obj <- if (ext == "rds") readRDS(input_file) else qs::qread(input_file)
    message("Object class: ", paste(class(obj), collapse = ", "))

    # ---- Seurat ----
    if (inherits(obj, "Seurat")) {
      message("Detected Seurat object")
      
      if (return_type == "sce") {
        return(as.SingleCellExperiment(obj, assay = DefaultAssay(obj)))
      } 
      else if (return_type == "seurat") {
        return(obj)
      }
      else if (return_type == "h5ad") {
        sce <- to_sce(obj)
      }
    }
    
    # ---- SCE ----
    else if (inherits(obj, "SingleCellExperiment")) {
      message("Detected SingleCellExperiment object")
      
      if (return_type == "sce") {
        return(obj)
      } 
      else if (return_type == "seurat") {
        return(as.Seurat(obj, counts = "counts"))
      }
      else if (return_type == "h5ad") {
        sce <- obj
      }
    } 
    else {
      stop("Unsupported R object type")
    }
  }

  # -----------------------------
  # H5AD input
  # -----------------------------
  else if (ext == "h5ad") {
    
    message("Detected H5AD file")
    
    sce <- tryCatch({
      zellkonverter::readH5AD(input_file)
    }, error = function(e) {
      stop("Failed to read h5ad: ", e$message)
    })
    
    if (return_type == "sce") {
      return(sce)
    } 
    else if (return_type == "seurat") {
      return(as.Seurat(sce, counts = "counts"))
    } 
    else if (return_type == "h5ad") {
      message("Input already h5ad → returning path")
      return(normalizePath(input_file))
    }
  }

  # -----------------------------
  # Write H5AD if requested
  # -----------------------------
  if (return_type == "h5ad") {
    
    if (is.null(out_file)) {
      out_file <- sub("\\.(rds|qs)$", ".h5ad", basename(input_file))
    }
    
    message("Writing h5ad file: ", out_file)
    
    tryCatch({
      zellkonverter::writeH5AD(sce, out_file)
    }, error = function(e) {
      stop("Failed to write h5ad: ", e$message)
    })
    
    return(normalizePath(out_file))
  }

  # -----------------------------
  # Unsupported
  # -----------------------------
  else {
    stop("Unsupported file format: ", ext)
  }
}

`%||%` <- function(a, b) if (!is.null(a)) a else b
