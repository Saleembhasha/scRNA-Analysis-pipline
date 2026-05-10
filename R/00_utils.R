
safe_mkdir <- function(x) dir.create(x, showWarnings = FALSE, recursive = TRUE)

is_installed <- function(pkg) requireNamespace(pkg, quietly = TRUE)

`%||%` <- function(a, b) if (!is.null(a)) a else b

get_data_id <- function(input_tar, data_id = NULL) {
  if (!is.null(data_id) && nzchar(data_id)) return(data_id)
  bn <- basename(input_tar)
  sub("_RAW.*$|\\.tar\\.gz$|\\.tar$", "", bn)
}

create_pipeline_dirs <- function(out_root) {
  out_root <- normalizePath(out_root, mustWork = FALSE)
  dirs <- list(
    out_root   = out_root,
    data_dir   = file.path(out_root, "Data"),
    data_table = file.path(out_root, "Data", "tables"),
    data_objects = file.path(out_root, "Data", "objects"),
    qc_root    = file.path(out_root, "QC"),
    qc_before  = file.path(out_root, "QC", "BeforeQC"),
    qc_after   = file.path(out_root, "QC", "AfterQC"),
    ana_root   = file.path(out_root, "Analysis"),
    clu_root   = file.path(out_root, "Analysis", "Cluster"),
    clu_seurat = file.path(out_root, "Analysis", "Cluster", "Seurat"),
    clu_harmony= file.path(out_root, "Analysis", "Cluster", "Harmony"),
    clu_mnn    = file.path(out_root, "Analysis", "Cluster", "fastMNN"),
    Anno_dir   = file.path(out_root, "Analysis", "Annotation"),
    cellType_dir = file.path(out_root, "Analysis", "Annotation", "CellType"),
    manual_dir  = file.path(out_root, "Analysis", "Annotation", "Manual"),
    deg_dir    = file.path(out_root, "Analysis", "DEG"),
    fGSEA_dir  = file.path(out_root, "Analysis", "fGSEA"))
    
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  dirs
}

extract_tar_if_needed <- function(tar_file, out_dir) {
  if (!file.exists(tar_file)) stop("Input tar not found: ", tar_file)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # If already extracted and has .h5 files, skip extraction
  existing <- list.files(out_dir, pattern = "\\.h5$", recursive = TRUE, full.names = TRUE)
  if (length(existing) > 0) return(out_dir)

  utils::untar(tar_file, exdir = out_dir)
  out_dir
}

find_h5_files <- function(extracted_dir) {
  files <- list.files(extracted_dir, pattern = "\\.h5$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) stop("No .h5 files found in: ", extracted_dir)
  files
}