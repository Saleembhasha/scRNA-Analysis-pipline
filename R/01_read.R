
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(tools)
})

# convert Ensembl IDs to Gene Symbols, keeping the most expressed per symbol
convert_ensembl_to_symbol <- function(seu) {
  # 1. Get current Ensembl IDs
  ensembl_ids <- rownames(seu)
  # 2. Map Ensembl to Symbol
  mapping_vec <- mapIds(org.Hs.eg.db, 
                    keys = ensembl_ids, 
                    column = "SYMBOL", 
                    keytype = "ENSEMBL", 
                    multiVals = "first")
  
 # 3. Create a mapping table and calculate expression
  # Use JoinLayers if your object was previously merged, 
  # but for a list of individual samples, this standard way is fine.
  gene_stats <- data.frame(
    ensembl = ensembl_ids,
    symbol = mapping_vec,
    # Use layer = "counts" for Seurat v5
    total_exp = rowSums(GetAssayData(seu, layer = "counts")),
    stringsAsFactors = FALSE
  )
  
  # 4. Remove NAs and find the "Winner" Ensembl ID for each Symbol
  best_genes <- gene_stats %>%
    filter(!is.na(symbol)) %>%
    group_by(symbol) %>%
    slice_max(order_by = total_exp, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  # 5. Extract the matrices for the "Winner" IDs only
  counts_mtx <- GetAssayData(seu, layer = "counts")[best_genes$ensembl, ]
  #data_mtx <- GetAssayData(seu, layer = "data")[best_genes$ensembl, ]
  
  # 6. CRITICAL: Rename the matrices before creating the new object
  # This ensures Dimnames[[1]] always matches Dim[1]
  rownames(counts_mtx) <- best_genes$symbol
  #rownames(data_mtx) <- best_genes$symbol
  
  # 7. Create a brand new Seurat Object (cleanest way to avoid Assay sync errors)
  # We keep the old metadata
  new_seu <- CreateSeuratObject(
    counts = counts_mtx,
    meta.data = seu@meta.data,
    project = Project(seu)
  )
   
  return(new_seu)
}


read_10x_any <- function(path, sample_id = NULL, min.cells = 3, min.features = 200,
                         mito_pattern = "^MT-", ribo_pattern = "^RP[SL]") {

  if (length(list.files(path, pattern =  "^matrix\\.mtx(\\.gz)?$")) > 3) {
    # prefixed triplets inside directory (e.g., GSM1_LUNG1_matrix.mtx.gz etc.)
    bn <- list.files(path, recursive = TRUE)
    mtx_pref  <- bn[grepl(paste0("^", sample_id, ".*_matrix\\.mtx(\\.gz)?$"), bn, ignore.case = TRUE)][1]
    feat_pref <- bn[grepl(paste0("^", sample_id, ".*_(features|genes)\\.tsv(\\.gz)?$"), bn, ignore.case = TRUE)][1]
    bc_pref   <- bn[grepl(paste0("^", sample_id, ".*_(barcode|barcodes)\\.tsv(\\.gz)?$"), bn, ignore.case = TRUE)][1]

    # stage into temp folder with standard names
    tmp <- file.path(path, sample_id)
    dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
    # keep extension as gz if source is gz, else plain
    isgz_mtx  <- grepl("\\.gz$", mtx_pref,  ignore.case = TRUE)
    isgz_feat <- grepl("\\.gz$", feat_pref, ignore.case = TRUE)
    isgz_bc   <- grepl("\\.gz$", bc_pref,   ignore.case = TRUE)
    file.copy(file.path(path, mtx_pref),  file.path(tmp, if (isgz_mtx)  "matrix.mtx.gz"   else "matrix.mtx"),  overwrite = TRUE)
    file.copy(file.path(path, feat_pref), file.path(tmp, if (isgz_feat) "features.tsv.gz" else "features.tsv"), overwrite = TRUE)
    file.copy(file.path(path, bc_pref),   file.path(tmp, if (isgz_bc)   "barcodes.tsv.gz" else "barcodes.tsv"), overwrite = TRUE)
    mat <- Seurat::Read10X(data.dir = tmp)
    rna <- if (is.list(mat)) (mat[["Gene Expression"]] %||% mat[["RNA"]] %||% mat[[1]]) else mat

    seu <- Seurat::CreateSeuratObject(
       counts = rna,
       project = sample_id %||% "scRNA",
       min.cells = min.cells,
      min.features = min.features
    )
    seu$sample <- sample_id
    seu[["percent.mt"]] <- Seurat::PercentageFeatureSet(seu, pattern = mito_pattern)
    seu[["percent.rb"]] <- Seurat::PercentageFeatureSet(seu, pattern = ribo_pattern)
    seu <- Seurat::RenameCells(seu, add.cell.id = sample_id)
    return(seu)
  } else if (dir.exists(path)) {
    mat <- Read10X(data.dir = path)
    seu <- CreateSeuratObject(counts = mat, project = sample_id %||% "scRNA")
    seu <- RenameCells(seu, add.cell.id = sample_id)
    return(seu)
  } else if (file.exists(path) && grepl("\\.h5$", path, ignore.case = TRUE)) {
    mat <- Read10X_h5(path)
    if (is.list(mat)) {
      message("Sample ", sample_id, " modalities: ", paste(names(mat), collapse = ", ")) # nolint
      rna <- mat[["Gene Expression"]] %||% mat[["RNA"]]
      if (is.null(rna)) stop("No 'Gene Expression' (or 'RNA') modality found in: ", i) # nolint
    } else {
      rna <- mat
    }
    seu <- CreateSeuratObject(counts = rna,
       project = sample_id %||% "scRNA", # nolint
       min.cells = min.cells,
       min.features = min.features)
    seu$sample <- sample_id
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
    seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")
    seu <- RenameCells(seu, add.cell.id = sample_id)
  } else {
    stop("counts_path not found or unsupported: ", path)
  }
  seu
}

read_sc_from_dir <- function(dir,
                             min.cells = 3,
                             min.features = 200,
                             mito_pattern = "^MT-",
                             ribo_pattern = "^RP[SL]",
                             verbose = TRUE) {
  stopifnot(dir.exists(dir))

  suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
  })

  .msg <- function(...) if (isTRUE(verbose)) message(...)
  `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !is.na(a) && nzchar(a)) a else b
  .is_gz <- function(x) grepl("\\.gz$", x, ignore.case = TRUE)

  pick_rna <- function(mat, sample_id) {
    if (is.list(mat)) {
      message("Sample ", sample_id, " modalities: ", paste(names(mat), collapse = ", ")) # nolint
      mat <- mat[["Gene Expression"]] %||% mat[["RNA"]]
      if (is.null(mat)) stop("No 'Gene Expression' (or 'RNA') modality found in: ", sample_id) # nolint
    } else {
      mat
    }
  }

  make_seu <- function(counts, id) {
    counts <- pick_rna(counts, id)
    seu <- CreateSeuratObject(counts = counts,
                              project = id,
                              min.cells = min.cells,
                              min.features = min.features)
    seu$sample <- id
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = mito_pattern)
    seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = ribo_pattern)
    seu <- RenameCells(seu, add.cell.id = id)
    seu
  }

  files <- list.files(dir, recursive = FALSE)
 

  # -----------------------------------------
  # 1) Prefixed MTX triplets: *_matrix.mtx(.gz)
  # -----------------------------------------
  mtx_files <- files[grepl("_matrix\\.mtx(\\.gz)?$", files, ignore.case = TRUE)]
  sampleIDs  <- unique(sub("_matrix\\.mtx(\\.gz)?$", "", mtx_files, ignore.case = TRUE))
  sampleIDs <- sub("_.*$", "", sampleIDs) # keep only prefix before first _

  seu_list <- list()

  if (length(sampleIDs) > 0) {
    .msg("Detected MTX triplets: ", sampleIDs)
    for (gsm_id in sampleIDs) {
      feat <- files[grepl(paste0("^", gsm_id, ".*_(features|genes)\\.tsv(\\.gz)?$"),
                          files, ignore.case = TRUE)][1]
      bc   <- files[grepl(paste0("^", gsm_id, ".*_(barcode|barcodes)\\.tsv(\\.gz)?$"), # nolint
                          files, ignore.case = TRUE)][1]
      mtx  <- files[grepl(paste0("^", gsm_id, ".*_matrix\\.mtx(\\.gz)?$"),
                          files, ignore.case = TRUE)][1]

      if (any(is.na(c(feat, bc, mtx)))) {
        warning("Skipping prefix (missing files): ", gsm_id)
        next
      }

     
      tmp <- file.path(dir,gsm_id)
      dir.create(tmp, recursive = TRUE, showWarnings = FALSE)

      file.copy(file.path(dir,mtx),  file.path(tmp, if (.is_gz(mtx))  "matrix.mtx.gz"   else "matrix.mtx"),  overwrite = TRUE)
      file.copy(file.path(dir,feat), file.path(tmp, if (.is_gz(feat)) "features.tsv.gz" else "features.tsv"), overwrite = TRUE)
      file.copy(file.path(dir,bc),   file.path(tmp, if (.is_gz(bc))   "barcodes.tsv.gz" else "barcodes.tsv"), overwrite = TRUE)

      .msg("Reading (Read10X): ", gsm_id)
      mat <- Read10X(tmp)
      seu <- make_seu(mat, id = gsm_id)
      seu$GSM <- gsm_id
      

      # store by GSM ID; if GSM repeats, keep unique name
      key <- gsm_id
      if (!is.null(seu_list[[key]])) key <- make.unique(c(names(seu_list), key), sep = "_")[length(seu_list) + 1]
      seu_list[[key]] <- seu
    }
  }

  # --------------------------
  # 2) .h5 files (10x HDF5)
  # --------------------------
  h5_files <- files[grepl("\\.h5$", files, ignore.case = TRUE)]
  if (length(h5_files) > 0) {
    if (!requireNamespace("hdf5r", quietly = TRUE)) {
      stop("To read .h5, install hdf5r: install.packages('hdf5r')")
    }
    .msg("Detected .h5 files: ", length(h5_files))

    for (f in h5_files) {
      sid <- sub("\\.h5$", "", f, ignore.case = TRUE)
      gsm <- if (grepl("^GSM\\d+", sid)) sub("_.*$", "", sid) else sid

      # skip if already read same GSM from MTX triplets
      if (!is.null(seu_list[[gsm]])) next

      .msg("Reading (Read10X_h5): ", basename(f))
      mat <- Read10X_h5(f)
      seu <- make_seu(mat, id = sid)
      seu$GSM <- gsm

      key <- gsm
      if (!is.null(seu_list[[key]])) key <- make.unique(c(names(seu_list), key), sep = "_")[length(seu_list) + 1]
      seu_list[[key]] <- seu
    }
  }

  # -----------------------------------------
  # 3) Count files fallback: rds/csv/tsv/txt
  #    (genes x cells with rownames as genes)
  # -----------------------------------------
  # Ignore helper files like *_barcodes.tsv.gz, *_features.tsv.gz
  is_aux <- grepl("_(barcode|barcodes|features|genes)\\.tsv(\\.gz)?$", files, ignore.case = TRUE)

  count_files <- files[!is_aux & grepl("\\.(rds|csv|tsv|txt)(\\.gz)?$", files, ignore.case = TRUE)]
  if (length(count_files) > 0) {
    .msg("Detected count files: ", length(count_files))
    for (f in count_files) {
      sid <- sub("\\.(rds|csv|tsv|txt)(\\.gz)?$", "", f, ignore.case = TRUE)
      gsm <- if (grepl("^GSM\\d+", sid)) sub("_.*$", "", sid) else sid

      if (!is.null(seu_list[[gsm]])) next

      ext <- tolower(sub("\\.gz$", "", tools::file_ext(f), ignore.case = TRUE))

      if (ext == "rds") {
        obj <- readRDS(f)
        if (inherits(obj, "Seurat")) {
          seu_list[[gsm]] <- obj
          next
        }
        counts <- obj
      } else {
        sep <- if (ext == "csv") "," else "\t"
        con <- if (grepl("\\.gz$", f, ignore.case = TRUE)) gzfile(f, "rt") else f
        on.exit(if (inherits(con, "connection")) close(con), add = TRUE)
        df <- utils::read.table(con, sep = sep, header = TRUE, row.names = 1, check.names = FALSE)
        counts <- as.matrix(df)
      }

      if (!inherits(counts, "dgCMatrix")) counts <- Matrix(counts, sparse = TRUE)
      seu_list[[gsm]] <- make_seu(counts, id = sid)
      seu_list[[gsm]]$GSM <- gsm
    }
  }

  if (length(seu_list) == 0) {
    stop("No readable data found in directory: ", dir,
         "\nSupported: prefixed MTX triplets, .h5 files, count matrices (.rds/.csv/.tsv/.txt).")
  }

  seu_list
}


library(Seurat)


#' Load Single Cell Data from Directory
#' @param data_dir Path to the base directory
#' @param metadata_path Optional path to a CSV for metadata joining
load_sc_data <- function(data_dir, metadata_path = NULL) {
    
  # Helper function to process matrices into Seurat objects consistently
  process_matrix <- function(mat, id) {
    # Handle multi-modal Seurat/10X lists
    rna <- if (is.list(mat)) mat[["Gene Expression"]] %||% mat[["RNA"]] else mat
    if (is.null(rna)) stop("No RNA modality found for: ", id)
    
    so <- CreateSeuratObject(counts = rna, project = id, min.cells = 3, min.features = 200)
    so$sample <- id
    so[["orig.ident"]]<-id
    if (any(grepl("^ENSG", rownames(so)))) {
      so <- convert_ensembl_to_symbol(so)
    } else {
      message("Seurat objects have gene symbols.")
    }
    so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
    so[["percent.rb"]] <- PercentageFeatureSet(so, pattern = "^RP[SL]")
    return(RenameCells(so, add.cell.id = id))
  }
  
  # 1. Identify structure using absolute paths
  all_dirs <- list.dirs(data_dir, full.names = TRUE, recursive = TRUE)
  message("All listed sub directories:",basename(all_dirs))
  
  # Robust check for 10X directories (returns logical vector, not a list)
  is_10x_dir <- vapply(all_dirs, function(d) {
    any(grepl("\\.mtx\\.gz", list.files(d)))
  }, FUN.VALUE = logical(1))
  
  subdirs <- all_dirs[is_10x_dir]
  message("Found ", length(subdirs), " 10X directories.")
  h5_files <- list.files(data_dir, pattern = "\\.h5$", recursive = TRUE, full.names = TRUE)
  message("Found ", length(h5_files), " .h5 files.")
  csv_files <- list.files(data_dir,pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
  message("Found ", length(csv_files), " .csv files.")
  txt_files <- list.files(data_dir,pattern = "\\.txt$", recursive = TRUE, full.names = TRUE)
  message("Found ", length(txt_files), " .txt files.")
  rds_files <- list.files(data_dir,pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
  message("Found ", length(rds_files), " .rds files.")
  # 2. Logic Branching
  
  # CASE A: H5 files found
  if (length(h5_files) > 0) {
    message("Detected .h5 files. Processing...")
    samples <- lapply(h5_files, function(f) {
      id <- str_split(basename(f), "_")[[1]][1]
      mat <- Read10X_h5(f)
      process_matrix(mat, id)
    })
    names(samples) <- sapply(h5_files, function(f) str_split(basename(f), "_")[[1]][1])
    
  # CASE B: Exactly one 10X directory found (anywhere in the tree)
  } else if (length(subdirs) == 1) {
    message("Detected single 10X directory: ", subdirs[1])
    mat <- Read10X(subdirs[1])
    seu <- process_matrix(mat, "Combined")
    
    if (!is.null(metadata_path) && file.exists(metadata_path)) {
      message("Applying metadata from: ", metadata_path)
      meta_df <- read.csv(metadata_path)
      
      #new_meta <- seu@meta.data %>%
      #  rownames_to_column("Cell") %>%
      #  left_join(meta_df, by = c("orig.ident" = "Sample_title")) %>%
      #  mutate(barcode = sapply(str_split(Cell, "__"), function(x) x[length(x)])) %>%
      #  mutate(new_Cell = paste(Sample_geo_accession, barcode, sep = "__")) %>%
      #  column_to_rownames("Cell")
      
      #seu@meta.data <- new_meta
      seu <- attach_metadata(seu, meta_df, id_col = "Sample_geo_accession")
      message("Sample names:", unique(seu@meta.data[["orig.ident"]]))
      #seu <- RenameCells(seu, new.names = seu$new_Cell)
      samples <- SplitObject(seu, split.by = "Sample_geo_accession")
    } else {
      samples <- list(Combined = seu)
    }
    
  # CASE C: Multiple 10X directories found
  } else if (length(subdirs) > 1) {
    message("Detected ", length(subdirs), " directories. Processing...")
    samples <- lapply(subdirs, function(d) {
      # tryCatch wraps the risky code
      tryCatch({
        id <- basename(d)
        mat <- Read10X(d)
        process_matrix(mat, id) # Assuming this returns a Seurat/SingleCell Object
        
      }, error = function(e) {
        # This runs ONLY if an error occurs in the block above
        message("Error in directory: ", d)
        message("Specific Error: ", e$message)
        return(NULL) # Skip broken directories
      })
    })
    names(samples) <- sapply(subdirs, basename)
    
  } else if(length(csv_files) > 1 || length(txt_files) > 1){
    message("Detected .csv files. Processing...")
    csv_txt_files <- c(csv_files, txt_files)
    samples <- lapply(csv_txt_files, function(f) {
      id <- str_split(basename(f), "_")[[1]][1]
      ext <- file_ext(f)
      if (ext == "csv") { 
        mat <- read.csv(f, header= TRUE, row.names=1, check.names = FALSE)
      } else if (ext == "txt") {
        mat <- read.table(f, header = TRUE, row.names=1, sep = "\t", check.names = FALSE)
      } else {
        warning("Unknown file extension")
      }
      if (any(startsWith(names(mat), "X"))) {
          mat <- mat %>% rename_with(~ str_remove(., paste0("^", "X")))
          print("Prefix removed")
      } else {
          print("No prefix found")
      }
      process_matrix(mat, id)
    })
    names(samples) <- sapply(csv_files, function(f) str_split(basename(f), "_")[[1]][1])
  
  }else if (length(rds_files) > 0) {
    message("Detected .rds files. Processing...")
    samples <- lapply(rds_files, function(f) {
      tryCatch({
        message("Reading: ", f)
    
        # 1. Extract ID
        id <- str_split(basename(f), "_")[[1]][1]
    
        # 2. Load and Extract Matrix
        mt <- readRDS(f)
        counts_mtx <- mt$umicount$exon$all # Specific to your data structure
    
        # 3. Create Object
        so <- CreateSeuratObject(counts = counts_mtx, project = id, min.cells = 3, min.features = 200)
        # 4 convert ensemble to symbol
        if (any(grepl("^ENSG", rownames(so)))) {
          so <- convert_ensembl_to_symbol(so)
        } else {
          message("Seurat objects have gene symbols.")
        }
        # 5. Rename Cells (Using Seurat v5 dot notation)
        clean_barcodes <- gsub("^.*__", "", colnames(so))
        so <- RenameCells(so, new.names = paste0(id, "_", clean_barcodes))

        # 6. Metadata & QC
        so@meta.data[["orig.ident"]] <- id 
        so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
        so[["percent.rb"]] <- PercentageFeatureSet(so, pattern = "^RP[SL]")

        # 7. CRITICAL: Return the object!
        return(so)

      }, error = function(e) {
        message("Error in file ", f, ": ", e)
        return(NULL) # Skip broken files
      })
    })
    names(samples) <- sapply(rds_files, function(f) str_split(basename(f), "_")[[1]][1])
  }else {
    # Debug: Print the file tree if everything fails
    message("Current search path: ", data_dir)
    message("Files found: ", paste(list.files(data_dir, recursive = TRUE), collapse=", "))
    stop("No valid 10X directories (matrix.mtx.gz) or .h5 files found.")
  }
  
  return(samples)
}


# read objects with eaxtention like .rds, sce or .h5ad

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
    } else if (return_type == "seurat") {
      assays_available <- assayNames(sce)
      message("Available assays: ", paste(assays_available, collapse = ", "))
      seu <- as.Seurat(sce, counts = "X", data = "logcounts")
      # Ensure logcounts exists
      #if (!"logcounts" %in% assayNames(sce)) {
  
      #  message("Creating logcounts from X assay...")
  
        # Check if X looks like counts
      #  vals <- assay(sce, "X")[1:1000]
  
      #  if (max(vals) > 50) {
      #    message("Detected raw counts → normalizing...")
      #    sce <- scuttle::logNormCounts(sce)
      #  } else {
      #    message("Detected normalized data → assigning directly...")
      #    logcounts(sce) <- assay(sce, "X")
      #  }
      #}

      # ✅ Ensure RNA assay exists
      seu <- RenameAssays(seu, originalexp = "RNA")

      # ✅ Set default assay
      DefaultAssay(seu) <- "RNA"

      #message("Final assays: ", paste(as.character(names(seu@assays)), collapse = ", "))
      #message("Default assay: ", as.character(DefaultAssay(seu)))

      return(seu)

    } else if (return_type == "h5ad") {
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
