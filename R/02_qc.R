
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(tidyverse)
})

qc_filter_seurat <- function(seu,
                             mode = c("quantile","manual"),
                             mito_prefix = "MT-",
                             ribo_regex = "^RPL|^RPS",
                             quantiles = NULL,
                             manual = NULL,
                             min_cells_per_gene = 3,
                             min_features_per_cell = 200,
                             doublets = list(enabled = FALSE),
                             outdir = "output") {

  mode <- match.arg(mode)

  # QC metrics
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = paste0("^", mito_prefix))
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = ribo_regex)

  # basic filters
  seu <- subset(seu, subset = nFeature_RNA >= min_features_per_cell)

  # gene filter: keep genes expressed in >= min_cells_per_gene cells
  counts <- GetAssayData(seu, layer = "counts")
  keep_genes <- Matrix::rowSums(counts > 0) >= min_cells_per_gene
  seu <- seu[keep_genes, ]

  # thresholds
  if (mode == "quantile") {
    stopifnot(!is.null(quantiles))
    md <- seu@meta.data

    qcut <- function(v, q) as.numeric(stats::quantile(v, probs = q, na.rm = TRUE))
    nCount_rng   <- qcut(md$nCount_RNA,   quantiles$nCount_RNA)
    nFeature_rng <- qcut(md$nFeature_RNA, quantiles$nFeature_RNA)
    mt_rng       <- qcut(md$percent.mt,   quantiles$percent.mt)
    rb_rng       <- qcut(md$percent.rb, quantiles$percent.rb)

    keep <- (md$nCount_RNA   >= nCount_rng[1]   & md$nCount_RNA   <= nCount_rng[2]) &
            (md$nFeature_RNA >= nFeature_rng[1] & md$nFeature_RNA <= nFeature_rng[2]) &
            (md$percent.mt   >= mt_rng[1]       & md$percent.mt   <= mt_rng[2]) &
            (md$percent.rb   >= rb_rng[1]       & md$percent.rb   <= rb_rng[2])

    seu <- subset(seu, cells = rownames(md)[keep])

  } else {
    stopifnot(!is.null(manual))
    rng <- function(x) c(as.numeric(x[1]), as.numeric(x[2]))
    nf <- rng(manual$nFeature_RNA)
    nc <- rng(manual$nCount_RNA)
    mt <- rng(manual$percent.mt)

    seu <- subset(
      seu,
      subset =
        nFeature_RNA >= nf[1] & nFeature_RNA <= nf[2] &
        nCount_RNA   >= nc[1] & nCount_RNA   <= nc[2] &
        percent.mt   >= mt[1] & percent.mt   <= mt[2]
    )
  }

  # QC plot per sample
  safe_mkdir(file.path(outdir, "qc"))
  sid <- unique(seu$sample_id)[1] %||% "sample"
  pdf(file.path(outdir, "qc", paste0(sid, "_QC_violin.pdf")), width = 10, height = 4)
  print(VlnPlot(seu, features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.ribo"), ncol = 2, pt.size = 0))
  dev.off()

  # Optional doublet detection (stable): scDblFinder
  if (isTRUE(doublets$enabled) && is_installed("scDblFinder") && is_installed("SingleCellExperiment")) {
    suppressPackageStartupMessages({
      library(SingleCellExperiment)
      library(scDblFinder)
    })
    cat("Doublets: running scDblFinder for", sid, "\n")

    sce <- as.SingleCellExperiment(seu)
    sce <- scDblFinder(sce)

    seu$doublet_score <- colData(sce)$scDblFinder.score
    seu$doublet_call  <- colData(sce)$scDblFinder.class

    dbl_rate <- mean(seu$doublet_call == "doublet", na.rm = TRUE)
    max_rate <- doublets$max_doublet_rate %||% 0.15
    if (!is.na(dbl_rate) && dbl_rate <= max_rate) {
      seu <- subset(seu, subset = doublet_call != "doublet")
    } else {
      cat("WARNING: doublet_rate =", dbl_rate, "exceeds cap", max_rate, "-> not removing\n")
    }
  } else if (isTRUE(doublets$enabled)) {
    cat("Doublets enabled but scDblFinder not installed; skipping.\n")
  }

  seu
}


# ---------- Filtering scRNA ----------
filter_one_sample <- function(seu, qc) {
  dim_before <- dim(seu)

  # QC metrics
  #seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = paste0("^", qc$mito_prefix))
  #seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = qc$ribo_regex)

  # Mahalanobis on nCount_RNA (keep consistent with your script)
  x <- as.matrix(seu@meta.data[, c("nCount_RNA"), drop = FALSE])
  mdist <- stats::mahalanobis(
    x,
    center = colMeans(x, na.rm = TRUE),
    cov = stats::cov(x, use = "complete.obs")
  )
  cutoff <- stats::quantile(mdist, qc$md_quantile %||% 0.95, na.rm = TRUE)

  seu$mdist <- mdist


  mt <- seu@meta.data[["percent.mt"]]
  rb <- seu@meta.data[["percent.rb"]]

  rb_cut <- stats::median(rb, na.rm = TRUE) + (qc$rb_mad_k %||% 3) * stats::mad(rb, na.rm = TRUE)

  keep_cells <- colnames(seu)[mdist <= cutoff[[1]]]

  seu_f <- subset(
    seu,
    subset =
      nFeature_RNA > (qc$min_features %||% 200) &
      nFeature_RNA < (qc$max_features %||% 7000) &
      percent.mt < (qc$max_percent_mt %||% 15) &
      percent.rb < rb_cut,
    cells = keep_cells
  )

  dim_after <- dim(seu_f)

  list(
    seu_f = seu_f,
    summary = data.frame(
      Samples =unique(seu@meta.data$orig.ident),
      Genes_Before = dim_before[1],
      Genes_After  = dim_after[1],
      Cells_Before = dim_before[2],
      Cells_After  = dim_after[2],
      stringsAsFactors = FALSE
    )
  )
}

filter_samples_qc <- function(samples_list, qc) {
  res <- lapply(samples_list, filter_one_sample, qc = qc)
  samples_filt <- lapply(res, `[[`, "seu_f")
  qc_summary <- do.call(rbind, lapply(res, `[[`, "summary"))
  list(samples_filt = samples_filt, qc_summary = qc_summary)
}


# ---------- Filtering snRNA ----------
filter_snRNA_one_sample <- function(seu, qc) {
  dim_before <- dim(seu)

  # QC metrics
  #seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = paste0("^", qc$mito_prefix))
  #seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = qc$ribo_regex)

  # Mahalanobis on nCount_RNA (keep consistent with your script)
  x <- as.matrix(seu@meta.data[, c("nCount_RNA"), drop = FALSE])
  mdist <- stats::mahalanobis(
    x,
    center = colMeans(x, na.rm = TRUE),
    cov = stats::cov(x, use = "complete.obs")
  )
  # Use 0.95 if md_quantile is missing
  cutoff <- stats::quantile(mdist, qc$md_quantile %||% 0.95, na.rm = TRUE)

  seu$mdist <- mdist


  mt <- seu@meta.data[["percent.mt"]]
  rb <- seu@meta.data[["percent.rb"]]

  # MT Cutoff: Median + (k * MAD)
  mt_calc <- stats::median(mt, na.rm = TRUE) + (qc$mt_mad_k %||% 3) * stats::mad(mt, na.rm = TRUE)
  # Apply your conditional logic
  if (mt_calc == 0) {
    mt_cut <- 2
  } else {
    mt_cut <- mt_calc
  }
  message("Mitochondrial cut off:",mt_cut)
  # RB Cutoff: Median + (k * MAD)
  rb_calc <- stats::median(rb, na.rm = TRUE) + (qc$rb_mad_k %||% 3) * stats::mad(rb, na.rm = TRUE)
  if (rb_calc == 0) {
    rb_cut <- 5
  } else {
    rb_cut <- rb_calc
  }
  message("Ribosomal cut off:",rb_cut)
    
  keep_cells <- colnames(seu)[mdist <= cutoff[[1]]]

  seu_f <- subset(
    seu,
    subset =
      nFeature_RNA >= (qc$min_features %||% 200) &
      nFeature_RNA <= (qc$max_features %||% 7000) &
      percent.mt <= mt_cut &
      percent.rb <= rb_cut,
    cells = keep_cells
  )

  dim_after <- dim(seu_f)

  list(
    seu_f = seu_f,
    summary = data.frame(
      Samples = unique(seu@meta.data$orig.ident),
      Genes_Before = dim_before[1],
      Cells_Before = dim_before[2],
      Genes_After  = dim_after[1],
      Cells_After  = dim_after[2],
      stringsAsFactors = FALSE
    )
  )
}

filter_snRNA_samples_qc <- function(samples_list, qc) {
  res <- lapply(samples_list, filter_snRNA_one_sample, qc = qc)
  samples_filt <- lapply(res, `[[`, "seu_f")
  qc_summary <- do.call(rbind, lapply(res, `[[`, "summary"))
  list(samples_filt = samples_filt, qc_summary = qc_summary)
}

write_qc_summary <- function(qc_summary, meta_df, out_file) {
  # join on Samples if possible
  if ("Sample_geo_accession" %in% colnames(meta_df)) {
    qc_summary <- dplyr::left_join(qc_summary, meta_df, by = c("Samples" = "Sample_geo_accession"))
  }
  utils::write.csv(qc_summary, out_file, row.names = FALSE)
  out_file
}

save_cells_before_after_barplot <- function(qc_summary, out_file) {
  df <- qc_summary %>%
    dplyr::select(Samples, Cells_Before, Cells_After) %>%
    tidyr::pivot_longer(cols = c(Cells_Before, Cells_After), names_to = "Stage", values_to = "Cells") %>%
    dplyr::mutate(
      Stage = dplyr::recode(Stage, Cells_Before = "Before QC", Cells_After = "After QC"),
      Stage = factor(Stage, levels = c("Before QC", "After QC"))
    )

  ord <- qc_summary %>% dplyr::arrange(Cells_Before) %>% dplyr::pull(Samples)
  df$Samples <- factor(df$Samples, levels = ord)

  p <- ggplot2::ggplot(df, ggplot2::aes(Samples, Cells, fill = Stage)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.8), width = 0.72) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Number of cells", fill = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "bottom")

  ggplot2::ggsave(out_file, plot = p, width = 6, height = 6, units = "in", dpi = 300)
  out_file
}

# ---------- Protein coding ----------
read_protein_coding <- function(csv_path) {
  if (!file.exists(csv_path)) stop("protein_coding_csv not found: ", csv_path)
  df <- read.csv(csv_path, header = TRUE, stringsAsFactors = FALSE)
  if (!"GeneSymbol" %in% colnames(df)) stop("protein_coding_csv must contain a 'GeneSymbol' column")
  unique(df$GeneSymbol)
}

subset_protein_coding <- function(seu, genes) {
  Seurat::subset(seu, features = genes)
}

# ---------- Metadata ----------
read_series_metadata <- function(csv_path, meta_cols) {
  if (!file.exists(csv_path)) stop("series_matrix_csv not found: ", csv_path)
  md <- read.csv(csv_path, header = TRUE, stringsAsFactors = FALSE)
  # Keep only required columns if present
  keep <- unique(unlist(meta_cols))
  keep <- keep[keep %in% colnames(md)]
  md <- md[, keep, drop = FALSE]
  md
}

attach_metadata <- function(seu, meta_df, id_col = "Sample_geo_accession") {
  # Join by orig.ident to the series-matrix sample accession
  stopifnot(id_col %in% colnames(meta_df))
  meta_df[["Sample_geo_accession_copy"]] <- meta_df[[id_col]]
  md <- seu@meta.data %>%
    tibble::rownames_to_column("Cell") %>%
    dplyr::left_join(meta_df, by = setNames("Sample_geo_accession_copy" , "orig.ident")) %>%
    tibble::column_to_rownames("Cell")

  # Safety: ensure Sample_Condition exists if provided
  seu@meta.data <- md
  seu
}

safe_joinlayers <- function(seu, assay = "RNA") {
  # Seurat v5 has JoinLayers(). For v4, this is a no-op.
  if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
    seu[[assay]] <- Seurat::JoinLayers(seu[[assay]])
  }
  seu
}

merge_seurat_list <- function(samples_list) {
  if (length(samples_list) == 0) stop("samples_list is empty")
  seu <- Reduce(function(x, y) merge(x, y), samples_list)
  seu <- safe_joinlayers(seu, assay = "RNA")
  seu
}

`%||%` <- function(a, b) if (!is.null(a)) a else b
