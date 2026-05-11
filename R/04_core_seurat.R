
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
})
save_elbow_plot <- function(seu, out_file) {
  p <- Seurat::ElbowPlot(seu, ndims = 100)
  ggplot2::ggsave(out_file, plot = p, width = 6, height = 4, units = "in", dpi = 300)
  out_file
}

# Cumulative elbow plot
ElbowPlotStdev_CumVarLabels <- function(so,
                                        reduction = "pca",
                                        ndims = 100,
                                        label_pcs = c(5,25, 50, 75, 100),
                                        digits = 1,
                                        title = "Elbow plot with cumulative variance ",
                                        repel = TRUE) {
  stopifnot(inherits(so, "Seurat"))
  if (!reduction %in% names(so@reductions)) stop("Reduction not found: ", reduction)
  
  stdev <- tryCatch(Seurat::Stdev(so, reduction = reduction),
                    error = function(e) so[[reduction]]@stdev)
  
  ndims <- min(ndims, length(stdev))
  stdev <- stdev[1:ndims]
  
  var_pc   <- stdev^2
  cum_pct  <- 100 * cumsum(var_pc) / sum(so[[reduction]]@stdev^2)
  
  df <- data.frame(
    PC = 1:ndims,
    Stdev = stdev,
    CumPercent = cum_pct
  )
  
  lab_df <- df[df$PC %in% label_pcs, , drop = FALSE]
  lab_df$label <- paste0("PC", lab_df$PC, "(", round(lab_df$CumPercent, digits), "%",")")
  
  p <- ggplot(df, aes(PC, Stdev)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    geom_point(data = lab_df, size = 2.4) +
    labs(x = "PC", y = "Standard deviation", title = title) +
    theme_classic()
  
  if (repel && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_df, aes(label = label),
      size = 3, max.overlaps = Inf
    )
  } else {
    p <- p + geom_text(data = lab_df, aes(label = label), vjust = -0.8, size = 3)
  }
  
  return(p)
}
# Standard seurat process
run_standard_seurat <- function(seu, processing, out_dir) {
  
  # 1. Normalization
  mode <- processing$normalize$mode %||% "lognorm"

  if (mode == "sct") {
    # Ensure sct_normalize is defined in your environment
    seu <- sct_normalize(
      seu,
      method = processing$normalize$method %||% "glmGamPoi",
      vars_to_regress = processing$normalize$vars_to_regress %||% c("percent.mt")
    )
  } else if (mode == "lognorm") {
    cat("\nUsing LogNormalize normalization...\n")
    seu <- Seurat::NormalizeData(seu, normalization.method = "LogNormalize")
    nfeatures <- processing$normalize$nfeatures %||% 2500
    seu <- Seurat::FindVariableFeatures(seu, selection.method = "vst", nfeatures = nfeatures)
    
    # It is safer to regress MT here if not using SCT
    vars_regress <- processing$normalize$vars_to_regress %||% NULL
    seu <- Seurat::ScaleData(seu, vars.to.regress = vars_regress, verbose = TRUE)
  } else {
    stop("Unsupported normalization method: ", mode)
  }

  # 2. PCA
  # Fixed: Use the same variable name throughout
  npcs_to_calc <- processing$pca$npcs %||% 100
  seu <- Seurat::RunPCA(seu, npcs = npcs_to_calc, verbose = TRUE)

  # Save Elbow plot
  save_elbow_plot(seu, out_file = file.path(out_dir, "pca_elbow_plot.png"))
  elbV <- ElbowPlotStdev_CumVarLabels(seu, ndims = 100, label_pcs = c(5,25, 50, 75, 100))
  ggsave(file.path(out_dir, "ElbowPlot_PC_percentVarience.png"),
         plot = elbV, width = 6, height = 4, units = "in", dpi = 300 )

  # 3. Clustering Logic
  # FIX: Ensure dims_use is a numeric vector (e.g., 1:30)
  max_dims <- as.numeric(processing$cluster$dims_use) %||% 50
  actual_dims <- 1:max_dims
  
  resolution <- processing$cluster$resolution %||% 0.5

  # Safety Check: Ensure dims do not exceed available PCA components
  available_pca <- ncol(Seurat::Embeddings(seu, "pca"))
  if (max(actual_dims) > available_pca) {
      warning("Requested dims > available PCA components. Cap at ", available_pca)
      actual_dims <- 1:available_pca
  }

  # FIX: Use 'actual_dims' and consistent reduction naming
  seu <- Seurat::FindNeighbors(seu, reduction = "pca", dims = actual_dims, graph.name = "pca_nn")

  seu <- Seurat::FindClusters(seu, graph.name = "pca_nn", resolution = resolution)

  # 4. UMAP
  seu <- Seurat::RunUMAP(seu, dims = actual_dims, reduction = "pca", verbose = TRUE)

  return(seu)
}

# ---------- Harmony ----------
run_harmony_workflow <- function(seu, batch_var = "orig.ident", processing) {
  dims_use <- as.numeric(processing$cluster$dims_use) %||% 50
  dims_use <- 1:dims_use
  resolution <- processing$cluster$resolution %||% 0.5
  seu <- harmony::RunHarmony(seu, group.by.vars = batch_var, dims.use = dims_use, plot_convergence = FALSE)
  seu <- Seurat::RunUMAP(seu, reduction = "harmony", dims = dims_use,
                         reduction.name = "umap_harmony", reduction.key = "hUMAP_")
  seu <- Seurat::FindNeighbors(seu, reduction = "harmony", dims = dims_use, graph.name = "harmony_nn")
  seu <- Seurat::FindClusters(seu, graph.name = "harmony_nn", resolution = resolution, cluster.name = "Harmony_clusters")
  seu$harmony_clusters <- Seurat::Idents(seu)
  seu
}

# ---------- fastMNN ----------
get_layer <- function(seu, assay = "RNA", layer = "data") {
  # Seurat v5: GetAssayData(layer=)
  if ("GetAssayData" %in% getNamespaceExports("Seurat")) {
    # Try layer first; if errors, fall back to slot
    out <- tryCatch(
      Seurat::GetAssayData(seu, assay = assay, layer = layer),
      error = function(e) NULL
    )
    if (!is.null(out)) return(out)
    # Seurat v4
    out2 <- Seurat::GetAssayData(seu, assay = assay, slot = layer)
    return(out2)
  }
  stop("GetAssayData not available?")
}

run_fastmnn_workflow <- function(seu, batch_var = "orig.ident", processing) {
  suppressPackageStartupMessages({
    library(batchelor)
    library(SingleCellExperiment)
  })

  dims_use <- as.numeric(processing$cluster$dims_use) %||% 50

  resolution <- processing$cluster$resolution %||% 0.5

  mat <- get_layer(seu, assay = "RNA", layer = "data")
  batch <- seu[[batch_var, drop = TRUE]]
  if (is.null(batch)) stop("batch_var not found: ", batch_var)

  mnn.out <- batchelor::fastMNN(mat, batch = batch, d = dims_use)

  mnn_pcs <- SingleCellExperiment::reducedDim(mnn.out, "corrected")
  rownames(mnn_pcs) <- colnames(seu)
  colnames(mnn_pcs) <- paste0("MNN_", seq_len(ncol(mnn_pcs)))

  seu[["mnn"]] <- Seurat::CreateDimReducObject(
    embeddings = mnn_pcs,
    key = "MNN_",
    assay = "RNA"
  )
  dims_use <- 1:dims_use
  seu <- Seurat::FindNeighbors(seu, reduction = "mnn", dims = dims_use, graph.name = "mnn_nn")
  seu <- Seurat::FindClusters(seu, graph.name = "mnn_nn", resolution = resolution, cluster.name = "fastMNN_clusters")
  seu$mnn_clusters <- Seurat::Idents(seu)

  seu <- Seurat::RunUMAP(seu, reduction = "mnn", dims = dims_use,
                         reduction.name = "umap_mnn", reduction.key = "mnnUMAP_")
  seu
}

# intigration
integrate_optional <- function(seu, method = c("none","harmony"), batch_var = "batch", npcs = 50) {
  method <- match.arg(method)

  seu <- RunPCA(seu, npcs = npcs, verbose = FALSE)

  if (method == "harmony") {
    if (!requireNamespace("harmony", quietly = TRUE)) {
      stop("integration method 'harmony' requested but harmony package not installed.")
    }
    seu <- harmony::RunHarmony(seu, group.by.vars = batch_var, reduction = "pca", dims.use = 1:npcs)
    seu[["integrated_reduction"]] <- "harmony"
  } else {
    seu[["integrated_reduction"]] <- "pca"
  }
  seu
}
