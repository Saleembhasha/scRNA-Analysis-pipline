
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(ggExtra)
  library(RColorBrewer)
})

#' Get a unique color palette for a single Seurat metadata column
#' @param seu A Seurat object
#' @param column The name of the metadata column (e.g., "sample", "seurat_clusters")
#' @param palette_type Optional: "polychrome", "glasbey", or "set1"
#' @return A named vector of colors
get_single_palette <- function(seu, column, palette_type = NULL) {
  
  if (!column %in% colnames(seu[[]])) stop("Column not found in Seurat object.")
  
  # Get unique levels
  levs <- levels(as.factor(seu[[column, drop = TRUE]]))
  n <- length(levs)
  # 1. Default Palette Selection Logic
  #if (is.null(palette_type)) {
  #  if (n < 20) {
  #    palette_type <- "glasbey"
  #  }else if (n < 26) {
  #    palette_type <- "alphabet"
  #  } else if (n < 32) {
  #    palette_type <- "polychrome"
  #  }
  #}
  
  # Generate colors
  #cols <- Seurat::DiscretePalette(n = n, palette = palette_type)
  if (n <= 26) {
    # Use Seurat's built-in alphabet for small sets
    cols <- Seurat::DiscretePalette(n = n, palette = "alphabet")
  } else {
    # Use the interpolation method for large sets (n > 26)
    base_cols <- c(brewer.pal(8, "Dark2"), brewer.pal(12, "Paired"), brewer.pal(12, "Set3"))
    cols <- grDevices::colorRampPalette(base_cols)(n)
  }
  
  # Name them for consistency
  #names(cols) <- levs
  return(cols)
}

save_qc_scatter <- function(seu, group_col, out_file) {
  md <- seu@meta.data
  if (!group_col %in% colnames(md)) stop("group_col not found in meta.data: ", group_col)

  df <- md %>%
    dplyr::select(nCount_RNA, nFeature_RNA, !!rlang::sym(group_col)) %>%
    dplyr::mutate(across(c(nCount_RNA, nFeature_RNA), ~log1p(.x), .names = "{.col}_log1p"))

  p <- ggplot2::ggplot(df, ggplot2::aes(
    x = nCount_RNA_log1p,
    y = nFeature_RNA_log1p,
    color = .data[[group_col]]
  )) +
    ggplot2::geom_point(alpha = 0.5, size = 1.0) +
    ggplot2::labs(
      title = "QC Scatter Plot",
      x = "log1p Total Counts",
      y = "log1p Number of Genes",
      color = "Condition"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   plot.title = ggplot2::element_text(hjust = 0.5))

  p2 <- ggExtra::ggMarginal(p, type = "histogram", bins = 40, groupColour = TRUE, groupFill = TRUE)
  ggplot2::ggsave(out_file, plot = p2, width = 8, height = 5, units = "in", dpi = 300)
  out_file
}

save_violin_qc <- function(seu, out_file) {
  p <- Seurat::VlnPlot(seu, features = c("nCount_RNA","nFeature_RNA","percent.mt","percent.rb"),
                       pt.size = 0.1, ncol = 4) &
    Seurat::NoLegend() &
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
                   axis.title.x = ggplot2::element_blank())

  ggplot2::ggsave(out_file, plot = p, width = 8, height = 5, units = "in", dpi = 300)
  out_file
}

save_feature_relations <- function(seu, out_file) {
  p1 <- Seurat::FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + ggplot2::theme_minimal()
  p2 <- Seurat::FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt") + ggplot2::theme_minimal()
  p3 <- Seurat::FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.rb") + ggplot2::theme_minimal()
  p <- (p1 + p2 + p3) + patchwork::plot_layout(guides = "collect")
  ggplot2::ggsave(out_file, plot = p, width = 10, height = 4, units = "in", dpi = 300)
  out_file
}

save_dimplots_bundle <- function(seu, reductions, group_bys, out_file) {
  plots <- list()
  for (red in reductions) {
    for (nm in names(group_bys)) {
      gb <- group_bys[[nm]]
      p <- Seurat::DimPlot(seu, reduction = red, group.by = gb) +
        ggplot2::ggtitle(paste0(red, " - ", nm)) +
        ggplot2::theme_minimal(base_size = 12)
      plots[[paste0(red, "__", nm)]] <- p
    }
  }
  saveRDS(plots, out_file)
  out_file
}

plot_reduction_dimplots <- function(
  seu,
  out_dir,
  prefix,
  reductions = c("pca", "umap", "harmony", "mnn"),   # "mnn" is common for RunFastMNN (SeuratWrappers)
  group_bys = c(sample = "sample",
                condition = "Sample_Condition",
                cluster = "seurat_clusters"),
                # Added a named list for palettes
  cols_list = list(
    sample = "Set1",          # Brewert palette name
    condition = "Paired",      # Brewer palette name
    cluster = NULL             # NULL uses Seurat default or custom vector
  ),
  dims = c(1, 2),
  width = 6, height = 4, units = "in", dpi = 300,
  ext = "png",
  make_subfolders = TRUE,
  title_fun = function(reduction, group_name) paste0(toupper(reduction), " \u2013 ", group_name),
  filename_fun = function(prefix, reduction, group_key, ext) {
    sprintf("%s_%s_%s.%s", prefix, reduction, group_key, ext)
  },
  verbose = TRUE,
  ...
) {
  if (!requireNamespace("Seurat", quietly = TRUE))  stop("Seurat is required.")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  available_red <- Seurat::Reductions(seu)
  plots <- list()

  for (red in reductions) {
    if (!red %in% available_red) {
      warning(sprintf("Skipping reduction '%s': not found in Seurat object. Available: %s",
                      red, paste(available_red, collapse = ", ")))
      next
    }

    red_dir <- if (make_subfolders) file.path(out_dir, red) else out_dir
    if (!dir.exists(red_dir)) dir.create(red_dir, recursive = TRUE)

    plots[[red]] <- list()

    for (gk in names(group_bys)) {
      gb <- group_bys[[gk]]

      if (!gb %in% colnames(seu[[]])) {
        warning(sprintf("Skipping group '%s' for '%s': meta.data column '%s' not found.",
                        gk, red, gb))
        next
      }
      # Select color for this specific group key
      current_cols <- if (gk %in% names(cols_list)) cols_list[[gk]] else NULL

      p <- Seurat::DimPlot(
        object   = seu,
        reduction = red,
        group.by  = gb,
        dims      = dims,
        cols      = current_cols,
        raster    = TRUE,
        ...
      ) + ggplot2::ggtitle(title_fun(red, gk))

      fname <- file.path(red_dir, filename_fun(prefix, red, gk, ext))
      ggplot2::ggsave(filename = fname, plot = p, width = width, height = height, units = units, dpi = dpi)

      if (verbose) message("Saved: ", fname)
      plots[[red]][[gk]] <- p
    }
  }

  invisible(plots)
}


save_batch_mixing_barplot <- function(mix_before, mix_harmony, mix_mnn, out_file) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  df <- dplyr::bind_rows(
    dplyr::mutate(mix_before, Status = "Before (PCA)"),
    dplyr::mutate(mix_harmony, Status = "Harmony"),
    dplyr::mutate(mix_mnn, Status = "fastMNN")
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = batch, y = frac_same_batch, fill = Status)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    ggplot2::labs(
      title = "Batch mixing comparison (kNN same-batch fraction)",
      x = "Batch / sample",
      y = "Mean same-batch fraction (higher = stronger batch effect)"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   legend.title = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(hjust = 0.5))

  ggplot2::ggsave(out_file, plot = p, width = 9, height = 6, units = "in", dpi = 300)
  out_file
}

plot_seurat_composition <- function(seurat_obj,
                                    x_col,                 # e.g., "sample" / "Condition" / "seurat_clusters"
                                    fill_col,              # e.g., "celltype" / "major_cell_type_2"
                                    facet_col = NULL,      # optional, e.g., "Condition"
                                    value = c("percent", "fraction", "count"),
                                    normalize = c("within_x", "within_facet_x", "none"),
                                    annotate_col = NULL,   # optional top bar mapping for x_col (e.g., condition per sample)
                                    fill_colors = NULL,
                                    annotate_colors = NULL,
                                    x_order = NULL,
                                    fill_order = NULL,
                                    legend_position = "right",
                                    rotate_x = TRUE,
                                    return_data = FALSE) {

  value     <- match.arg(value)
  normalize <- match.arg(normalize)

  meta <- seurat_obj@meta.data

  # ---- checks ----
  for (nm in c(x_col, fill_col, facet_col, annotate_col)) {
    if (!is.null(nm) && !nm %in% colnames(meta)) stop("Column not found in meta.data: ", nm)
  }

  # ---- build count table ----
  grp_cols <- c(x_col, fill_col)
  if (!is.null(facet_col)) grp_cols <- c(facet_col, grp_cols)

  df <- meta |>
    dplyr::as_tibble() |>
    dplyr::count(dplyr::across(dplyr::all_of(grp_cols)), name = "count")

  # ---- ordering ----
  if (is.null(x_order)) {
    # preserve first-seen order (more natural for samples)
    x_order <- unique(meta[[x_col]])
  }
  if (is.null(fill_order)) {
    fill_order <- sort(unique(meta[[fill_col]]))
  }

  df[[x_col]]    <- factor(df[[x_col]], levels = x_order)
  df[[fill_col]] <- factor(df[[fill_col]], levels = fill_order)

  # ---- normalization + y ----
  if (value %in% c("fraction", "percent")) {

    if (normalize == "within_x") {
      # denom = sum within each x (and within facet if facet exists)
      denom_groups <- c(x_col)
      if (!is.null(facet_col)) denom_groups <- c(facet_col, denom_groups)

      df <- df |>
        dplyr::group_by(dplyr::across(dplyr::all_of(denom_groups))) |>
        dplyr::mutate(.denom = sum(count), fraction = count / .denom) |>
        dplyr::ungroup()

    } else if (normalize == "within_facet_x") {
      # denom = sum within each facet ONLY (ignores x); useful sometimes for "share of all cells in condition"
      if (is.null(facet_col)) stop("normalize='within_facet_x' requires facet_col")

      df <- df |>
        dplyr::group_by(dplyr::across(dplyr::all_of(facet_col))) |>
        dplyr::mutate(.denom = sum(count), fraction = count / .denom) |>
        dplyr::ungroup()

    } else {
      # none: treat fraction as global fraction
      df <- df |>
        dplyr::mutate(.denom = sum(count), fraction = count / .denom)
    }

    df$y <- if (value == "percent") df$fraction * 100 else df$fraction
    ylab <- if (value == "percent") "Percent of cells" else "Fraction of cells"

  } else {
    df$y <- df$count
    ylab <- "Number of cells"
  }

  # ---- fill colors ----
  fill_lvls <- levels(df[[fill_col]])
  if (is.null(fill_colors)) {
    fill_colors <- scales::hue_pal()(length(fill_lvls))
    names(fill_colors) <- fill_lvls
  } else {
    if (is.null(names(fill_colors))) {
      if (length(fill_colors) < length(fill_lvls)) stop("fill_colors has fewer colors than fill levels.")
      names(fill_colors) <- fill_lvls
      fill_colors <- fill_colors[seq_along(fill_lvls)]
    }
  }

  # ---- main plot ----
  p_main <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x_col]], y = y, fill = .data[[fill_col]])) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::scale_fill_manual(values = fill_colors, drop = FALSE) +
    ggmin::theme_min() +
    ggplot2::labs(x = x_col, y = ylab, fill = fill_col) +
    ggplot2::theme(legend.position = legend_position)

  if (rotate_x) {
    p_main <- p_main + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }

  if (!is.null(facet_col)) {
    p_main <- p_main + ggplot2::facet_wrap(stats::as.formula(paste0("~", facet_col)))
  }

  # ---- optional top annotation (for x_col) ----
  if (!is.null(annotate_col)) {

    ann <- meta |>
      dplyr::as_tibble() |>
      dplyr::distinct(dplyr::across(dplyr::all_of(c(x_col, annotate_col))))

    # if x maps to multiple annotation values, keep first
    ann <- ann |>
      dplyr::group_by(.data[[x_col]]) |>
      dplyr::slice(1) |>
      dplyr::ungroup()

    ann[[x_col]] <- factor(ann[[x_col]], levels = x_order)
    ann[[annotate_col]] <- as.factor(ann[[annotate_col]])

    ann_lvls <- levels(ann[[annotate_col]])
    if (is.null(annotate_colors)) {
      annotate_colors <- scales::hue_pal()(length(ann_lvls))
      names(annotate_colors) <- ann_lvls
    } else {
      if (is.null(names(annotate_colors))) {
        if (length(annotate_colors) < length(ann_lvls)) stop("annotate_colors has fewer colors than annotation levels.")
        names(annotate_colors) <- ann_lvls
        annotate_colors <- annotate_colors[seq_along(ann_lvls)]
      }
    }

    p_ann <- ggplot2::ggplot(ann, ggplot2::aes(x = .data[[x_col]], y = 1, fill = .data[[annotate_col]])) +
      ggplot2::geom_tile(height = 1) +
      ggplot2::scale_fill_manual(values = annotate_colors, drop = FALSE) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position = "top",
                     plot.margin = grid::unit(c(0, 2.2, 0, 1.5), "cm")) +
      ggplot2::labs(fill = annotate_col)

    # combine (annotation + main)
    out_plot <- cowplot::plot_grid(p_ann, p_main, ncol = 1, align = "v", axis = "lr",
                                   rel_heights = c(0.2, 1.1))
  } else {
    out_plot <- p_main
  }

  if (return_data) return(list(plot = out_plot, data = df))
  out_plot
}

plot_cluster_fraction_with_group <- function(seurat_obj,
                                             sample_col = "sample",
                                             cluster_col = "cluster",
                                             group_col = NULL,
                                             celltype_col = NULL,
                                             mode = c("cluster_per_sample", "celltype_per_cluster"),
                                             value = c("fraction", "percent", "count"),
                                             cluster_colors = NULL,
                                             celltype_colors = NULL,
                                             group_colors = NULL) {

  mode  <- match.arg(mode)
  value <- match.arg(value)

  meta <- seurat_obj@meta.data

  # ---- checks ----
  if (!sample_col %in% colnames(meta)) stop("sample_col not found: ", sample_col)
  if (!cluster_col %in% colnames(meta)) stop("cluster_col not found: ", cluster_col)
  if (!is.null(group_col) && !group_col %in% colnames(meta)) stop("group_col not found: ", group_col)

  # helper: sample -> group (safe even if group_col is NULL)
  sample_groups <- NULL
  if (!is.null(group_col)) {
    sample_groups <- meta %>%
      dplyr::distinct(.data[[sample_col]], .data[[group_col]]) %>%
      dplyr::rename(sample = !!sample_col, group = !!group_col)

    # if sample maps to multiple groups, keep first
    dup <- sample_groups$sample[duplicated(sample_groups$sample)]
    if (length(dup) > 0) {
      warning("Some samples map to multiple groups. Using first for: ",
              paste(unique(dup), collapse = ", "))
      sample_groups <- sample_groups %>%
        dplyr::group_by(sample) %>%
        dplyr::slice(1) %>%
        dplyr::ungroup()
    }
  }

  # =========================================================
  # MODE 1: cluster composition per sample (your original)
  # =========================================================
  if (mode == "cluster_per_sample") {

    plot_data <- meta %>%
      dplyr::count(.data[[sample_col]], .data[[cluster_col]], name = "count") %>%
      dplyr::rename(sample = !!sample_col, cluster = !!cluster_col)

    plot_data <- plot_data %>%
      dplyr::group_by(sample) %>%
      dplyr::mutate(total = sum(count), fraction = count / total) %>%
      dplyr::ungroup()

    if (!is.null(sample_groups)) {
      plot_data <- dplyr::left_join(plot_data, sample_groups, by = "sample")
    }

    # y value
    plot_data$y <- dplyr::case_when(
      value == "count"   ~ as.numeric(plot_data$count),
      value == "fraction"~ as.numeric(plot_data$fraction),
      value == "percent" ~ as.numeric(plot_data$fraction * 100)
    )
    ylab <- dplyr::case_when(
      value == "count"   ~ "Number of Cells",
      value == "fraction"~ "Fraction of Cells",
      value == "percent" ~ "Percent of Cells"
    )

    # levels
    sample_levels <- unique(plot_data$sample)
    plot_data$sample <- factor(plot_data$sample, levels = sample_levels)

    clust_levels <- sort(unique(as.character(plot_data$cluster)))
    plot_data$cluster <- factor(plot_data$cluster, levels = clust_levels)

    # colors
    if (is.null(cluster_colors)) {
      cluster_colors <- scales::hue_pal()(length(clust_levels))
      names(cluster_colors) <- clust_levels
    } else if (is.null(names(cluster_colors))) {
      if (length(cluster_colors) < length(clust_levels)) stop("cluster_colors < #clusters")
      names(cluster_colors) <- clust_levels
      cluster_colors <- cluster_colors[seq_along(clust_levels)]
    }

    p1 <- ggplot2::ggplot(plot_data, ggplot2::aes(x = sample, y = y, fill = cluster)) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::scale_fill_manual(values = cluster_colors, drop = FALSE) +
      ggmin::theme_min() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(x = NULL, y = ylab, fill = "Cluster")

    if (is.null(group_col)) return(p1)

    # group annotation bar (same as before)
    sg <- sample_groups %>% dplyr::mutate(sample = factor(sample, levels = sample_levels))
    grp_levels <- sort(unique(as.character(sg$group)))

    if (is.null(group_colors)) {
      group_colors <- scales::hue_pal()(length(grp_levels))
      names(group_colors) <- grp_levels
    } else if (is.null(names(group_colors))) {
      if (length(group_colors) < length(grp_levels)) stop("group_colors < #groups")
      names(group_colors) <- grp_levels
      group_colors <- group_colors[seq_along(grp_levels)]
    }

    p2 <- ggplot2::ggplot(sg, ggplot2::aes(x = sample, y = 1, fill = group)) +
      ggplot2::geom_tile(height = 1) +
      ggplot2::scale_fill_manual(values = group_colors, drop = FALSE) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position = "top",
                     plot.margin = grid::unit(c(0, 2.2, 0, 1.5), "cm")) +
      ggplot2::labs(fill = "Group")

    return(cowplot::plot_grid(p2, p1, ncol = 1, align = "v", axis = "lr",
                              rel_heights = c(0.2, 1.1)))
  }

  # =========================================================
  # MODE 2 (NEW): celltype composition per cluster
  # =========================================================
  if (mode == "celltype_per_cluster") {

    if (is.null(celltype_col)) stop("For mode='celltype_per_cluster', provide celltype_col.")
    if (!celltype_col %in% colnames(meta)) stop("celltype_col not found: ", celltype_col)

    df <- meta %>%
      dplyr::transmute(
        sample   = .data[[sample_col]],
        cluster  = .data[[cluster_col]],
        celltype = .data[[celltype_col]]
      )

    if (!is.null(group_col)) {
      df <- df %>% dplyr::left_join(sample_groups, by = "sample")
    }

    # counts per cluster (and per group if provided)
    if (is.null(group_col)) {
      plot_data <- df %>%
        dplyr::count(cluster, celltype, name = "count") %>%
        dplyr::group_by(cluster) %>%
        dplyr::mutate(total = sum(count), fraction = count / total) %>%
        dplyr::ungroup()
    } else {
      plot_data <- df %>%
        dplyr::count(group, cluster, celltype, name = "count") %>%
        dplyr::group_by(group, cluster) %>%
        dplyr::mutate(total = sum(count), fraction = count / total) %>%
        dplyr::ungroup()
    }

    plot_data$y <- dplyr::case_when(
      value == "count"   ~ as.numeric(plot_data$count),
      value == "fraction"~ as.numeric(plot_data$fraction),
      value == "percent" ~ as.numeric(plot_data$fraction * 100)
    )
    ylab <- dplyr::case_when(
      value == "count"   ~ "Number of Cells",
      value == "fraction"~ "Fraction of Cells (within cluster)",
      value == "percent" ~ "Percent of Cells (within cluster)"
    )

    # levels
    clust_levels <- sort(unique(as.character(plot_data$cluster)))
    plot_data$cluster <- factor(plot_data$cluster, levels = clust_levels)

    ct_levels <- sort(unique(as.character(plot_data$celltype)))
    plot_data$celltype <- factor(plot_data$celltype, levels = ct_levels)

    # colors for celltypes
    if (is.null(celltype_colors)) {
      celltype_colors <- scales::hue_pal()(length(ct_levels))
      names(celltype_colors) <- ct_levels
    } else if (is.null(names(celltype_colors))) {
      if (length(celltype_colors) < length(ct_levels)) stop("celltype_colors < #celltypes")
      names(celltype_colors) <- ct_levels
      celltype_colors <- celltype_colors[seq_along(ct_levels)]
    }

    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = cluster, y = y, fill = celltype)) +
      ggplot2::geom_col(width = 0.8) +
      ggplot2::scale_fill_manual(values = celltype_colors, drop = FALSE) +
      ggmin::theme_min() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(x = "Cluster", y = ylab, fill = "Cell type")

    # if group is given, show per-group facets (cluster-wise within each group)
    if (!is.null(group_col)) {
      p <- p + ggplot2::facet_wrap(~group, nrow = 1)
    }

    return(p)
  }
}

# Cumulative elbow plot
ElbowPlotStdev_CumVarLabels <- function(so,
                                        reduction = "pca",
                                        ndims = 100,
                                        label_pcs = c(25, 50, 75, 100),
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
    theme_cowplot()
  
  if (repel && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = lab_df, aes(label = label),
      size = 3, max.overlaps = Inf
    )
  } else {
    p <- p + geom_text(data = lab_df, aes(label = label), vjust = -0.8, size = 3)
  }
  
  p
}