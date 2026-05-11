#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(stringr)
  library(dplyr)
  library(tidyverse)
  library(tibble)
})

run_mast_deg_by_celltype <- function(
    seu,
    group_col,                      # e.g., "condition"
    ident_1,                        # e.g., "IPF"
    ident_2,                        # e.g., "Donor"
    celltype_col = "celltype",      # The column containing your cell type labels
    outdir = "DEG_MAST",
    out_base = "DEG_MAST",
    min_cells_per_group = 20,
    
    # Seurat/DE settings:
    assay = "RNA",
    normalize = TRUE,
    test_use = "MAST",
    logfc_threshold = 0,
    min_pct = 0.1,
    latent_vars = c("nCount_RNA", "percent.mt"),
    
    # output controls:
    prefix = "DEG",
    verbose = TRUE
) {
  
  meta <- seu@meta.data
  
  # --- 1. Basic Checks ---
  if (!group_col %in% colnames(meta)) stop("group_col not found: ", group_col)
  if (!celltype_col %in% colnames(meta)) {
    stop("celltype_col not found in metadata: ", celltype_col)
  }
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }
  
  # Get unique cell types
  celltypes <- sort(unique(as.character(meta[[celltype_col]])))
  
  # --- 2. Loop Over Each Cell Type ---
  deg_results <- list()
  for (ct in celltypes) {
    if (verbose) message("\n🔹 Processing Cell Type: ", ct)
    # Clean cell type name for filename (needed early for the check)
    safe_ct <- gsub("[^[:alnum:]]", "_", ct)
    saf_ident_1<-gsub("/","_", ident_1)
    saf_ident_2<-gsub("/","_", ident_2)
    out_file <- file.path(outdir, paste(prefix, safe_ct, saf_ident_1, "vs", saf_ident_2, sep ="_"))
    out_file <-paste0(out_file,".csv")
    out_base_file <- file.path(out_base, paste(prefix, safe_ct, saf_ident_1, "vs", saf_ident_2, sep ="_"))
    out_base_file <- paste0(out_base_file, ".csv")
    # NEW: Skip if output file already exists
    if (file.exists(out_base_file)) {
      if (verbose) message("   ⏭️ Skipping: Output file already exists (", basename(out_base_file), ")")
      next
    }
    
    # Subset cell names for this cell type
    cells_use <- rownames(meta)[as.character(meta[[celltype_col]]) == ct]
    
    # Check if both conditions exist with enough cells
    cond_tab <- table(meta[cells_use, group_col])
    
    if (!all(c(ident_1, ident_2) %in% names(cond_tab))) {
      if (verbose) message("   ! Skipping: Missing one or both conditions.")
      next
    }
    
    if (any(cond_tab[c(as.character(ident_1), as.character(ident_2))] < min_cells_per_group)) {
      if (verbose) message("   ! Skipping: Not enough cells (", 
                           cond_tab[ident_1], " vs ", cond_tab[ident_2], ")")
      next
    }
    
    # --- 3. Run DEG ---
    seu_sub <- subset(seu, cells = cells_use)
    DefaultAssay(seu_sub) <- assay
    if (normalize) seu_sub <- NormalizeData(seu_sub, verbose = FALSE)
    
    Idents(seu_sub) <- seu_sub@meta.data[[group_col]]
    
    deg <- FindMarkers(
      seu_sub,
      ident.1 = ident_1,
      ident.2 = ident_2,
      test.use = test_use,
      logfc.threshold = logfc_threshold,
      min.pct = min_pct,
      latent.vars = latent_vars,
      verbose = FALSE
    )
    
    # --- 4. Format and Save ---
    if (nrow(deg) > 0) {
      # Prepare data frame for CSV
      deg$gene <- rownames(deg)
      deg$celltype <- ct
      
      # Reorder: gene column first
      deg <- deg[, c("gene", setdiff(names(deg), "gene"))]
        
      write.csv(deg, out_file, row.names = FALSE)
      if (verbose) message("   ✔ Success: Saved to ", basename(out_file))
    } else {
      if (verbose) message("   ! No DEGs found.")
    }

    # ✅ store result (no return here)
    deg_results[[ct]] <- deg
  }
  
  message("\n ✅  Pipeline Completed for:",celltypes)
  return(deg_results)
}
