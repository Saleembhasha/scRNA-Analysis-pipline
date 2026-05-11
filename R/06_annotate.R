
suppressPackageStartupMessages({
  library(Seurat)
  library(yaml)
})

annotate_by_markers_yaml <- function(seu, markers_yml = NULL, cluster_col = "seurat_clusters") {
  if (is.null(markers_yml) || !file.exists(markers_yml)) return(seu)

  mk <- yaml::read_yaml(markers_yml)
  if (is.null(mk) || length(mk) == 0) return(seu)

  celltypes <- names(mk)

  # Score each cell type with AddModuleScore
  for (ct in celltypes) {
    genes <- unique(mk[[ct]])
    genes <- genes[genes %in% rownames(seu)]
    if (length(genes) >= 5) {
      seu <- AddModuleScore(seu, features = list(genes), name = paste0("CT_", ct, "_"))
    }
  }

  score_cols <- grep("^CT_.*_1$", colnames(seu@meta.data), value = TRUE)
  if (length(score_cols) == 0) return(seu)

  md <- seu@meta.data
  md$cluster_id <- md[[cluster_col]]

  cluster_labels <- tapply(seq_len(nrow(md)), md$cluster_id, function(idx){
    means <- colMeans(md[idx, score_cols, drop = FALSE])
    best <- names(means)[which.max(means)]
    sub("^CT_(.*)_1$", "\\1", best)
  })

  seu$celltype_marker <- cluster_labels[ as.character(seu[[cluster_col]][,1]) ]
  seu
}
