
suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
})

export_all <- function(seu, markers, outdir = "output", save_h5seurat = TRUE) {
  safe_mkdir(file.path(outdir, "objects"))
  safe_mkdir(file.path(outdir, "figures"))

  saveRDS(seu, file.path(outdir, "objects", "merged_seurat.rds"))

  pdf(file.path(outdir, "figures", "UMAP_by_cluster.pdf"), width = 7, height = 6)
  print(DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + NoLegend())
  dev.off()

  if ("condition" %in% colnames(seu@meta.data)) {
    pdf(file.path(outdir, "figures", "UMAP_by_condition.pdf"), width = 7, height = 6)
    print(DimPlot(seu, reduction = "umap", group.by = "condition"))
    dev.off()
  }

  if ("celltype_marker" %in% colnames(seu@meta.data)) {
    pdf(file.path(outdir, "figures", "UMAP_by_celltype_marker.pdf"), width = 7, height = 6)
    print(DimPlot(seu, reduction = "umap", group.by = "celltype_marker", label = TRUE))
    dev.off()
  }

  if (isTRUE(save_h5seurat) && requireNamespace("SeuratDisk", quietly = TRUE)) {
    SeuratDisk::SaveH5Seurat(seu, filename = file.path(outdir, "objects", "merged_seurat.h5seurat"), overwrite = TRUE)
  }
}

export_qs <- function(object, file_path) {
  safe_mkdir(dirname(file_path))
  qsave(object, file_path)
}
import_qs <- function(file_path) {
  qread(file_path)
}

# ---------- Export ----------
export_h5ad_if_enabled <- function(seu, enabled = TRUE, out_file) {
  if (!isTRUE(enabled)) {
    message("H5AD export disabled in config.yml")
  }
  suppressPackageStartupMessages({
    library(zellkonverter)
    library(SingleCellExperiment)
  })
  sce <- Seurat::as.SingleCellExperiment(seu)
  # Copy Seurat embeddings into SCE reducedDims (these are what Scanpy reads)
  reducedDim(sce, "X_pca")  <- Embeddings(seu, "pca")
  reducedDim(sce, "X_mnn")  <- Embeddings(seu, "mnn")
  reducedDim(sce, "X_harmony")  <- Embeddings(seu, "harmony")

  # If your Seurat UMAP reduction name is "umap"
  reducedDim(sce, "X_umap") <- Embeddings(seu, "umap")
  reducedDim(sce, "X_umap_mnn") <- Embeddings(seu, "umap_mnn")
  reducedDim(sce, "X_umap_harmony") <- Embeddings(seu, "umap_harmony")
  zellkonverter::writeH5AD(sce, out_file)
}