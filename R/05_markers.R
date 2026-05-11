
suppressPackageStartupMessages({
  library(Seurat)
})

find_cluster_markers <- function(seu, outdir = "output") {
  safe_mkdir(file.path(outdir, "markers"))
  m <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
  write.csv(m, file.path(outdir, "markers", "FindAllMarkers.csv"), row.names = FALSE)
  m
}
