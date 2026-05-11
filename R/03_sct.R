
suppressPackageStartupMessages({
  library(Seurat)
})

sct_normalize <- function(seu, method = "glmGamPoi", vars_to_regress = c("percent.mt")) {
  if (method == "glmGamPoi" && requireNamespace("glmGamPoi", quietly = TRUE)) {
    seu <- SCTransform(seu, vst.flavor = "v2", method = "glmGamPoi",
                       vars.to.regress = vars_to_regress, verbose = FALSE)
  } else {
    seu <- SCTransform(seu, vst.flavor = "v2",
                       vars.to.regress = vars_to_regress, verbose = FALSE)
  }
  seu
}
