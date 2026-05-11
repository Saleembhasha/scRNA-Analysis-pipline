### GSEA analysis
#install.packages("BiocManager")
#BiocManager::install("clusterProfiler")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(dplyr)
  library(purrr)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(tidyverse)
  
})




run_gsea_pipeline <- function(file_path, 
                              out_dir, 
                              dataset_id = "GSEID",
                              anno_type = "CellTypist_markers",
                              method = "",
                              output_suffix = "IPF_vs_Donor") {
  
  message("Processing: ", basename(file_path))
  
  # 1. Extract Cell Type (fname) 
  # This logic targets everything between 'DEG_' and '_IPF_vs_Donor'
  base_name <- basename(file_path)
  fname <- str_extract(base_name, "(?<=DEG_).*?(?=_[^_]+_vs_[^_]+\\.csv$)") 
  #fname <- sub(paste0(output_suffix,".*"), "", fname)
  #fname <- trimws(fname)
  #fname <- sub("DEG_(.*)_IPF_vs_Donor\\.csv", "\\1", base_name)
  
  # 2. Load and Prepare Data
  res_ordered <- read.csv(file_path)
  res_ordered <- res_ordered[,c("gene","avg_log2FC")]
  #rownames(res_ordered) <- res_ordered[["gene"]]
  res_ordered$SYMBOL <- res_ordered[["gene"]]
  # Ensure column names match (handle avg_log2FC vs log2FoldChange)
  if("avg_log2FC" %in% colnames(res_ordered)) {
    res_ordered$log2FoldChange <- res_ordered$avg_log2FC
  }
  
  # 3. ID Conversion
  ncbi_list <- bitr(
    res_ordered[["gene"]],
    fromType = "SYMBOL",
    toType   = "ENTREZID",
    OrgDb    = org.Hs.eg.db
  )
  
  res_mapped <- res_ordered %>%
    #rownames_to_column("SYMBOL") %>%
    inner_join(ncbi_list, by = "SYMBOL") %>%
    distinct(ENTREZID, .keep_all = TRUE)
  
  # 4. Create Ranked Gene List
  ngenes <- res_mapped$log2FoldChange
  names(ngenes) <- res_mapped$ENTREZID
  ngenes <- sort(ngenes, decreasing = TRUE)
  
  # 5. Run GSEA
  enp_gsea <- gsePathway(ngenes, organism = "human", verbose = FALSE)
  
  if (is.null(enp_gsea) || nrow(enp_gsea@result) == 0) {
    message("! No significant pathways for: ", fname)
    return(NULL)
  }
  
  enp_gsea <- setReadable(enp_gsea, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  pathways <- as.data.frame(enp_gsea@result)
  
  # 6. Plotting
  top20 <- pathways %>%
    arrange(desc(abs(NES))) %>%
    slice_head(n = 20) %>%
    mutate(Description = str_wrap(Description, width = 60),
           Description = fct_reorder(Description, NES))
  
  p1 <- ggplot(top20, aes(x = NES, y = Description, color = p.adjust, size = setSize)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient(low = "#0072B2", high = "#D55E00", name = "FDR") +
    labs(
      subtitle = paste(dataset_id,"|",method,"|",anno_type,"|",fname,"\n","|","GSEA: ReactomePA","|",output_suffix),
      x = "NES", y = NULL
    ) +
    theme_minimal()
  
  # 7. Customized Output Naming
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Generates: "Basal_IPF_vs_Donor_GSE141939_GSEA.png"
  file_base <- paste(fname, output_suffix, sep = "_")
  
  ggsave(file.path(out_dir, paste0(file_base, "_plot.png")), plot = p1, width = 10, height = 8, bg = "white")
  write.csv(pathways, file.path(out_dir, paste0(file_base, "_results.csv")), row.names = FALSE)
  
  message("Done: ", fname)
}
#indir_dir <- "/ldata/Multi_Omics_Analysis/scRNA/Analysis/GSE143706/Processed_Data/Analysis/DEGs/ManualAno"

#out_dir     <- "/ldata/Multi_Omics_Analysis/scRNA/Analysis/GSE143706/Processed_Data/Analysis/fGSEA/ManualAno"

#dir.create(out_dir, showWarnings = FALSE)

#files <- list.files(indir_dir, pattern="\\IPF_vs_Donor.csv$", full.names=TRUE)
#for (f in files) {
#  run_gsea_pipeline(
#    file_path = f, 
#    out_dir = out_dir, 
#    dataset_id = dataID,
#    anno_type = "CellTypist_markers",
#    method = "",
#    output_suffix = "IPF_vs_Donor"
#  )
#}
