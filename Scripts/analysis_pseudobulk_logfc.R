suppressPackageStartupMessages({
  library(yaml)
  library(Seurat)
  library(muscat)
  library(SingleCellExperiment)
  library(edgeR)
  library(dplyr)
})

source("Scripts/Functions/DEG_analysis.R")
set.seed(42)

config          <- yaml.load_file(snakemake@params$config)
celltype_column <- snakemake@params$celltypes
pbmc            <- readRDS(snakemake@input[[1]])

if (!inherits(pbmc[["RNA"]], "Assay5")) {
  pbmc <- UpdateSeuratObject(pbmc)
}

logfc_all <- NULL

for (comparison in names(config$Comparisons)) {
  spec             <- config$Comparisons[[comparison]]
  meta_data_column <- spec$metadata
  group1           <- spec$v1
  group2           <- spec$v2

  if ("subset_group" %in% names(spec)) {
    subset_group  <- spec$subset_group
    subset_column <- spec$subset_column
    pbmc$Test  <- pbmc[[subset_column]]
    pbmc_test  <- subset(pbmc, subset = Test == subset_group)
  } else {
    subset_group  <- ""
    subset_column <- ""
    pbmc_test     <- pbmc
  }

  if (substr(pbmc_test[[meta_data_column]][1, 1], 1, 1) %in% as.character(0:9)) {
    group1 <- paste0("group_", as.character(spec$v1))
    group2 <- paste0("group_", as.character(spec$v2))
    pbmc_test[[meta_data_column]] <- lapply(
      pbmc_test[[meta_data_column]],
      function(x) paste0("group_", as.character(x)))
  }

  res <- getPseudobulkLogFC(pbmc_test, group2, group1,
                            meta_data_column, celltype_column)
  if (is.null(res) || nrow(res) == 0) next

  res$contrast         <- paste(group1, "vs", group2, sep = "")
  res$meta_data_column <- meta_data_column
  res$subset_group     <- subset_group
  res$subset_column    <- subset_column
  logfc_all <- if (is.null(logfc_all)) res else rbind(logfc_all, res)
}

if (is.null(logfc_all)) {
  logfc_all <- data.frame(
    gene = character(), celltype = character(), avg_log2FC = numeric(),
    n_mice_group1 = integer(), n_mice_group2 = integer(),
    inferential = logical(), contrast = character(),
    meta_data_column = character(), subset_group = character(),
    subset_column = character())
}

write.csv(logfc_all, snakemake@output[[1]], row.names = FALSE)
message(sprintf("Wrote %d rows across %d cell types",
                nrow(logfc_all), length(unique(logfc_all$celltype))))
