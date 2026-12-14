library(Seurat)
library(SeuratObject)
library(muscat)
library(SingleCellExperiment)
library(dplyr)

source("Scripts/Functions/DEG_analysis.R")

.log_con <- NULL
if (length(snakemake@log) > 0) {
  .log_con <- file(snakemake@log[[1]], open = "wt")
  sink(.log_con, type = "output")
  sink(.log_con, type = "message")
}

Tissues  <- snakemake@params$tissues
data_dir <- snakemake@params$data_dir

deg_list <- NULL

for (tissue in Tissues) {
  f <- file.path(data_dir, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  if (!file.exists(f)) { message("Skipping ", tissue, " — file not found"); next }

  pbmc <- readRDS(f)

  degs <- getInteractionDEGs_muskat(
    pbmc,
    condition_col  = "group",
    age_col        = "age",
    celltype_column = "CellOntology_Name",
    flight_label   = "LAR",
    ground_label   = "HC",
    young_label    = "4",
    old_label      = "9"
  )

  if (is.null(degs) || !is.data.frame(degs) || nrow(degs) == 0) next

  degs$category <- ifelse(
    degs$p_val_adj < 0.05 & degs$avg_log2FC >  0.5, "Sig. upregulated",
    ifelse(
      degs$p_val_adj < 0.05 & degs$avg_log2FC < -0.5, "Sig. downregulated",
      "Not deregulated"
    )
  )
  degs$Tissue <- tissue

  deg_list <- if (is.null(deg_list)) degs else rbind(deg_list, degs)
}

if (is.null(deg_list)) deg_list <- data.frame()
write.csv(deg_list, snakemake@output[[1]], row.names = FALSE)

if (nrow(deg_list) > 0) {
  message(sprintf("Interaction fits returned for %d tissue x cell-type combinations in %d tissues",
                  nrow(unique(deg_list[, c("Tissue", "celltype")])),
                  length(unique(deg_list$Tissue))))
}

if (!is.null(.log_con)) {
  sink(type = "message")
  sink(type = "output")
  close(.log_con)
}
