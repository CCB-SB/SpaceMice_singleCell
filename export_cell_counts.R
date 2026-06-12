################################################################################
## export_cell_counts.R
## Reads each tissue Seurat object and writes two CSVs:
##   cell_counts_per_sample.csv    — n_cells per sample per tissue
##   cell_counts_per_celltype.csv  — n_cells per CellOntology_Name per tissue
##
## Run ONCE with an R that has Seurat:
##   conda run -n test_project Rscript export_cell_counts.R
## The generate_results_stats.R script then reads these CSVs without Seurat.
################################################################################

suppressPackageStartupMessages(library(Seurat))

# Support running both on the server (direct path) and via mount (laptop)
DATA_DIR <- if (dir.exists("/local/s8frgran/Space_Mice_SingleCell/data/data")) {
  "/local/s8frgran/Space_Mice_SingleCell/data/data"
} else {
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
}

Tissues <- c("BAT","Blood","Bone","Diaphragm","Eye","GAT",
             "Heart_Atria","Heart_Ventricles","Large_Intestine",
             "Limb_Muscle","Lung","Marrow","MAT",
             "Myeloid_Cerebellum","Myeloid_Forebrain","Myeloid_Hippocampus",
             "Non-myeloid_Hippocampus","Non-myeloid_Cerebellum",
             "Non-myeloid_Forebrain","Pancreas","SCAT",
             "Skeletal_Stem_Cells","Liver")

sample_rows  <- list()
ct_rows      <- list()

for (t in Tissues) {
  rds <- file.path(DATA_DIR, t, "AnnotatedObject_cleaned_wAgeGroup.rds")
  if (!file.exists(rds)) {
    cat(sprintf("[skip] %s — not found\n", t))
    next
  }
  cat(sprintf("Loading %s ...\n", t))
  obj <- tryCatch(readRDS(rds), error = function(e) {
    cat(sprintf("[error] %s: %s\n", t, conditionMessage(e)))
    NULL
  })
  if (is.null(obj)) next

  # Per-sample total cell count + group metadata
  meta_cols <- c("sample", "group", "age")
  present   <- meta_cols[meta_cols %in% colnames(obj@meta.data)]
  sc <- unique(obj@meta.data[, present, drop = FALSE])
  sc <- merge(sc, as.data.frame(table(sample = obj$sample)), by = "sample")
  colnames(sc)[colnames(sc) == "Freq"] <- "n_cells"
  sc$tissue <- t
  sample_rows[[t]] <- sc

  # Per-sample × CellOntology_Name counts
  ct_col <- if ("CellOntology_Name" %in% colnames(obj@meta.data)) "CellOntology_Name" else NULL
  if (!is.null(ct_col)) {
    cc <- as.data.frame(table(
      tissue   = obj$tissue,
      celltype = obj@meta.data[[ct_col]]
    ))
    cc$tissue_name <- t
    ct_rows[[t]] <- cc
  }

  rm(obj); gc(verbose = FALSE)
}

# Write sample-level counts
sample_df <- do.call(rbind, sample_rows)
write.csv(sample_df, "Analysis/cell_counts_per_sample.csv", row.names = FALSE)
cat(sprintf("Wrote cell_counts_per_sample.csv  (%d rows)\n", nrow(sample_df)))

# Write celltype-level counts
ct_df <- do.call(rbind, ct_rows)
write.csv(ct_df, "Analysis/cell_counts_per_celltype.csv", row.names = FALSE)
cat(sprintf("Wrote cell_counts_per_celltype.csv  (%d rows)\n", nrow(ct_df)))

cat("Done.\n")
