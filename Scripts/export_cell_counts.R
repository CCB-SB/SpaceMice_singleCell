suppressPackageStartupMessages(library(Seurat))

source("Scripts/Functions/paths.R")

running_under_snakemake <- exists("snakemake")

DEFAULT_TISSUES <- c("BAT","Blood","Bone","Diaphragm","Eye","GAT",
                     "Heart_Atria","Heart_Ventricles","Large_Intestine",
                     "Limb_Muscle","Lung","Marrow","MAT",
                     "Myeloid_Cerebellum","Myeloid_Forebrain","Myeloid_Hippocampus",
                     "Non-myeloid_Hippocampus","Non-myeloid_Cerebellum",
                     "Non-myeloid_Forebrain","Pancreas","SCAT",
                     "Skeletal_Stem_Cells","Liver")

if (running_under_snakemake) {
  DATA_DIR <- snakemake@params$data_dir
  Tissues  <- snakemake@params$tissues
  OUT_PER_SAMPLE          <- snakemake@output$per_sample
  OUT_PER_CELLTYPE        <- snakemake@output$per_celltype
  OUT_PER_SAMPLE_CELLTYPE <- snakemake@output$per_sample_celltype
} else {
  DATA_DIR <- get_data_root()
  Tissues  <- DEFAULT_TISSUES
  OUT_PER_SAMPLE          <- "Analysis/cell_counts_per_sample.csv"
  OUT_PER_CELLTYPE        <- "Analysis/cell_counts_per_celltype.csv"
  OUT_PER_SAMPLE_CELLTYPE <- "Analysis/cell_counts_per_sample_celltype.csv"
}

sample_rows     <- list()
ct_rows         <- list()
sample_ct_rows  <- list()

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

  meta_cols <- c("sample", "group", "age")
  present   <- meta_cols[meta_cols %in% colnames(obj@meta.data)]
  sc <- unique(obj@meta.data[, present, drop = FALSE])
  sc <- merge(sc, as.data.frame(table(sample = obj$sample)), by = "sample")
  colnames(sc)[colnames(sc) == "Freq"] <- "n_cells"
  sc$tissue <- t
  sample_rows[[t]] <- sc

  ct_col <- if ("CellOntology_Name" %in% colnames(obj@meta.data)) "CellOntology_Name" else NULL
  if (!is.null(ct_col)) {
    cc <- as.data.frame(table(
      tissue   = obj$tissue,
      celltype = obj@meta.data[[ct_col]]
    ))
    cc$tissue_name <- t
    ct_rows[[t]] <- cc

    sct <- as.data.frame(table(
      sample   = obj$sample,
      celltype = obj@meta.data[[ct_col]]
    ))
    colnames(sct)[colnames(sct) == "Freq"] <- "n_cells"
    sct <- sct[sct$n_cells > 0, , drop = FALSE]

    design <- unique(obj@meta.data[, present, drop = FALSE])
    sct <- merge(sct, design, by = "sample", all.x = TRUE)
    sct$tissue <- t
    sample_ct_rows[[t]] <- sct
  }

  rm(obj); gc(verbose = FALSE)
}

write_counts <- function(rows, path, label) {
  if (length(rows) == 0) {
    stop("No ", label, " rows collected — every tissue object was missing or ",
         "unreadable. Refusing to write an empty ", path)
  }
  df <- do.call(rbind, rows)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  write.csv(df, path, row.names = FALSE)
  cat(sprintf("Wrote %s  (%d rows)\n", path, nrow(df)))
}

write_counts(sample_rows,    OUT_PER_SAMPLE,          "per-sample")
write_counts(ct_rows,        OUT_PER_CELLTYPE,        "per-celltype")
write_counts(sample_ct_rows, OUT_PER_SAMPLE_CELLTYPE, "per-sample x celltype")

cat("Done.\n")
