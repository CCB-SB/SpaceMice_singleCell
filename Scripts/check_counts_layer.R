suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
})

source("Scripts/Functions/paths.R")

args <- commandArgs(trailingOnly = TRUE)
TISSUES <- if (length(args) > 0) args else c("Heart_Ventricles", "Liver", "Marrow")

is_integerish <- function(x, tol = 1e-8) all(abs(x - round(x)) < tol)

describe_matrix <- function(mat, label) {
  n_sample <- min(300, ncol(mat))
  set.seed(1)
  idx <- sort(sample(seq_len(ncol(mat)), n_sample))
  sub <- mat[, idx, drop = FALSE]

  totals <- Matrix::colSums(sub)
  nz     <- sub@x[sub@x > 0]

  cat(sprintf("    %-14s dim %d x %d\n", label, nrow(mat), ncol(mat)))
  cat(sprintf("      integer-valued (on %d sampled cells): %s\n",
              n_sample, is_integerish(sub)))
  cat(sprintf("      col totals: min %.2f  median %.2f  max %.2f\n",
              min(totals), stats::median(totals), max(totals)))
  if (length(nz) > 0) {
    cat(sprintf("      nonzero values: min %.4f  max %.2f\n",
                min(nz), max(nz)))
    cat(sprintf("      smallest 5 nonzero: %s\n",
                paste(sprintf("%.4f", head(sort(unique(nz)), 5)),
                      collapse = ", ")))
  }
}

for (tissue in TISSUES) {
  rds <- file.path(get_data_root(), tissue,
                   "AnnotatedObject_cleaned_wAgeGroup.rds")
  cat("\n================================================================\n")
  cat(tissue, "\n")
  cat(rds, "\n")
  if (!file.exists(rds)) {
    cat("  [skip] not found\n")
    next
  }

  obj <- readRDS(rds)
  DefaultAssay(obj) <- "RNA"
  assay_obj <- obj[["RNA"]]

  cat(sprintf("  Seurat object version: %s\n",
              as.character(tryCatch(Version(obj), error = function(e) NA))))
  cat(sprintf("  RNA assay class: %s\n", class(assay_obj)[1]))

  layers <- tryCatch(Layers(assay_obj), error = function(e) NULL)
  if (!is.null(layers)) {
    cat(sprintf("  Layers: %s\n", paste(layers, collapse = ", ")))
  } else {
    cat("  (v3 Assay: slots counts / data / scale.data)\n")
  }

  cat("  -- what the pipeline and the helper scripts actually read --\n")
  for (lyr in c("counts", "data")) {
    mat <- tryCatch(GetAssayData(obj, assay = "RNA", layer = lyr),
                    error = function(e) {
                      cat(sprintf("    %-14s <error: %s>\n", lyr,
                                  conditionMessage(e)))
                      NULL
                    })
    if (!is.null(mat) && nrow(mat) > 0 && ncol(mat) > 0) {
      describe_matrix(mat, lyr)
    } else if (!is.null(mat)) {
      cat(sprintf("    %-14s empty\n", lyr))
    }
  }

  cat("  -- what aggregateData(assay = \"counts\") would sum --\n")
  sce <- tryCatch(as.SingleCellExperiment(DietSeurat(obj, assays = "RNA")),
                  error = function(e) {
                    cat("    <SCE conversion failed: ", conditionMessage(e),
                        ">\n", sep = "")
                    NULL
                  })
  if (!is.null(sce)) {
    cat(sprintf("    SCE assays: %s\n",
                paste(assayNames(sce), collapse = ", ")))
    if ("counts" %in% assayNames(sce)) {
      describe_matrix(SingleCellExperiment::counts(sce), "SCE counts")
    }
  }

  rm(obj, sce); invisible(gc(verbose = FALSE))
}

cat("\n================================================================\n")
cat("Interpretation -- read the MAXIMUM value, not the column totals:\n")
cat("  Max in the hundreds or thousands -> counts scale. Integer means raw\n")
cat("    counts; non-integer means ambient-corrected counts (SoupX\n")
cat("    adjustCounts returns fractional values). Both are valid input to\n")
cat("    aggregateData(assay = \"counts\", fun = \"sum\") and to voom, which\n")
cat("    models log-CPM with precision weights and does not require integers.\n")
cat("  Max around 8-10                  -> log-normalized. This belongs in\n")
cat("    'data' / 'logcounts', and summing it as counts would be wrong.\n")
cat("  Totals near 1e6                  -> TPM/CPM.\n")
cat("\n")
cat("Column totals alone do NOT discriminate: SoupX-corrected counts and\n")
cat("log-normalized values can both total a few thousand per cell. An earlier\n")
cat("version of this script claimed they did, and was wrong.\n")
